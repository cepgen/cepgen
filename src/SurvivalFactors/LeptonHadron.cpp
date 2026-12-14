/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2026  Laurent Forthomme
 *
 *  This program is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#include <gsl/gsl_sf_bessel.h>

#include <algorithm>
#include <cmath>
#include <memory>

#include "CepGen/Core/Exception.h"
#include "CepGen/Event/Event.h"
#include "CepGen/Integration/Integrator.h"
#include "CepGen/Modules/IntegratorFactory.h"
#include "CepGen/Modules/SurvivalFactorFactory.h"
#include "CepGen/Physics/Constants.h"
#include "CepGen/Physics/HeavyIon.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/SurvivalFactors/SurvivalFactor.h"

namespace cepgen::survival {
  /// Survival factor for two-photon processes with one lepton and one proton beam.
  ///
  /// No strong interaction for lepton -> hadron only breaks up if the two-photon fusion point is inside (b < R)
  /// -> S^2 = fraction of hadron-photon flux N(xi,b) outside of this hard sphere
  /// \cite Shao:2022cly (Eqs. 5 & 16), with xi = omega/gamma_L & N(xi,b) ~ A^2(xi,b), with
  ///  A = int dk k^2 F(k^2+xi^2) J_1(bk)/(k^2+xi^2).
  /// \note Standard dipole F(q^2) = (1+q^2/Lambda^2)^-2 -> A known in closed form:
  ///   A = xi K_1(xi b) - mu K_1(mu b) - (Lambda^2 b/2) K_0(mu b),  mu^2 = Lambda^2 + xi^2,
  /// Parseval's theorem -> total = int d^2b N = 2 pi int dk k^3 F^2(k^2+xi^2)/(k^2+xi^2)^2.
  /// \note If steered, q_T dependence -> hard sphere applied on the photon field amplitude instead of its flux:
  ///   At(xi,q_T) = q_T F(q_T^2+xi^2)/(q_T^2+xi^2) = int db b J_1(q_T b) A(xi,b),
  ///   S^2(xi,q_T) = [1 - int_{b<R} db b J_1(q_T b) A(xi,b) / At(xi,q_T)]^2.
  ///  Flux-weighted average over q_T = q_T-integrated S^2(xi) above (S^2 > 1 is possible locally).
  class LeptonHadron final : public SurvivalFactor {
  public:
    explicit LeptonHadron(const ParametersList& params)
        : SurvivalFactor(params),
          integrator_(IntegratorFactory::get().build(steer<ParametersList>("integrator"))),
          radius_(steer<double>("radius") / constants::GEVM1_TO_M),
          lambda2_(steer<double>("lambda2")),
          kt_dependent_(steer<bool>("ktDependent")) {
      if (!integrator_->oneDimensional())
        throw CG_ERROR("LeptonHadron") << "Integrator '" << integrator_->name() << "' is not one-dimensional.";
    }

    static ParametersDescription description() {
      auto desc = SurvivalFactor::description();
      desc.setDescription("Lepton-proton hard-sphere photon flux survival factor");
      desc.add("integrator", IntegratorFactory::get().describeParameters("gsl", ParametersList().set<int>("nodes", 48)))
          .setDescription("one-dimensional integrator for the photon flux integrals");
      desc.add("ktDependent", false)
          .setDescription("dependence on the hadron photon transverse momentum (outgoing hadron pT)?");
      desc.add("radius", HeavyIon::proton().radius()).setDescription("proton hard-sphere radius, in m");
      desc.add("lambda2", 0.71).setDescription("proton dipole form factor scale, in GeV^2");
      return desc;
    }

    bool singleThreaded() const override { return integrator_->singleThreaded(); }

    void initialise(const Event& event) override {
      const auto is_lepton = [](int pdg) { return pdg == PDG::electron || pdg == PDG::muon || pdg == PDG::tau; };
      const auto pdg1 = std::abs(event.oneWithRole(Particle::Role::IncomingBeam1).integerPdgId()),
                 pdg2 = std::abs(event.oneWithRole(Particle::Role::IncomingBeam2).integerPdgId());
      if (is_lepton(pdg1) && is_lepton(pdg2)) {
        mode_ = Mode::ee;
        return;
      }
      if (is_lepton(pdg1) == is_lepton(pdg2))
        throw CG_ERROR("LeptonHadron:initialise") << "Hadron-hadron collisions are not handled by this modelling.";
      mode_ = is_lepton(pdg1) ? Mode::eh : Mode::he;
      const auto& hadron =
          event.oneWithRole(mode_ == Mode::he ? Particle::Role::IncomingBeam1 : Particle::Role::IncomingBeam2);
      if (std::abs(hadron.integerPdgId()) != PDG::proton)
        throw CG_ERROR("LeptonHadron:initialise") << "Only proton beams are handled by this modelling.";
      hadron_mass_ = hadron.momentum().mass();
      hadron_light_cone_ = hadron.momentum().energy() + (mode_ == Mode::he ? +1. : -1.) * hadron.momentum().pz();
    }

    double operator()(const Event& event) const override {
      if (mode_ == Mode::ee)
        return 1.;
      if (mode_ == Mode::invalid)
        throw CG_ERROR("LeptonHadron:call") << "Modelling was not yet initialised.";
      double q_plus = 0., q_minus = 0.;
      for (const auto& part : event(Particle::Role::CentralSystem)) {
        q_plus += std::fabs(part.momentum().energy() + part.momentum().pz());
        q_minus += std::fabs(part.momentum().energy() - part.momentum().pz());
      }
      const auto q_hadron = mode_ == Mode::he ? q_plus : q_minus;  // light cone momentum of the hadron photon
      if (q_hadron <= 0.)
        return 0.;
      const auto xi = q_hadron * hadron_mass_ / hadron_light_cone_;  // omega/gamma = x * M
      if (kt_dependent_) {
        const auto& out_hadron =
            event.oneWithRole(mode_ == Mode::he ? Particle::Role::OutgoingBeam1 : Particle::Role::OutgoingBeam2);
        return amplitudeRatio(xi, std::max(out_hadron.momentum().pt(), 1.e-8));
      }
      return std::clamp(1. - innerFlux(xi) / totalFlux(xi), 0., 1.);
    }

  private:
    /// \f$\int_{b<R} {\rm d}^2b A^2(xi,b)\f$
    double innerFlux(double xi) const {
      const auto mu = std::sqrt(lambda2_ + xi * xi);
      return 2. * M_PI *
             integrator_->integrate(
                 [&](double b) {
                   const auto amp = xi * gsl_sf_bessel_K1(xi * b) - mu * gsl_sf_bessel_K1(mu * b) -
                                    0.5 * lambda2_ * b * gsl_sf_bessel_K0(mu * b);
                   return b * amp * amp;
                 },
                 Limits{0., radius_});
    }
    /// \f$S^2(xi,q_T)\f$, from the hard sphere applied on the photon field amplitude
    double amplitudeRatio(double xi, double qt) const {
      const auto mu = std::sqrt(lambda2_ + xi * xi), q2 = qt * qt + xi * xi;
      const auto inner = integrator_->integrate(
          [&](double b) {
            const auto amp = xi * gsl_sf_bessel_K1(xi * b) - mu * gsl_sf_bessel_K1(mu * b) -
                             0.5 * lambda2_ * b * gsl_sf_bessel_K0(mu * b);
            return b * gsl_sf_bessel_J1(qt * b) * amp;
          },
          Limits{0., radius_});
      const auto amplitude = qt / (q2 * std::pow(1. + q2 / lambda2_, 2));
      return std::pow(1. - inner / amplitude, 2);
    }
    /// \f$\int {\rm d}^2b A^2(xi,b)\f$, integrated in \f$\log{k}\f$
    double totalFlux(double xi) const {
      return 2. * M_PI *
             integrator_->integrate(
                 [&](double log_k) {
                   const auto k2 = std::exp(2. * log_k), q2 = k2 + xi * xi, f = 1. / std::pow(1. + q2 / lambda2_, 2);
                   return k2 * k2 * f * f / (q2 * q2);
                 },
                 Limits{std::log(1.e-3 * xi), std::log(1.e3 * std::sqrt(lambda2_))});
    }

    const std::unique_ptr<Integrator> integrator_;                  ///< 1D integrator
    const double radius_;                                           ///< hard-sphere radius, in GeV^-1
    const double lambda2_;                                          ///< dipole form factor scale, in GeV^2
    const bool kt_dependent_;                                       ///< dependence on the hadron photon q_T?
    enum struct Mode { invalid, eh, he, ee } mode_{Mode::invalid};  ///< event topology
    double hadron_mass_{0.};                                        ///< hadron beam mass, in GeV
    double hadron_light_cone_{0.};  ///< hadron beam light cone momentum (P+ or P-), in GeV
  };
}  // namespace cepgen::survival
using cepgen::survival::LeptonHadron;
REGISTER_SURVIVAL_FACTOR("leptonHadron", LeptonHadron);
