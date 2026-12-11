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

#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_bessel.h>

#include <algorithm>
#include <cmath>
#include <memory>

#include "CepGen/Core/Exception.h"
#include "CepGen/Event/Event.h"
#include "CepGen/Modules/SurvivalFactorFactory.h"
#include "CepGen/Physics/Constants.h"
#include "CepGen/Physics/HeavyIon.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/SurvivalFactors/SurvivalFactor.h"

namespace cepgen::survival {
  /// Survival factor for two-photon processes with one lepton and one proton beam.
  ///
  /// The lepton has no strong interaction: the hadron only breaks up if the two-photon fusion point lies inside
  /// of it (b < R). S^2 is therefore the fraction of the hadron photon flux N(xi,b) outside of this hard sphere,
  ///   S^2(xi) = 1 - int_{b<R} d^2b N(xi,b) / int d^2b N(xi,b),
  /// \cite Shao:2022cly (Eqs. 5 & 16), with xi = omega/gamma_L and
  ///   N(xi,b) ~ A^2(xi,b), A = int dk k^2 F(k^2+xi^2) J_1(bk)/(k^2+xi^2).
  /// For the standard dipole F(q^2) = (1+q^2/Lambda^2)^-2, A is known in closed form
  ///   A = xi K_1(xi b) - mu K_1(mu b) - (Lambda^2 b/2) K_0(mu b),  mu^2 = Lambda^2 + xi^2,
  /// and, by Parseval's theorem, the total is int d^2b N = 2 pi int dk k^3 F^2(k^2+xi^2)/(k^2+xi^2)^2.
  class LeptonHadron final : public SurvivalFactor {
  public:
    explicit LeptonHadron(const ParametersList& params)
        : SurvivalFactor(params),
          radius_(steer<double>("radius") / constants::GEVM1_TO_M),
          lambda2_(steer<double>("lambda2")) {}

    static ParametersDescription description() {
      auto desc = SurvivalFactor::description();
      desc.setDescription("Lepton-proton hard-sphere photon flux survival factor");
      desc.add("radius", HeavyIon::proton().radius()).setDescription("proton hard-sphere radius, in m");
      desc.add("lambda2", 0.71).setDescription("proton dipole form factor scale, in GeV^2");
      return desc;
    }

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
      return std::clamp(1. - innerFlux(xi) / totalFlux(xi), 0., 1.);
    }

  private:
    /// Composite 8-point Gauss-Legendre integration of f over [a, b] with num_panels panels
    template <typename F>
    static double integrate(const F& f, double a, double b, size_t num_panels) {
      static const std::unique_ptr<gsl_integration_fixed_workspace, void (*)(gsl_integration_fixed_workspace*)> rule(
          gsl_integration_fixed_alloc(gsl_integration_fixed_legendre, 8, 0., 1., 0., 0.), gsl_integration_fixed_free);
      const auto *x = gsl_integration_fixed_nodes(rule.get()), *w = gsl_integration_fixed_weights(rule.get());
      const auto h = (b - a) / num_panels;
      double sum = 0.;
      for (size_t ip = 0; ip < num_panels; ++ip)
        for (size_t i = 0; i < 8; ++i)
          sum += w[i] * h * f(a + (ip + x[i]) * h);
      return sum;
    }
    /// int_{b<R} d^2b A^2(xi,b)
    double innerFlux(double xi) const {
      const auto mu = std::sqrt(lambda2_ + xi * xi);
      return 2. * M_PI *
             integrate(
                 [&](double b) {
                   const auto amp = xi * gsl_sf_bessel_K1(xi * b) - mu * gsl_sf_bessel_K1(mu * b) -
                                    0.5 * lambda2_ * b * gsl_sf_bessel_K0(mu * b);
                   return b * amp * amp;
                 },
                 0.,
                 radius_,
                 4);
    }
    /// int d^2b A^2(xi,b), integrated in log(k)
    double totalFlux(double xi) const {
      return 2. * M_PI *
             integrate(
                 [&](double log_k) {
                   const auto k2 = std::exp(2. * log_k), q2 = k2 + xi * xi, f = 1. / std::pow(1. + q2 / lambda2_, 2);
                   return k2 * k2 * f * f / (q2 * q2);
                 },
                 std::log(1.e-3 * xi),
                 std::log(1.e3 * std::sqrt(lambda2_)),
                 8);
    }

    const double radius_;   ///< hard-sphere radius, in GeV^-1
    const double lambda2_;  ///< dipole form factor scale, in GeV^2
    enum struct Mode { invalid, eh, he, ee } mode_{Mode::invalid};
    double hadron_mass_{0.};        ///< hadron beam mass, in GeV
    double hadron_light_cone_{0.};  ///< hadron beam light cone momentum (P+ or P-), in GeV
  };
}  // namespace cepgen::survival
using cepgen::survival::LeptonHadron;
REGISTER_SURVIVAL_FACTOR("leptonHadron", LeptonHadron);
