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

#include <cmath>

#include "CepGen/Core/Exception.h"
#include "CepGen/HelicityAmplitudes/HelicityAmplitudes.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/Math.h"
#include "CepGen/Utils/RandomGenerator.h"
#include "PPtoPair.h"

using namespace cepgen;
using namespace std::string_literals;

/// Two-photon production of a spin-1/2 magnetic monopole pair, gamma gamma -> m mbar
///
/// Effective (duality-inspired) description, as used by Carlos and Gay Ducati (arXiv:2010.03616, "velocity-dependent
/// coupling" model): the Dirac monopole couples to the photon like a QED fermion with the replacement
///   e -> g beta,    alpha_m = g^2 beta^2 / (4 pi) = n^2 beta^2 / (4 alpha),    beta = sqrt(1 - 4 m^2 / s_hat),
/// with n the magnetic charge in units of the Dirac charge (g = n g_D, g_D = e / (2 alpha)).
/// The angular distribution is therefore the QED one, and the angle-integrated cross section is the Breit-Wheeler
/// formula with alpha -> alpha_m:
///   sigma_hat(s_hat) = 4 pi alpha_m^2 beta / s_hat * [ (3 - beta^4)/(2 beta) ln((1+beta)/(1-beta)) - (2 - beta^2) ]
/// which, for n=1, is the expression printed as Eq. (3) of the reference (pi beta^5 / (4 alpha^2 s_hat) [...]).
///
/// \note Supported: on-shell matrix element (method 0, default) and helicity amplitudes (method 2), with collinear
///  photon fluxes. The kT-factorised off-shell matrix element is refused, since a velocity-dependent coupling has no
///  well-defined meaning for off-shell photons.
/// \note The coupling is non-perturbative (alpha_m up to ~34 n^2 for beta -> 1; the authors quote validity for
///  beta << 1 only): this is an effective model, not a controlled perturbative expansion.
/// \note The magnetic-moment (kappa) model of the reference is not implemented: only its angle-integrated cross
///  section is published, whereas an event generator requires the angular distribution.
class PPtoMM final : public cepgen::proc::PPtoPair {
public:
  explicit PPtoMM(const ParametersList& params)
      : PPtoPair(params,
                 PolarisationState{PolarisationState::Mode::TT},
                 spdgids_t{+static_cast<spdgid_t>(params.get<ParticleProperties>("pair").pdgid),
                           -static_cast<spdgid_t>(params.get<ParticleProperties>("pair").pdgid)}),
        dirac_multiple_(steer<int>("diracMultiple")),
        velocity_dependent_(steer<bool>("velocityDependent")),
        alpha_g_(dirac_multiple_ * dirac_multiple_ / (4. * kAlphaEM0)) {
    if (dirac_multiple_ < 1)
      throw CG_FATAL("PPtoMM") << "Invalid magnetic charge multiple: " << dirac_multiple_ << " (must be >= 1).";
  }

  proc::ProcessPtr clone() const override { return std::make_unique<PPtoMM>(parameters()); }

  static ParametersDescription description() {
    auto desc = PPtoPair::description();
    desc.setDescription("γγ → m m̄ (spin-1/2 magnetic monopole pair, velocity-dependent effective coupling)");
    // PDG numbering scheme: 4110000 is the Dirac monopole (to be registered, neutral, spin 1/2, in the steering card)
    desc.addAs<int, pdgid_t>("pair", 4110000).setDescription("monopole PDG id (registered in the PDG table)");
    desc.add("diracMultiple", 1).setDescription("magnetic charge, in units of the Dirac charge g_D = e/(2 alpha)");
    desc.add("velocityDependent", true)
        .setDescription(
            "velocity-dependent coupling alpha_m = alpha_g beta^2 (false: constant alpha_g = n^2/(4 alpha))");
    desc.add("model", amplitudes::HelicityAmplitudesFactory::get().describeParameters("fermionQED"))
        .setDescription("Helicity amplitudes model (only used for the method 2)");
    return desc;
  }

private:
  static constexpr double kAlphaEM0 = 1. / 137.035999084;  ///< Thomson-limit fine structure constant

  /// Effective magnetic coupling alpha_m for a given partonic invariant mass
  double alphaMagnetic(double s_hat) const {
    if (!velocity_dependent_)
      return alpha_g_;
    const auto beta2 = 1. - 4. * mx12_ / s_hat;
    return beta2 > 0. ? alpha_g_ * beta2 : 0.;
  }

  void prepareFactorisedPhaseSpace() override {
    PPtoPair::prepareFactorisedPhaseSpace();
    const auto cs_prop = PDG::get()(central().at(0));
    if (!cs_prop.fermion())
      throw CG_FATAL("PPtoMM:prepare") << "The monopole must be a spin-1/2 particle: " << cs_prop << ".";
    if (cs_prop.mass <= 0.)
      throw CG_FATAL("PPtoMM:prepare") << "The monopole must be massive: " << cs_prop << ".";
    if (cs_prop.integerCharge() != 0)
      throw CG_FATAL("PPtoMM:prepare")
          << "The monopole must be electrically neutral (its magnetic charge is steered by 'diracMultiple'): "
          << cs_prop << ".";
    if (method_ == Mode::offShell || partonsKtFactorised())
      throw CG_FATAL("PPtoMM:prepare")
          << "Only collinear photon fluxes are supported (a velocity-dependent coupling is undefined for off-shell "
             "photons).";
    if (method_ == Mode::helicity) {
      if (!amplitudes_->hasAAFF())
        throw CG_FATAL("PPtoMM:prepare") << "Model '" << amplitudes_->name()
                                         << "' does not have a registered γγ → f f̄ vertex.";
      CG_INFO("PPtoMM:prepare") << "Helicity amplitudes (model: " << amplitudes_->name() << ") initialised.";
    }
    CG_INFO("PPtoMM:prepare") << "Monopole: m = " << cs_prop.mass << " GeV, n = " << dirac_multiple_
                              << ", alpha_g = " << alpha_g_ << ", "
                              << (velocity_dependent_ ? "velocity-dependent coupling alpha_m = alpha_g beta^2"
                                                      : "constant coupling")
                              << ".";
    // constrain central particles cuts
    if (!kinematics().cuts().central.pt_diff.valid())
      kinematics().cuts().central.pt_diff = {0., 50.};
  }

  double computeFactorisedMatrixElement() override {
    switch (method_) {
      case Mode::onShell: {
        const double s_hat = shat(), t_hat = that(), u_hat = uhat();  // buffer Mandelstam variables
        if (!aboveThreshold(s_hat) || t_hat == mx12_ || u_hat == mx12_)
          return 0.;
        const auto g = kFourPi * alphaMagnetic(s_hat);  // (4 pi alpha_m) per photon vertex pair
        const auto prefactor = colour_factor_ * g * g;
        if (!utils::positive(prefactor))
          return 0.;
        // QED gamma gamma -> f fbar squared matrix element (identical to PPtoFF, with the coupling swapped).
        // Convention (checked numerically): this equals the spin-averaged |M|^2 divided by s_hat^2, such that
        // dsigma/dt_hat = value/(16 pi); its t_hat integral reproduces Breit-Wheeler to < 1e-8.
        const auto mf4 = mx12_ * mx12_, mf8 = mf4 * mf4;
        const auto out = 6. * mf8 + (-3. * mf4 * t_hat * t_hat) + (-14. * mf4 * t_hat * u_hat) +
                         (-3. * mf4 * u_hat * u_hat) + (1. * mx12_ * t_hat * t_hat * t_hat) +
                         (7. * mx12_ * t_hat * t_hat * u_hat) + (7. * mx12_ * t_hat * u_hat * u_hat) +
                         (1. * mx12_ * u_hat * u_hat * u_hat) + (-1. * t_hat * t_hat * t_hat * u_hat) +
                         (-1. * t_hat * u_hat * u_hat * u_hat);
        return -2. * prefactor * out * std::pow((mx12_ - t_hat) * (mx12_ - u_hat) * s_hat, -2);
      }
      case Mode::helicity:
        return helicityME();
      case Mode::offShell:
      default:
        throw CG_FATAL("PPtoMM") << "Invalid ME calculation method (" << static_cast<int>(method_) << ")!";
    }
  }

  /// Helicity amplitudes of the QED model are coupling-stripped: swap the QED coupling for the magnetic one
  double helicityPrefactor(double, double) const override {
    const auto g = kFourPi * alphaMagnetic(shat());
    return colour_factor_ * g * g;
  }

  const int dirac_multiple_;
  const bool velocity_dependent_;
  const double alpha_g_;  ///< g^2/(4 pi) = n^2/(4 alpha)
};
REGISTER_PROCESS("pptomm", PPtoMM);
