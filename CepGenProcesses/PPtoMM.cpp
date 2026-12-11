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

#include "CepGen/Core/Exception.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Physics/Constants.h"
#include "CepGen/Physics/PDG.h"
#include "PPtoFF.h"

using namespace cepgen;

/// Two-photon production of a spin-1/2 magnetic monopole pair, gamma gamma -> m mbar
/// \cite Carlos:2020dtn
class PPtoMM final : public proc::PPtoFF {
public:
  explicit PPtoMM(const ParametersList& params)
      : PPtoFF(params),
        dirac_multiple_(steer<int>("diracMultiple")),
        velocity_dependent_(steer<bool>("velocityDependent")),
        alpha_g_(dirac_multiple_ * dirac_multiple_ / (4. * constants::ALPHA_EM)) {
    if (dirac_multiple_ < 1)
      throw CG_FATAL("PPtoMM") << "Invalid magnetic charge multiple: " << dirac_multiple_ << " (must be >= 1).";
  }

  proc::ProcessPtr clone() const override { return std::make_unique<PPtoMM>(parameters()); }

  static ParametersDescription description() {
    auto desc = PPtoFF::description();
    desc.setDescription("γγ → m m̄ (spin-1/2 magnetic monopole pair, velocity-dependent effective coupling)");
    // PDG numbering scheme: 4110000 is the Dirac monopole (to be registered, neutral, spin 1/2, in the steering card)
    desc.addAs<int, pdgid_t>("pair", 4110000).setDescription("monopole PDG id (registered in the PDG table)");
    desc.addAs<int, Mode>("method", Mode::onShell)
        .setDescription("Matrix element computation method")
        .allow(0, "on-shell")
        .allow(2, "helicity amplitudes (collinear photons only)");
    desc.add("diracMultiple", 1).setDescription("magnetic charge, in units of the Dirac charge g_D = e/(2 alpha)");
    desc.add("velocityDependent", true)
        .setDescription(
            "velocity-dependent coupling alpha_m = alpha_g beta^2 (false: constant alpha_g = n^2/(4 alpha))");
    return desc;
  }

private:
  void prepareFactorisedPhaseSpace() override {
    PPtoFF::prepareFactorisedPhaseSpace();
    const auto cs_prop = PDG::get()(central().at(0));
    if (cs_prop.mass <= 0.)
      throw CG_FATAL("PPtoMM:prepare") << "The monopole must be massive: " << cs_prop << ".";
    if (cs_prop.integerCharge() != 0)
      throw CG_FATAL("PPtoMM:prepare")
          << "The monopole must be electrically neutral (its magnetic charge is steered by 'diracMultiple'): "
          << cs_prop << ".";
    if (method_ == Mode::offShell || (method_ == Mode::helicity && partonsKtFactorised()))
      throw CG_FATAL("PPtoMM:prepare")
          << "The off-shell matrix element, and the helicity amplitudes with kT-factorised photons, are not supported "
             "(a velocity-dependent coupling is undefined for off-shell photons).";
    CG_INFO("PPtoMM:prepare") << "Monopole: m = " << cs_prop.mass << " GeV, n = " << dirac_multiple_
                              << ", alpha_g = " << alpha_g_ << ", "
                              << (velocity_dependent_ ? "velocity-dependent coupling alpha_m = alpha_g beta^2"
                                                      : "constant coupling")
                              << ".";
  }

  /// Effective magnetic coupling alpha_m for a given partonic invariant mass
  double alphaMagnetic(double s_hat) const {
    if (!velocity_dependent_)
      return alpha_g_;
    const auto beta2 = 1. - 4. * mx12_ / s_hat;
    return beta2 > 0. ? alpha_g_ * beta2 : 0.;  // no phase space below threshold
  }
  /// Overall coupling factor, replacing the QED one: N_c (4 pi alpha_m)^2
  double couplingFactor(double s_hat) const {
    const auto g = kFourPi * alphaMagnetic(s_hat);
    return colour_factor_ * g * g;
  }
  double onShellPrefactor(double s_hat, double) const override { return couplingFactor(s_hat); }
  /// The helicity amplitudes of the QED model are coupling-stripped: swap the QED coupling for the magnetic one
  double helicityPrefactor(double, double) const override { return couplingFactor(shat()); }

  const int dirac_multiple_;
  const bool velocity_dependent_;
  const double alpha_g_;  ///< g^2/(4 pi) = n^2/(4 alpha)
};
REGISTER_PROCESS("pptomm", PPtoMM);
