/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2026-2027  Laurent Forthomme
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
#include "CepGen/HelicityAmplitudes/HelicityAmplitudes.h"
#include "CepGen/HelicityAmplitudes/PolarisationState.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/RandomGenerator.h"
#include "ColourlessColourless2Pair.h"

using namespace cepgen;

/// \brief Compute the matrix element for a CE \f$\gamma\gamma\rightarrow\gamma Z\f$ process using \f$k_{\rm T}\f$-factorization approach
/// \note Anomalous \f$\gamma\gamma\gamma Z\f$ (dimension-8) couplings only, as in \cite Baldenegro:2017aqt
class PhotonPhoton2PhotonZ final : public proc::ColourlessColourless2Pair {
public:
  explicit PhotonPhoton2PhotonZ(const ParametersList& params)
      : ColourlessColourless2Pair(
            params, PolarisationState{polarisationParameters(params)}, spdgids_t{PDG::photon, PDG::Z}) {}

  proc::ProcessPtr clone() const override { return std::make_unique<PhotonPhoton2PhotonZ>(parameters()); }

  static ParametersDescription description() {
    auto desc = ColourlessColourless2Pair::description();
    desc.setDescription("γγ → γZ (anomalous couplings only)");
    desc.add("ktFactorised", true);
    desc.addAs<int, Mode>("method", Mode::helicity)
        .setDescription("Matrix element computation method")
        .allow(2, "off-shell (helicity amplitudes)");
    desc.add("model", amplitudes::HelicityAmplitudesFactory::get().describeParameters("dim8EFTaz"))
        .setDescription("Helicity amplitudes model");
    // the photon is always transverse (W1), only the Z polarisation state can be restricted
    desc.add("polarisationStates", PolarisationState::description());
    return desc;
  }

private:
  /// Photon: transverse states only. Z: all states unless steered otherwise (W2).
  static ParametersList polarisationParameters(const ParametersList& params) {
    auto pol = params.get<ParametersList>("polarisationStates");
    pol.erase("mode");
    pol.set<std::vector<int> >("W1", {-1, +1});
    if (!pol.has<std::vector<int> >("W2"))
      pol.set<std::vector<int> >("W2", {-1, 0, +1});
    return pol;
  }
  void prepareFactorisedPhaseSpace() override {
    if (method_ != Mode::helicity)
      throw CG_FATAL("PhotonPhoton2PhotonZ:prepare")
          << "Only the helicity amplitudes method (2) is available for γγ → γZ.";
    ColourlessColourless2Pair::prepareFactorisedPhaseSpace();
    if (!amplitudes_->hasAAAZ())
      throw CG_FATAL("PhotonPhoton2PhotonZ:prepare")
          << "Invalid EFT extension enabled for γγ → γZ (AAAZ). Model '" << amplitudes_->name()
          << "' does not have a registered AAAZ vertex in its specifications.";
    CG_INFO("PhotonPhoton2PhotonZ:prepare") << "Helicity amplitudes (model: " << amplitudes_->name()
                                            << ") initialised. Parameters: " << amplitudes_->parameters() << ".";
  }
  double computeFactorisedMatrixElement() override { return helicityME(); }
  /// \note Amplitudes include the (dimensionful) anomalous couplings: no extra e-m factor, and no identical particles.
  double helicityPrefactor(double, double) const override { return 1.; }
};
REGISTER_PROCESS("pptogz", PhotonPhoton2PhotonZ);
