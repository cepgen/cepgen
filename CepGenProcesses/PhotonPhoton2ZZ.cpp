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
#include "CepGen/HelicityAmplitudes/HelicityAmplitudes.h"
#include "CepGen/HelicityAmplitudes/PolarisationState.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Physics/Constants.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/Math.h"
#include "CepGen/Utils/RandomGenerator.h"
#include "ColourlessColourless2Pair.h"

using namespace cepgen;

/// \brief Compute the matrix element for a CE \f$\gamma\gamma\rightarrow ZZ\f$ process using \f$k_{\rm T}\f$-factorization approach
class PhotonPhoton2ZZ final : public proc::ColourlessColourless2Pair {
public:
  explicit PhotonPhoton2ZZ(const ParametersList& params)
      : ColourlessColourless2Pair(params, PolarisationState{polarisationParameters(params)}, {PDG::Z, PDG::Z}) {}

  proc::ProcessPtr clone() const override { return std::make_unique<PhotonPhoton2ZZ>(parameters()); }

  static ParametersDescription description() {
    auto desc = ColourlessColourless2Pair::description();
    desc.setDescription("γγ → ZZ (anomalous couplings only)");
    desc.addAs<int, pdgid_t>("pair", PDG::Z).setDescription("type of central particles emitted");
    desc.add("ktFactorised", true);
    desc.addAs<int, Mode>("method", Mode::helicity)
        .setDescription("Matrix element computation method")
        .allow(2, "off-shell by Nachtmann et al. (helicity amplitudes)");
    desc.add("model", amplitudes::HelicityAmplitudesFactory::get().describeParameters("dim6EFTzz"))
        .setDescription("Helicity amplitudes model");
    desc.add("polarisationStates", PolarisationState::description());
    return desc;
  }

private:
  void prepareFactorisedPhaseSpace() override {
    if (method_ == Mode::offShell) {
      CG_WARNING("PhotonPhoton2ZZ:ME") << "Method 1 (off-shell by Nachtmann et al.) is now referred to as method 2. "
                                       << "Please update your steering.";
      method_ = Mode::helicity;
    }
    ColourlessColourless2Pair::prepareFactorisedPhaseSpace();
    if (method_ == Mode::helicity) {  // invalid steering fails at initialisation
      if (!amplitudes_->hasAAZZ())
        throw CG_FATAL("PhotonPhoton2ZZ:prepare")
            << "Invalid EFT extension enabled for γγ → ZZ (AAZZ). Model '" << amplitudes_->name()
            << "' does not have a registered AAZZ vertex in its specifications.";
      CG_INFO("PhotonPhoton2ZZ:prepare") << "Helicity amplitudes (model: " << amplitudes_->name()
                                         << ") initialised. Parameters: " << amplitudes_->parameters() << ".";
    }
    CG_DEBUG("PhotonPhoton2ZZ:prepare") << "matrix element computation method: " << static_cast<int>(method_) << ", "
                                        << "polarisation states: Z1=" << polarisation_state_.polarisations().first
                                        << ", Z2=" << polarisation_state_.polarisations().second << ".";
  }
  double computeFactorisedMatrixElement() override {
    CG_DEBUG_LOOP("PhotonPhoton2ZZ:ME") << "matrix element mode: " << static_cast<int>(method_) << ".";
    switch (method_) {
      case Mode::helicity:
        return helicityME();
      default:
        throw CG_FATAL("PhotonPhoton2ZZ:ME") << "Invalid ME calculation method (" << static_cast<int>(method_) << ")!";
    }
  }
  /// \note Amplitudes already include e-m and combinatorial factor of the two identical Z fields in vertex.
  ///  Central phase space spans labellings of the two final-state bosons -> 1/2 symmetry factor.
  double helicityPrefactor(double, double) const override { return 0.5; }
};
REGISTER_PROCESS("pptozz", PhotonPhoton2ZZ);
