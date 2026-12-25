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
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/RandomGenerator.h"
#include "ColourlessColourless2Pair.h"

using namespace cepgen;

/// \brief Compute the matrix element for a CE \f$\gamma\gamma\rightarrow\gamma\gamma\f$ (light-by-light) process
class PhotonPhoton2PhotonPhoton final : public proc::ColourlessColourless2Pair {
public:
  explicit PhotonPhoton2PhotonPhoton(const ParametersList& params)
      : ColourlessColourless2Pair(params, PolarisationState{PolarisationState::Mode::TT}, {PDG::photon, PDG::photon}) {}

  proc::ProcessPtr clone() const override { return std::make_unique<PhotonPhoton2PhotonPhoton>(parameters()); }

  static ParametersDescription description() {
    auto desc = ColourlessColourless2Pair::description();
    desc.setDescription("γγ → γγ (light-by-light)");
    desc.addAs<int, pdgid_t>("pair", PDG::photon).setDescription("type of central particles emitted");
    desc.addAs<int, Mode>("method", Mode::helicity)
        .setDescription("Matrix element computation method")
        .allow(2, "one-loop helicity amplitudes");
    desc.add("model", amplitudes::HelicityAmplitudesFactory::get().describeParameters("lightByLight"))
        .setDescription("Helicity amplitudes model");
    return desc;
  }

private:
  void prepareFactorisedPhaseSpace() override {
    if (method_ != Mode::helicity)
      throw CG_FATAL("PhotonPhoton2PhotonPhoton:prepare")
          << "Only the helicity amplitudes method (2) is defined for this process. Received: "
          << static_cast<int>(method_) << ".";
    ColourlessColourless2Pair::prepareFactorisedPhaseSpace();
    if (!amplitudes_->hasAAAA())
      throw CG_FATAL("PhotonPhoton2PhotonPhoton:prepare")
          << "Model '" << amplitudes_->name() << "' does not have a registered γγ → γγ vertex in its specifications.";
    CG_INFO("PhotonPhoton2PhotonPhoton:prepare") << "Helicity amplitudes (model: " << amplitudes_->name()
                                                 << ") initialised. Parameters: " << amplitudes_->parameters() << ".";
  }
  double computeFactorisedMatrixElement() override { return helicityME(); }
  /// \note Amplitudes already include the electromagnetic couplings.
  ///  Central phase space spans labellings of the two final-state photons -> 1/2 symmetry factor.
  double helicityPrefactor(double, double) const override { return 0.5; }
};
REGISTER_PROCESS("pptopp", PhotonPhoton2PhotonPhoton);
