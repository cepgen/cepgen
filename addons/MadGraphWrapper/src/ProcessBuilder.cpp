/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2020-2026  Laurent Forthomme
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
#include <fstream>

#include "CepGen/Core/Exception.h"
#include "CepGen/Event/Event.h"
#include "CepGen/Generator.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Process/FactorisedProcess.h"
#include "CepGen/Utils/AbortHandler.h"
#include "CepGen/Utils/Math.h"
#include "CepGen/Utils/RandomGenerator.h"
#include "CepGen/Utils/String.h"
#include "CepGenMadGraph/Interface.h"
#include "CepGenMadGraph/Process.h"
#include "CepGenMadGraph/ProcessFactory.h"
#include "CepGenMadGraph/Utils.h"

using namespace cepgen;
using namespace std::string_literals;

namespace cepgen::mg5amc {
  class ProcessBuilder final : public proc::FactorisedProcess {
  public:
    explicit ProcessBuilder(const ParametersList& params, bool load_library = true) : FactorisedProcess(params) {
      if (load_library)
        loadMG5Library();
      CG_DEBUG("mg5amc:ProcessBuilder") << "List of MadGraph process registered in the runtime database: "
                                        << ProcessFactory::get().modules() << ".";
      // once MadGraph process library is loaded into runtime environment, can define its wrapper object
      mg5_proc_ = ProcessFactory::get().build(normalise(steer<std::string>("process")));
      if (const auto& central_system = mg5_proc_->centralSystem(); !central_system.empty())
        setCentral(mg5_proc_->centralSystem());
      else
        throw CG_FATAL("mg5amc:ProcessBuilder")
            << "Failed to retrieve produced particles system from MadGraph process:\n"
            << mg5_proc_->description().validate(mg5_proc_->parameters()) << ".";
    }

    static ParametersDescription description() {
      auto desc = FactorisedProcess::description();
      desc.setDescription("MadGraph_aMC process builder");
      desc.add("lib", ""s).setDescription("Precompiled library for this process definition");
      desc.add("parametersCard", "param_card.dat"s).setDescription("Runtime MadGraph parameters card");
      desc += Interface::description();
      return desc;
    }

    proc::ProcessPtr clone() const override { return std::make_unique<ProcessBuilder>(parameters(), false); }
    bool singleThreaded() const override { return true; }  ///< MadGraph standalone process: global model parameters

    void addEventContent() override {
      setEventContent({{Particle::Role::IncomingBeam1, {kinematics().incomingBeams().positive().integerPdgId()}},
                       {Particle::Role::IncomingBeam2, {kinematics().incomingBeams().negative().integerPdgId()}},
                       {Particle::Role::OutgoingBeam1, {kinematics().incomingBeams().positive().integerPdgId()}},
                       {Particle::Role::OutgoingBeam2, {kinematics().incomingBeams().negative().integerPdgId()}},
                       {Particle::Role::CentralSystem, mg5_proc_->centralSystem()}});
    }

    void prepareFactorisedPhaseSpace() override {
      if (const auto psgen_partons = partons(); mg5_proc_->intermediatePartons() != psgen_partons)
        throw CG_FATAL("mg5amc:ProcessBuilder")
            << "MadGraph unpacked process incoming state (" << mg5_proc_->intermediatePartons() << ") "
            << "is incompatible with user-steered incoming fluxes particles (" << psgen_partons << ").";
      if (const auto params_card = parametersCardPath(); !params_card.empty()) {
        CG_INFO("mg5amc:ProcessBuilder") << "Preparing process kinematics for card at \"" << params_card << "\".";
        const auto unsteered_pcard = Interface::extractParamCardParameters(utils::readFile(params_card));
        CG_DEBUG("mg5amc:ProcessBuilder") << "Unsteered parameters card:\n" << unsteered_pcard;
        if (const auto mod_params = steer<ParametersList>("modelParameters"); !mod_params.empty()) {
          ParametersList card_params;
          for (const auto& block : mod_params.keysOf<ParametersList>()) {
            // case-insensitive SLHA block names -> match user-steered blocks to the ones defined in card
            auto card_block = block;
            bool block_found{false};
            for (const auto& name : unsteered_pcard.parameters().keysOf<ParametersList>())
              if (utils::toLower(name) == utils::toLower(block)) {
                card_block = name;
                block_found = true;
                break;
              }
            if (!block_found)
              CG_WARNING("mg5amc:ProcessBuilder")
                  << "Block '" << block << "' was not found in the parameters card; it may be ignored by the model.";
            auto block_params = card_params.get<ParametersList>(card_block);
            block_params += mod_params.get<ParametersList>(block);
            card_params.set(card_block, block_params);
          }
          const auto steered_pcard = unsteered_pcard.steer(card_params);
          CG_DEBUG("mg5amc:ProcessBuilder") << "User-steered parameters:" << mod_params << "\n"
                                            << "Steered parameters card:\n"
                                            << steered_pcard;
          std::ofstream params_card_steered(params_card);
          params_card_steered << Interface::generateParamCard(steered_pcard);
          params_card_steered.close();
        }
        mg5_proc_->initialise(params_card);
      }
    }
    double computeFactorisedMatrixElement() override {
      if (!mg5_proc_)
        throw CG_FATAL("mg5amc:ProcessBuilder:eval") << "Process not properly linked!";
      if (!kinematics().cuts().initial.contain(event()(Particle::Role::Parton1)) ||
          !kinematics().cuts().initial.contain(event()(Particle::Role::Parton2)))
        return 0.;
      if (!kinematics().cuts().central.contain(event()(Particle::Role::CentralSystem)))
        return 0.;

      CG_DEBUG_LOOP("mg5amc:ProcessBuilder:eval")
          << "Particles content:\n"
          << "incoming: " << q1() << " (m=" << q1().mass() << "), " << q2() << " (m=" << q2().mass() << ")\n"
          << "outgoing: " << event()(Particle::Role::CentralSystem) << ".";
      mg5_proc_->setMomentum(0, q1());  // first incoming parton
      mg5_proc_->setMomentum(1, q2());  // second incoming parton
      for (size_t i = 0; i < central().size(); ++i)
        mg5_proc_->setMomentum(2 + i, pc(i));  // outgoing central particles
      if (const auto weight = mg5_proc_->eval(); utils::positive(weight)) {
        if (central().size() == 1)  // 2-to-1 process: pi |M|^2 / s-hat (see the 2-to-1 central phase space mapper)
          return weight * M_PI / shat();
        return weight * std::pow(shat(), -2);
      }
      return 0.;
    }

  private:
    /// Locate the parameters card: a file provided by the user, or the one generated along with the process
    std::string parametersCardPath() const {
      const fs::path card = steer<std::string>("parametersCard");
      if (card.empty() || (fs::exists(card) && !fs::is_symlink(card)))
        return card.string();  // trivial case: cards were found in lib directory or with user-provided path
      const auto& lib_path = steer<std::string>("lib");
      const auto& standalone_path = steer<std::string>("standaloneCppPath");
      const fs::path process_path = !lib_path.empty()          ? fs::path{lib_path}.parent_path()
                                    : !standalone_path.empty() ? fs::path{standalone_path}
                                                               : Interface::temporaryPath(steer<std::string>("tmpDir"));
      if (const auto generated_card = process_path / "Cards" / card; fs::exists(generated_card))
        return generated_card.string();
      if (fs::exists(card))
        return card.string();
      throw CG_FATAL("mg5amc:ProcessBuilder") << "Failed to find the parameters card '" << card
                                              << "' in the working directory, or in " << process_path / "Cards" << ".";
    }

    void loadMG5Library() const {
      utils::AbortHandler();
      try {
        if (const auto& lib_file = steer<std::string>("lib"); !lib_file.empty())  // user-provided shared library
          loadLibrary(lib_file);
        else {  // library must be generated from mg5_aMC directives
          const Interface interface(params_);
          const fs::path generated_lib = interface.run();
          loadLibrary(generated_lib.string());
          // record the process location in the steering parameters, so that it is inherited by all process clones
          params_.set("tmpDir", generated_lib.parent_path().string());
        }
      } catch (const utils::RunAbortedException&) {
        throw CG_FATAL("mg5amc:ProcessBuilder") << "MadGraph_aMC process generation aborted.";
      }
    }

    std::unique_ptr<mg5amc::Process> mg5_proc_;
  };
}  // namespace cepgen::mg5amc
using MadGraphProcessBuilder = mg5amc::ProcessBuilder;
REGISTER_PROCESS("mg5_aMC", MadGraphProcessBuilder);
