/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2020-2025  Laurent Forthomme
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

#ifndef MADGRAPH_BIN
#error "*** MADGRAPH_BIN variable not set! ***"
#endif
#ifndef MADGRAPH_PROC_TMPL
#error "*** MADGRAPH_PROC_TMPL variable not set! ***"
#endif
#ifndef CC_CFLAGS
#error "*** CC_CFLAGS variable not set! ***"
#endif

#include <array>
#include <fstream>

#include "CepGen/Core/Exception.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/Caller.h"
#include "CepGen/Utils/String.h"
#include "CepGenMadGraph/Interface.h"
#include "CepGenMadGraph/Utils.h"
#include "CepGenPython/Environment.h"

using namespace cepgen;
using namespace cepgen::mg5amc;
using namespace std::string_literals;

namespace {
  /// Use a user-steered path if any, or a file in the directory unique to this program instance
  fs::path pathOrDefault(const std::string& steered_path, const std::string& default_filename) {
    return !steered_path.empty() ? fs::path{steered_path} : workingDirectory() / default_filename;
  }
}  // namespace

std::unordered_map<std::string, spdgid_t> Interface::mg5_parts_ = {
    {"d", 1},     {"d~", -1},  {"u", 2},   {"u~", -2},   {"s", 3},      {"s~", -3},   {"c", 4},   {"c~", -4},
    {"b", 5},     {"b~", -5},  {"t", 6},   {"t~", -6},   {"e+", -11},   {"e-", 11},   {"ve", 12}, {"ve~", -12},
    {"mu+", -13}, {"mu-", 13}, {"vm", 14}, {"vm~", -14}, {"tau+", -15}, {"tau-", 15}, {"vt", 16}, {"vt~", -16},
    {"g", 21},    {"a", 22},   {"z", 23},  {"w+", -24},  {"w-", 24},    {"h", 25},
};

Interface::Interface(const ParametersList& params)
    : SteeredObject(params),
      proc_(steer<std::string>("process")),
      model_(steer<std::string>("model")),
      tmp_dir_(temporaryPath(steer<std::string>("tmpDir"))),
      card_path_(pathOrDefault(steer<std::string>("cardPath"), "input.dat")),
      log_filename_(pathOrDefault(steer<std::string>("logFile"), "mg5_aMC.log")),
      standalone_cpp_path_(steerAs<std::string, fs::path>("standaloneCppPath")),
      extra_particles_(steer<ParametersList>("extraParticles")),
      model_parameters_(steer<ParametersList>("modelParameters")) {
  if (proc_.empty() && standalone_cpp_path_.empty())
    throw CG_FATAL("mg5amc:Interface") << "Neither a 'process' keyword nor a path to a MadGraph process interface "
                                          "already generated ('standaloneCppPath') was set to the parameters!\n"
                                       << params;
  std::ofstream log(log_filename_, std::ios::trunc);  // clearing the log
  parseExtraParticles();
}

fs::path Interface::temporaryPath(const std::string& tmp_dir) { return pathOrDefault(tmp_dir, "process"); }

void Interface::parseExtraParticles() {
  for (const auto& extra_part : extra_particles_.keysOf<ParticleProperties>()) {
    if (mg5_parts_.count(extra_part) > 0)
      throw CG_FATAL("mg5amc:Interface") << "Particle with name '" << extra_part
                                         << "' is already defined in internal LUT.";
    const auto& extra_part_prop = extra_particles_.get<ParticleProperties>(extra_part);
    // find the equivalent MadGraph particle to alias
    std::string found_mg_equiv;
    for (const auto& part : mg5_parts_)
      if (static_cast<pdgid_t>(std::labs(part.second)) == extra_part_prop.pdgid)
        found_mg_equiv = part.first;
    if (found_mg_equiv.empty())
      throw CG_FATAL("mg5amc:Interface") << "No equivalent for particle with PDG id=" << extra_part_prop.pdgid
                                         << " in MadGraph LUT.";
    if (found_mg_equiv.at(found_mg_equiv.size() - 1) == '+' || found_mg_equiv.at(found_mg_equiv.size() - 1) == '-')
      found_mg_equiv.pop_back();
    if (!extra_part_prop.charges.empty()) {
      extra_part_definitions_ += "\n"s + "define " + extra_part + "+ = " + found_mg_equiv + "+";
      extra_part_definitions_ += "\n"s + "define " + extra_part + "- = " + found_mg_equiv + "-";
      mg5_parts_[extra_part + "+"] = mg5_parts_.at(found_mg_equiv + "+");
      mg5_parts_[extra_part + "-"] = mg5_parts_.at(found_mg_equiv + "-");
    } else {
      extra_part_definitions_ += "\n"s + "define " + extra_part + " = " + found_mg_equiv;
      mg5_parts_[extra_part] = mg5_parts_.at(found_mg_equiv);
    }
    //FIXME add extra particles properties (masses, ...)
    CG_DEBUG("mg5amc:Interface") << "Defined '" << extra_part
                                 << "' as MadGraph alias for CepGen particle with properties: " << extra_part_prop
                                 << ".";
  }
}

std::string Interface::run() const {
  fs::path cpp_path, cg_proc;
  if (!standalone_cpp_path_.empty()) {
    CG_INFO("mg5amc:Interface:run") << "Running on a process already generated by mg5_aMC: " << standalone_cpp_path_;
    cpp_path = standalone_cpp_path_;
    cg_proc = cpp_path / "cepgen_proc_interface.cpp";
  } else {
    CG_INFO("mg5amc:Interface:run") << "Running the mg5_aMC process generation.";
    std::vector<std::string> cmds;
    if (!model_.empty()) {
      cmds.emplace_back("set auto_convert_model T");
      cmds.emplace_back("import model " + model_);
    }
    cmds.emplace_back(extra_part_definitions_);
    cmds.emplace_back("generate " + proc_);
    cmds.emplace_back("output standalone_cpp " + tmp_dir_.string());
    cpp_path = tmp_dir_;
    const auto num_removed_files = remove_all(cpp_path);
    CG_DEBUG("mg5amc:Interface:run") << "Removed " << utils::s("file", num_removed_files, true)
                                     << " from process directory " << cpp_path << ".";

    std::ofstream log(log_filename_, std::ios::app);  // appending at the end of the log
    log << "\n\n*** mg5_aMC process generation ***\n\n";
    log << utils::merge(runCommand(cmds, card_path_, true), "\n");

    CG_INFO("mg5amc:Interface:run") << "Preparing the mg5_aMC process library.";
    log << "\n\n*** mg5_aMC process library compilation ***\n\n";
    cg_proc = prepareMadGraphProcess();
  }

  fs::create_directories(tmp_dir_);
#ifdef _WIN32
  const auto lib_path = tmp_dir_ / "CepGenMadGraphProcess.dll";
#else
  const auto lib_path = tmp_dir_ / "libCepGenMadGraphProcess.so";
#endif

  generateLibrary(cg_proc, cpp_path, lib_path);
  CG_INFO("mg5amc:Interface:run") << "Process library generated at " << lib_path << ".";
  return lib_path.string();
}

std::string Interface::prepareMadGraphProcess() const {
  //--- open template file
  std::ifstream tmpl_file(MADGRAPH_PROC_TMPL);
  std::string tmpl = std::string(std::istreambuf_iterator(tmpl_file), std::istreambuf_iterator<char>());
  std::ofstream log(log_filename_, std::ios::app);  // appending at the end of the log
  log << "\n\n*** mg5_aMC process library compilation ***\n\n";

  const auto& parts = unpackProcessParticles(proc_);
  std::vector<int> in_parts, out_parts;
  for (const auto& in_part : parts.first) {
    if (mg5_parts_.count(in_part) == 0) {
      const auto pprops = describeParticle(in_part, model_);
      mg5_parts_[in_part] = pprops.pdgid;
      PDG::get().define(pprops);
    }
    in_parts.emplace_back(mg5_parts_.at(in_part));
  }
  for (const auto& out_part : parts.second) {
    if (mg5_parts_.count(out_part) == 0) {
      const auto pprops = describeParticle(out_part, model_);
      mg5_parts_[out_part] = pprops.pdgid;
      PDG::get().define(pprops);
    }
    out_parts.emplace_back(mg5_parts_.at(out_part));
  }
  CG_INFO("mg5amc:Interface.prepareMadGraphProcess") << "Unpacked process particles: "
                                                     << "incoming=" << in_parts << ", "
                                                     << "outgoing=" << out_parts << ".";

  const std::string process_description = proc_ + (!model_.empty() ? " (model: " + model_ + ")" : "");

  std::string src_filename = tmp_dir_ / "cepgen_proc_interface.cpp";
  std::ofstream src_file(src_filename);
  src_file << utils::replaceAll(tmpl,
                                {{"XXX_PART1_XXX", std::to_string(in_parts[0])},
                                 {"XXX_PART2_XXX", std::to_string(in_parts[1])},
                                 {"XXX_OUT_PART_XXX", utils::merge(out_parts, ", ")},
                                 {"XXX_PROC_NAME_XXX", normalise(proc_)},
                                 {"XXX_PROC_DESCRIPTION_XXX", process_description}});
  src_file.close();
  return src_filename;
}

void Interface::generateLibrary(const fs::path& proc_path, const fs::path& in_path, const fs::path& out_lib) {
  std::vector<std::string> src_files;
  src_files.emplace_back(proc_path.string());

  // find the list of all processes computed in the library
  std::vector<std::string> processes;
  try {
    for (const auto& p : fs::directory_iterator(in_path / "SubProcesses"))
      if (p.path().filename().string()[0] == 'P') {  // all processes directories start with a 'P'
        processes.emplace_back(p.path());
        for (const auto& f : fs::directory_iterator(p))
          if (f.path().extension() == ".cc")  // a new source file was found; add it to the stack
            src_files.emplace_back(f.path());
      }
  } catch (const fs::filesystem_error& err) {
    throw CG_FATAL("mg5amc:Interface:generateLibrary")
        << "Failed to retrieve all subprocesses in path " << in_path << "!\n"
        << err.what();
  }

  CG_DEBUG("mg5amc:Interface:generateLibrary") << "Subprocess list: " << processes << ".";

  if (processes.empty())
    throw CG_FATAL("mg5amc:Interface:generateLibrary")
        << "No subprocess found in " << in_path << ". The mg5_aMC process generation likely failed; "
        << "see its output above.";
  if (processes.size() > 1)
    throw CG_FATAL("mg5amc:Interface:generateLibrary")
        << "Currently only single-process cases are supported! Found " << processes.size()
        << " subprocesses: " << processes << ".";

  // find all model source files
  for (const auto& f : fs::directory_iterator(in_path / "src"))
    if (f.path().extension() == ".cc")
      src_files.emplace_back(f.path());

#ifdef _WIN32
  throw CG_FATAL("mg5amc:Interface:generateLibrary") << "Library generation not yet implemented for Window$ systems!";
#else
  {
    utils::Caller caller;
    const auto compilation_output = caller.call({CC_CFLAGS,
                                                 "-fPIC"s,
                                                 "-shared"s,
                                                 "-Wno-unused-variable"s,
                                                 "-Wno-int-in-bool-context"s,
                                                 "-I"s + (in_path / "src").string(),
                                                 "-I"s + processes.at(0),
                                                 utils::merge(src_files, " "),
                                                 "-o "s + out_lib.string()});
    CG_DEBUG("mg5amc:Interface:generateLibrary") << "Output of library compilation:\n" << compilation_output;
  }
#endif
}

ParametersDescription Interface::extractParamCardParameters(const std::string& card_content) {
  ParametersDescription output, block_params, decay_params("DECAY");
  std::string block_name;
  for (const auto& buffer : utils::split(card_content, '\n', true)) {
    if (buffer[0] == '#')
      continue;
    const auto ln = utils::split(buffer, '#', true);  // info, comments
    const auto vars = utils::split(ln.at(0), ' ', true);
    if (utils::toLower(vars.at(0)) == "block") {
      if (!block_params.empty())
        output.add(block_name, block_params);
      block_name = vars.at(1);
      block_params = ParametersDescription(block_name);
      if (ln.size() > 1)
        block_params.setDescription(ln.at(1));
      continue;
    }
    if (vars.size() == 3 && vars.at(0) == "DECAY") {
      if (!block_params.empty())
        output.add(block_name, block_params);
      auto& decay_param = decay_params.add(vars.at(1), std::stod(vars.at(2)));
      if (ln.size() > 1)
        decay_param.setDescription(ln.at(1));
      continue;
    }
    if (vars.size() == 2) {
      auto& block_param = block_params.add(vars.at(0), std::stod(vars.at(1)));
      if (ln.size() > 1)
        block_param.setDescription(ln.at(1));
    } else if (vars.size() > 2 && std::all_of(vars.begin(), vars.end() - 1, [](const auto& var) {
                 return utils::isInt(var);
               })) {  // matrix-like entry (e.g. mixing matrices): "i j [...] value", the key being "i j [...]"
      const auto key = utils::merge(std::vector<std::string>(vars.begin(), vars.end() - 1), " ");
      auto& block_param = block_params.add(key, std::stod(vars.back()));
      if (ln.size() > 1)
        block_param.setDescription(ln.at(1));
    } else
      throw CG_ERROR("mg5amc:Interface:extractParamCardParameters")
          << "Failed to unpack parameters line:\n\t" << buffer;
  }
  if (!block_params.empty())
    output.add(block_name, block_params);
  output.add("DECAY", decay_params);
  return output;
}

std::string Interface::generateParamCard(const ParametersDescription& params) {
  std::ostringstream output;
  for (const auto& key : params.parameters().keysOf<ParametersList>()) {
    const auto& block_params = params.parameters().get<ParametersList>(key);
    if (key == "DECAY")
      for (const auto& key2 : block_params.keys())
        output << utils::format("\n%5s %3s %.6e # ", key.data(), key2.data(), block_params.get<double>(key2))
               << params.get(key).get(key2).description();
    else {
      output << "\nBlock " << key;
      for (const auto& key2 : block_params.keys())
        output << utils::format("\n%5s %.6e # ", key2.data(), block_params.get<double>(key2))
               << params.get(key).get(key2).description();
    }
  }
  return output.str();
}

ParametersDescription Interface::description() {
  auto desc = ParametersDescription();
  desc.add("process", ""s).setDescription("MadGraph_aMC process definition");
  desc.add("model", "sm-full"s).setDescription("MadGraph_aMC model name");
  desc.add("cardPath", ""s)
      .setDescription("Temporary file where to store the input card for MadGraph_aMC (unique to the run if empty)");
  desc.add("standaloneCppPath", ""s);
  desc.add("tmpDir", ""s)
      .setDescription(
          "Temporary path where to store the MadGraph_aMC process definition files (unique to the run if empty)");
  desc.add("logFile", ""s)
      .setDescription("Temporary path where to store the log for this run (unique to the run if empty)");
  desc.add("extraParticles", ParametersDescription{})
      .setDescription("define internal MadGraph alias for a particle name");
  desc.add("modelParameters", ParametersDescription{})
      .setDescription("list of model parameters for the process generation");
  return desc;
}
