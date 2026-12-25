/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2022-2026  Laurent Forthomme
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

// clang-format off
#include <pybind11/embed.h>
#include "CepGenPython/Environment.h"
// clang-format on

#include <cstdio>
#include <optional>

#include "CepGen/Core/Exception.h"
#include "CepGen/Utils/Environment.h"
#include "CepGen/Utils/Filesystem.h"

using namespace cepgen;
using namespace cepgen::python;

namespace py = pybind11;

namespace {
  /// Attribute of the 'sys' module counting the environments, only set if the interpreter was started by CepGen
  constexpr auto NUM_ENVIRONMENTS = "_cepgen_num_environments";
}  // namespace

//------------------------------------------------------------------
// Python API helpers
//------------------------------------------------------------------

Environment::Environment(const ParametersList& params) : SteeredObject(params) {
  for (const auto& path : utils::env::searchPaths()) {
    const auto fs_path = fs::path(path);
    utils::env::append("PYTHONPATH", fs_path);
    utils::env::append("PYTHONPATH", fs_path / "python");
    utils::env::append("PYTHONPATH", fs_path / "python_modules");
  }
  CG_DEBUG("Python:Environment") << "PYTHONPATH set to " << utils::env::get("PYTHONPATH") << ".";

  const bool start_interpreter = !initialised();
  std::optional<py::gil_scoped_acquire> gil;  // already held by this thread if it starts the interpreter
  if (!start_interpreter)
    gil.emplace();
#if PY_VERSION_HEX >= 0x03080000
  PyConfig_InitPythonConfig(&config_);
  config_.parser_debug = steer<int>("debug");
  config_.verbose = steer<int>("verbosity");
  Py_InitializeFromConfig(&config_);
#else
  Py_DebugFlag = steer<int>("debug");
  Py_VerboseFlag = steer<int>("verbosity");
  Py_InitializeEx(1);
#endif
  if (!initialised())
    throw CG_FATAL("Python:Environment") << "Failed to initialise the Python environment!";
  utils::env::set("PYTHONDONTWRITEBYTECODE", "1");
  if (const auto& name = steer<std::string>("name"); !name.empty())
    setProgramName(name);

  const auto sys = py::module_::import("sys");
  if (start_interpreter) {
    sys.attr(NUM_ENVIRONMENTS) = 1;
    // look for the pycepgen module along with this version of CepGen before the standard Python paths, where another
    // version may be found; its location is not added to these paths as it may be shared with other Python packages
    py::list module_paths;
    for (const auto& path : utils::env::searchPaths())
      module_paths.append(path);
    module_paths.append((fs::path(utils::env::get("CEPGEN_PATH", ".")) / CEPGEN_INSTALL_PYTHONDIR).string());
    module_paths.append(CEPGEN_INSTALL_FULL_PYTHONDIR);
    const auto path_finder = py::module_::import("importlib.machinery").attr("PathFinder");
    const py::cpp_function find_spec(
        [path_finder, module_paths](const std::string& name, const py::args&, const py::kwargs&) {
          return name == "pycepgen" ? py::object(path_finder.attr("find_spec")(name, module_paths)) : py::none();
        });
    sys.attr("meta_path")
        .attr("insert")(0, py::module_::import("types").attr("SimpleNamespace")(py::arg("find_spec") = find_spec));
  } else if (py::hasattr(sys, NUM_ENVIRONMENTS))
    sys.attr(NUM_ENVIRONMENTS) = py::cast<int>(sys.attr(NUM_ENVIRONMENTS)) + 1;
}

Environment::~Environment() {
  try {
    if (!initialised()) {
      CG_WARNING("Python:Environment")
          << "Python environment is set to be finalised while it was not initialised in the first place.";
      return;
    }
    bool last_environment{false};
    {  // all Python objects and the GIL guard have to be released before finalising the interpreter
      const py::gil_scoped_acquire gil;
      if (const auto sys = py::module_::import("sys"); py::hasattr(sys, NUM_ENVIRONMENTS)) {
        const auto num_environments = py::cast<int>(sys.attr(NUM_ENVIRONMENTS)) - 1;
        sys.attr(NUM_ENVIRONMENTS) = num_environments;
        last_environment = num_environments == 0;
      }
    }
    if (last_environment)
      py::finalize_interpreter();
  } catch (...) {  // a destructor should never throw
    std::fputs("Failed to finalise the Python environment.\n", stderr);
  }
}

bool Environment::initialised() { return Py_IsInitialized(); }

void Environment::setProgramName(const std::string& filename) {
  const size_t fn_len = filename.length() + 1;
#ifdef PYTHON2
  char* sfilename = new char[fn_len];
  snprintf(sfilename, fn_len, "%s", filename.c_str());
  const std::string readable_s_filename(sfilename);
#else
  wchar_t* sfilename = new wchar_t[fn_len];
  swprintf(sfilename, fn_len, L"%s", filename.c_str());
  const std::wstring readable_s_filename(sfilename);
#endif
#if PY_VERSION_HEX >= 0x03080000
  config_.program_name = sfilename;
#else
  Py_SetProgramName(sfilename);
#endif
  delete[] sfilename;
  CG_DEBUG("Python:setProgramName") << "Programme name set to \"" << readable_s_filename << "\".";
}

ParametersDescription Environment::description() {
  auto desc = ParametersDescription();
  desc.add("verbosity", 0).setDescription("overall Python verbosity");
  desc.add("debug", 0).setDescription("debugging level");
  return desc;
}
