/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2018-2026  Laurent Forthomme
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

#include <pybind11/pybind11.h>

#include "CepGen/Core/Exception.h"
#include "CepGen/Utils/Environment.h"
#include "CepGen/Utils/Filesystem.h"
#include "CepGen/Utils/String.h"
#include "CepGenPython/Environment.h"
#include "CepGenPython/Utils.h"

namespace cepgen::python {
  std::string pythonPath(const std::string& file) {
    const auto dir = fs::path{file}.remove_filename();
    if (!dir.empty()) {
      CG_DEBUG("Python") << "Adding {" << dir << "} to the default search paths.";
      utils::env::append("PYTHONPATH", dir);
    }

    const auto filename = utils::replaceAll(fs::path{file}.replace_extension("").string() /* remove the extension */,
                                            {{"../", ".."}, {"/", "."}});
    CG_DEBUG("Python") << "Python path: " << filename;
    return filename;
  }

  std::vector<std::wstring> info() {
    auto info = std::vector<std::wstring>{
        utils::toWstring("Python version: " + utils::replaceAll(std::string{Py_GetVersion()}, "\n", " ")),
        utils::toWstring("Platform: " + std::string(Py_GetPlatform())),
    };
#ifdef PYTHON2
    auto* py_home = Py_GetPythonHome();
    info.emplace_back(utils::toWstring("Home directory: ") +
                      utils::toWstring(std::string{py_home ? py_home : "(not set)"}));
    info.emplace_back(utils::toWstring("Parsed path: ") + utils::toWstring(std::string{Py_GetPath()}));
#elif PY_VERSION_HEX < 0x030d0000  // python < 3.13
    auto* py_home = Py_GetPythonHome();
    info.emplace_back(utils::toWstring("Home directory: ") + std::wstring{py_home ? py_home : L"(not set)"});
    info.emplace_back(utils::toWstring("Parsed path: ") + std::wstring{Py_GetPath()});
#else
    Environment env{ParametersList()};
    if (const auto& home = env.configuration().home; home)
      info.emplace_back(utils::toWstring("Home directory: ") + std::wstring{home});
    std::wstring path, sep;
    for (Py_ssize_t i = 0; i < env.configuration().module_search_paths.length; ++i)
      path += sep + std::wstring{env.configuration().module_search_paths.items[i]}, sep = L",";
    info.emplace_back(utils::toWstring("Parsed path: ") + path);
#endif
    return info;
  }

  pybind11::module_ defineModule(const std::string& name, const std::string& code) {
    auto* module_ptr = PyImport_AddModule(name.data());  // borrowed
    if (!module_ptr)
      throw pybind11::error_already_set();
    auto mod = pybind11::reinterpret_borrow<pybind11::module_>(module_ptr);
    // unlike pybind11::exec, this does not shift the line numbers quoted in the error messages
    pybind11::module_::import("builtins").attr("exec")(code, mod.attr("__dict__"));
    CG_DEBUG("Python:defineModule").log([&name, &mod](auto& log) {
      log << "New '" << name << "' module initialised from Python code parsing.\n"
          << "List of attributes: " << pybind11::str(mod.attr("__dir__")()).cast<std::string>() << ".";
    });
    return mod;
  }
}  // namespace cepgen::python
