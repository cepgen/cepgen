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
#include <pybind11/pybind11.h>
#include "CepGenPython/Error.h"
// clang-format on

#include <CepGen/Utils/String.h>

namespace py = pybind11;
using namespace cepgen::python;

Error::Error(const char* origin, const char* file, int lineno) : Exception("", origin, Type::error, file, lineno) {
  if (!PyErr_Occurred())
    return;
  // retrieve error indicator and clear it to handle ourself the error
  const py::error_already_set error;
  try {
    (*this) << "Error: " << py::cast<std::string>(py::str(error.value()));
    // we can start the traceback
    const auto format_exception = py::module_::import("traceback").attr("format_exception");
    const py::object traceback = error.trace() ? py::object(error.trace()) : py::none();
    const py::list lines = format_exception(error.type(), error.value(), traceback);
    (*this) << "\n" << std::string(80, '.') << "\n";
    for (const auto& tb : lines) {
      size_t i = 0;
      std::string sep;
      for (const auto& err_line : utils::split(py::cast<std::string>(tb), '\n'))
        (*this) << sep << (i == 0 ? utils::boldify(err_line) : err_line), ++i, sep = "\n";
      (*this) << "\n";
    }
  } catch (const py::error_already_set&) {  // failed to format the error: only keep what was already retrieved
    (*this) << "\n";
  }
  (*this) << std::string(80, '.') << "\n";
}
