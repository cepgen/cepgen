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

#ifndef CepGenPython_Utils_h
#define CepGenPython_Utils_h

#include <pybind11/pybind11.h>

#include <string>
#include <vector>

namespace cepgen::python {
  std::string pythonPath(const std::string&);  ///< Translate a filename into a python-compatible path
  std::vector<std::wstring> info();
  /// Define a Python module from a Python code
  /// \throw pybind11::error_already_set if the code cannot be executed
  PYBIND11_EXPORT pybind11::module_ defineModule(const std::string& name, const std::string& code);
}  // namespace cepgen::python

#endif
