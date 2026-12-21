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

// clang-format off
#include "CepGenPython/Types.h"
// clang-format on

#include "CepGen/Core/Exception.h"

namespace py = pybind11;
using namespace std::string_literals;

namespace cepgen::python {
  bool isLimits(const py::handle& obj) {
    if (!isVectorOf<py::float_>(obj))
      return false;
    const auto size = py::len(obj);
    return size == 1 || size == 2;
  }

  ParametersList dictToParametersList(const py::dict& dict) {
    ParametersList out;
    for (const auto& [key, value] : dict) {
      const auto skey = py::isinstance<py::str>(key) || py::isinstance<py::bytes>(key) ? key.cast<std::string>()
                        : py::isinstance<py::int_>(key) ? py::str(key).cast<std::string>()  // integer-type key
                                                        : "invalid"s;
      try {
        if (py::isinstance<py::bool_>(value))  // to be checked before integers, as Python booleans are integers
          out.set(skey, value.cast<bool>());
        else if (py::isinstance<py::int_>(value))
          out.set(skey, value.cast<int>());
        else if (py::isinstance<py::float_>(value))
          out.set(skey, value.cast<double>());
        else if (py::isinstance<py::str>(value) || py::isinstance<py::bytes>(value))
          out.set(skey, value.cast<std::string>());
        else if (py::isinstance<py::dict>(value))
          out.set(skey, value.cast<ParametersList>());
        else if (isVectorOf<py::int_>(value))
          out.set(skey, value.cast<std::vector<int> >());
        else if (isVectorOf<py::float_>(value))
          out.set(skey, value.cast<std::vector<double> >());
        else if (isVectorOf<py::str, py::bytes>(value))
          out.set(skey, value.cast<std::vector<std::string> >());
        else if (isVector(value, isLimits))
          out.set(skey, value.cast<std::vector<Limits> >());
        else if (py::isinstance<py::tuple>(value) || py::isinstance<py::list>(value))
          out.set(skey, value.cast<std::vector<ParametersList> >());
        else if (value.is_none())
          out.set(skey, "None"s);
        else
          CG_WARNING("python:dictToParametersList")
              << "Invalid object (" << Py_TYPE(value.ptr())->tp_name << ") retrieved for key=" << skey
              << " when unpacking a dictionary/parameters list.";
      } catch (const py::cast_error&) {
        throw CG_ERROR("python:dictToParametersList")
            << "Failed to convert the Python object stored with key '" << skey
            << "' into a parameter: " << py::repr(value).cast<std::string>() << ".";
      }
    }
    return out;
  }

  py::dict parametersListToDict(const ParametersList& plist) {
    py::dict dict;
    for (const auto& key : plist.keys(true)) {
      const py::str py_key(key);
      if (plist.has<bool>(key))
        dict[py_key] = plist.get<bool>(key);
      else if (plist.has<int>(key))
        dict[py_key] = plist.get<int>(key);
      else if (plist.has<double>(key))
        dict[py_key] = plist.get<double>(key);
      else if (plist.has<std::string>(key))
        dict[py_key] = plist.get<std::string>(key);
      else if (plist.has<ParametersList>(key))
        dict[py_key] = plist.get<ParametersList>(key);
      else if (plist.has<Limits>(key))
        dict[py_key] = plist.get<Limits>(key);
      else if (plist.has<std::vector<int> >(key))
        dict[py_key] = py::tuple(py::cast(plist.get<std::vector<int> >(key)));
      else if (plist.has<std::vector<double> >(key))
        dict[py_key] = py::tuple(py::cast(plist.get<std::vector<double> >(key)));
      else if (plist.has<std::vector<std::string> >(key))
        dict[py_key] = py::tuple(py::cast(plist.get<std::vector<std::string> >(key)));
      else
        throw CG_ERROR("python:parametersListToDict")
            << "Parameters list has an untranslatable object for key=" << key << ".";
    }
    return dict;
  }
}  // namespace cepgen::python
