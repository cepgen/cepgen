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
#include "CepGen/Utils/String.h"

namespace py = pybind11;
using namespace std::string_literals;

namespace cepgen::python {
  bool isLimits(const py::handle& obj) {
    if (!isVectorOf<py::float_>(obj))
      return false;
    const auto size = py::len(obj);
    return size == 1 || size == 2;
  }

  /// Convert a dictionary key into a parameter name
  static std::string parameterName(const py::handle& key) {
    if (py::isinstance<py::str>(key) || py::isinstance<py::bytes>(key))
      return py::cast<std::string>(key);
    if (py::isinstance<py::int_>(key))  // integer-type key
      return py::cast<std::string>(py::str(key));
    return "invalid";
  }

  /// Set a parameter from a Python tuple or list
  static void setVector(ParametersList& plist, const std::string& name, const py::handle& value, bool pairs_as_limits) {
    if (pairs_as_limits && py::isinstance<py::tuple>(value) && isLimits(value) && py::len(value) == 2) {
      plist.set(name, py::cast<Limits>(value));
      return;
    }
    if (isVectorOf<py::int_>(value))
      plist.set(name, py::cast<std::vector<int> >(value));
    else if (isVectorOf<py::float_>(value))
      plist.set(name, py::cast<std::vector<double> >(value));
    else if (isVectorOf<py::str, py::bytes>(value))
      plist.set(name, py::cast<std::vector<std::string> >(value));
    else if (isVector(value, isLimits))
      plist.set(name, py::cast<std::vector<Limits> >(value));
    else {
      std::vector<ParametersList> collections;
      for (const auto& element : value) {
        if (!py::isinstance<py::dict>(element))
          throw py::cast_error("Only homogeneous vectors can be converted");
        collections.emplace_back(dictToParametersList(py::reinterpret_borrow<py::dict>(element), pairs_as_limits));
      }
      plist.set(name, collections);
    }
  }

  /// Set a parameter from any Python object
  static void setParameter(ParametersList& plist,
                           const std::string& name,
                           const py::handle& value,
                           bool pairs_as_limits) {
    if (py::isinstance<py::bool_>(value))  // to be checked before integers, as Python booleans are integers
      plist.set(name, py::cast<bool>(value));
    else if (py::isinstance<py::int_>(value))
      plist.set(name, py::cast<int>(value));
    else if (py::isinstance<py::float_>(value))
      plist.set(name, py::cast<double>(value));
    else if (py::isinstance<py::str>(value) || py::isinstance<py::bytes>(value))
      plist.set(name, py::cast<std::string>(value));
    else if (py::isinstance<py::dict>(value))
      plist.set(name, dictToParametersList(py::reinterpret_borrow<py::dict>(value), pairs_as_limits));
    else if (py::isinstance<py::tuple>(value) || py::isinstance<py::list>(value))
      setVector(plist, name, value, pairs_as_limits);
    else if (PyType_Check(value.ptr()))  // a class cannot be stored as is: keep an importable reference to it
      plist.set(name, objectReference(value));
    else if (value.is_none())
      plist.set(name, "None"s);
    else
      CG_WARNING("python:dictToParametersList")
          << "Invalid object (" << Py_TYPE(value.ptr())->tp_name << ") retrieved for key=" << name
          << " when unpacking a dictionary/parameters list.";
  }

  ParametersList dictToParametersList(const py::dict& dict, bool pairs_as_limits) {
    ParametersList out;
    for (const auto& [key, value] : dict) {
      const auto name = parameterName(key);
      try {
        setParameter(out, name, value, pairs_as_limits);
      } catch (const py::cast_error&) {
        throw CG_ERROR("python:dictToParametersList")
            << "Failed to convert the Python object stored with key '" << name
            << "' into a parameter: " << py::cast<std::string>(py::repr(value)) << ".";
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
      else if (plist.has<unsigned long long>(key))
        dict[py_key] = plist.get<unsigned long long>(key);
      else if (plist.has<std::vector<int> >(key))
        dict[py_key] = plist.get<std::vector<int> >(key);
      else if (plist.has<std::vector<double> >(key))
        dict[py_key] = plist.get<std::vector<double> >(key);
      else if (plist.has<std::vector<std::string> >(key))
        dict[py_key] = plist.get<std::vector<std::string> >(key);
      else if (plist.has<std::vector<Limits> >(key))
        dict[py_key] = plist.get<std::vector<Limits> >(key);
      else if (plist.has<std::vector<ParametersList> >(key))
        dict[py_key] = plist.get<std::vector<ParametersList> >(key);
      else if (plist.has<std::vector<std::vector<double> > >(key))
        dict[py_key] = plist.get<std::vector<std::vector<double> > >(key);
      else
        throw CG_ERROR("python:parametersListToDict")
            << "Parameters list has an untranslatable object for key=" << key << ".";
    }
    return dict;
  }

  std::string objectReference(const py::handle& object) {
    const auto module_name = py::cast<std::string>(object.attr("__module__")),
               qualified_name = py::cast<std::string>(object.attr("__qualname__"));
    if (qualified_name.find("<locals>") != std::string::npos)
      throw CG_ERROR("python:objectReference")
          << "Python object '" << qualified_name << "' (from module '" << module_name
          << "') is defined inside a function, and cannot be referenced. Define it at the module level instead.";
    return module_name + ":" + qualified_name;
  }

  py::object importObject(const std::string& reference) {
    // "module:qualified.name" (as produced by objectReference), or "module.name" for a top-level object
    auto separator = reference.find(':');
    const bool explicit_module = separator != std::string::npos;
    if (!explicit_module)
      separator = reference.rfind('.');
    if (separator == std::string::npos || separator == 0 || separator + 1 >= reference.size())
      throw CG_ERROR("python:importObject")
          << "Invalid Python object reference '" << reference << "'. Expected format: 'module:qualified.name'.";
    py::object object = py::module_::import(reference.substr(0, separator).data());
    for (const auto& attribute : utils::split(reference.substr(separator + 1), '.'))
      object = object.attr(attribute.data());
    return object;
  }
}  // namespace cepgen::python
