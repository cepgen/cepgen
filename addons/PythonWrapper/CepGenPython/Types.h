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

#ifndef CepGenPython_Types_h
#define CepGenPython_Types_h

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "CepGen/Core/ParametersList.h"
#include "CepGen/Utils/Limits.h"

namespace cepgen::python {
  /// Is this Python object a tuple or list, either empty or with a first element fulfilling a condition?
  template <typename F>
  inline bool isVector(const pybind11::handle& obj, const F& condition) {
    if (!pybind11::isinstance<pybind11::tuple>(obj) && !pybind11::isinstance<pybind11::list>(obj))
      return false;
    const auto sequence = pybind11::reinterpret_borrow<pybind11::sequence>(obj);
    return sequence.empty() || condition(pybind11::object(sequence[0]));
  }
  /// Is this Python object a tuple or list, either empty or with a first element of (any of) the given Python type(s)?
  template <typename... T>
  inline bool isVectorOf(const pybind11::handle& obj) {
    return isVector(obj, [](const auto& first) { return (pybind11::isinstance<T>(first) || ...); });
  }

  // pybind11 types have a hidden visibility: functions using them have to be explicitly exported to other libraries
  /// Is this Python object a tuple or list of one or two floats?
  PYBIND11_EXPORT bool isLimits(const pybind11::handle&);
  /// Convert a Python dictionary into a parameters list
  /// \param[in] pairs_as_limits Store tuples of two floats as limits (instead of a vector of floats)?
  PYBIND11_EXPORT ParametersList dictToParametersList(const pybind11::dict&, bool pairs_as_limits = false);
  /// Convert a parameters list into a Python dictionary
  PYBIND11_EXPORT pybind11::dict parametersListToDict(const ParametersList&);
  /// Importable reference ("module:qualified.name") to a Python class, as stored in a parameters list
  PYBIND11_EXPORT std::string objectReference(const pybind11::handle&);
  /// Retrieve a Python object from its importable reference ("module:qualified.name", or "module.name")
  PYBIND11_EXPORT pybind11::object importObject(const std::string&);
}  // namespace cepgen::python

namespace pybind11::detail {
  /// Conversion between a Python tuple/list of floats and a C++ limits object
  template <>
  struct type_caster<cepgen::Limits> {
    PYBIND11_TYPE_CASTER(cepgen::Limits, const_name("Limits"));

    bool load(handle src, bool) {
      if (!cepgen::python::isLimits(src))
        return false;
      const auto limits = pybind11::cast<std::vector<double> >(src);
      value = limits.size() == 1 ? cepgen::Limits{limits.at(0)} : cepgen::Limits{limits.at(0), limits.at(1)};
      return true;
    }
    static handle cast(const cepgen::Limits& limits, return_value_policy, handle) {
      return make_tuple(limits.min(), limits.max()).release();
    }
  };
  /// Conversion between a Python dictionary and a C++ parameters list
  template <>
  struct type_caster<cepgen::ParametersList> {
    PYBIND11_TYPE_CASTER(cepgen::ParametersList, const_name("ParametersList"));

    bool load(handle src, bool) {
      if (!isinstance<dict>(src))
        return false;
      value = cepgen::python::dictToParametersList(reinterpret_borrow<dict>(src));
      return true;
    }
    static handle cast(const cepgen::ParametersList& plist, return_value_policy, handle) {
      return cepgen::python::parametersListToDict(plist).release();
    }
  };
}  // namespace pybind11::detail

#endif
