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
#include "CepGenPython/Functional.h"
#include "CepGenPython/Error.h"
#include "CepGenPython/Types.h"
#include "CepGenPython/Utils.h"
// clang-format on

#include "CepGen/Core/Exception.h"
#include "CepGen/Modules/FunctionalFactory.h"
#include "CepGen/Utils/String.h"

namespace py = pybind11;
using namespace std::string_literals;

namespace cepgen::python {
  Functional::Functional(const ParametersList& params)
      : utils::Functional(params),
        environment_(new Environment(steer<ParametersList>("environment"))),
        name_(steerName()) {
    const auto cmd = "from math import *\n"s + "def " + steer<std::string>("functionName") + "("s +
                     utils::merge(vars_, ",") + ") -> float:\n" + "\treturn " +
                     utils::replaceAll(expression_, {{"^", "**"}}) + "\n";
    CG_DEBUG("python:Functional") << "Will compile Python expression:\n" << cmd;
    try {
      mod_ = defineModule("functional", cmd);
      func_ = mod_.attr(steer<std::string>("functionName").data());
      parseArguments();
    } catch (py::error_already_set& error) {
      error.restore();
      throw PY_ERROR << "Failed to initialise the Python functional with \"" << expression_ << "\".";
    }
  }

  Functional::Functional(const py::object& obj)
      : utils::Functional(ParametersList()), name_(py::cast<std::string>(obj.attr("__name__"))), func_(obj) {
    // Python environment is not needed, as it is already assumed to be present (if a Python object is given as an argument...)
    CG_DEBUG("python:Functional") << "Functional '" << name_ << "' parsed from object.";
    parseArguments();
  }

  void Functional::parseArguments() {
    if (!py::isinstance<py::function>(func_))
      throw CG_ERROR("python:Functional") << "Failed to retrieve/cast the object to a Python functional.";
    if (!py::hasattr(func_, "__code__")) {
      CG_WARNING("python:Functional") << "Python code object was not retrieved from function '" << name_
                                      << "' object. Cannot count the arguments.";
      return;
    }
    const py::object code = func_.attr("__code__");
    vars_ = py::cast<std::vector<std::string> >(code.attr("co_varnames"));  // arguments, followed by local variables
    vars_.resize(py::cast<size_t>(code.attr("co_argcount")));
    values_.resize(vars_.size());
    CG_DEBUG("python:Functional") << "List of arguments unpacked for function '" << name_ << "': " << vars_ << ".";
  }

  double Functional::eval() const {
    try {
      py::tuple arguments(values_.size());
      for (size_t i = 0; i < values_.size(); ++i)
        arguments[i] = values_.at(i);
      const py::object value = func_(*arguments);
      if (py::isinstance<py::float_>(value))
        return py::cast<double>(value);
      if (isVectorOf<py::float_>(value)) {
        const auto vec = py::cast<std::vector<double> >(value);
        if (vec.empty())
          throw CG_ERROR("python:Functional:eval") << "Empty result vector returned from function '" << name_ << "'.";
        if (vec.size() > 1)
          CG_WARNING("python:Functional") << "Invalid size for return vector of function '" << name_
                                          << "': " << vec.size() << ". Values: " << vec << ".";
        return vec.at(0);
      }
      throw CG_ERROR("python:Functional:eval") << "Invalid return type for function '" << name_
                                               << "' call: " << py::cast<std::string>(py::repr(value)) << ".";
    } catch (py::error_already_set& error) {
      error.restore();
      throw PY_ERROR << "Failed to call the function '" << name_ << "' with arguments=" << values_ << ".";
    }
  }

  const std::vector<std::string>& Functional::arguments() const { return vars_; }

  ParametersDescription Functional::description() {
    auto desc = utils::Functional::description();
    desc.setDescription("Python mathematical expression evaluator");
    desc.add("functionName", "custom_functional"s)
        .setDescription("Python function name (in case multiple instance have to be declared in a same environment)");
    return desc;
  }
}  // namespace cepgen::python
using PythonFunctional = cepgen::python::Functional;
REGISTER_FUNCTIONAL("python", PythonFunctional);
