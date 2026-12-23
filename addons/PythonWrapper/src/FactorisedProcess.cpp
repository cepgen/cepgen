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
#include "CepGenPython/FactorisedProcess.h"
#include "CepGenPython/Environment.h"
#include "CepGenPython/Error.h"
#include "CepGenPython/Types.h"
// clang-format on

#include <cstdio>

#include "CepGen/Core/Exception.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Utils/RandomGenerator.h"

namespace py = pybind11;

using namespace cepgen::python;
using namespace std::string_literals;

struct __attribute__((visibility("hidden"))) FactorisedProcess::PythonObjects {
  py::object instance;        ///< User-defined Python process object
  py::object matrix_element;  ///< Bound matrix element method
  py::object prepare;         ///< Bound phase space preparation method (if overridden)
};

FactorisedProcess::FactorisedProcess(const ParametersList& params)
    : cepgen::proc::FactorisedProcess(params),
      environment_(std::make_shared<Environment>(steer<ParametersList>("environment"))),
      objects_(std::make_unique<PythonObjects>()) {
  const auto reference = steer<std::string>("processClass");
  if (reference.empty())
    throw CG_ERROR("python:FactorisedProcess")
        << "A Python process class must be provided through the 'processClass' parameter, either as the class "
           "object itself (e.g. 'processClass = MyProcess' in a steering card), or as an importable reference "
           "string (e.g. 'processClass = \"my_module:MyProcess\"').";
  py::gil_scoped_acquire gil;
  try {
    if (const auto& path = steer<std::string>("path"); !path.empty())  // user-specified module location
      py::module_::import("sys").attr("path").attr("insert")(0, path);
    const auto base_class = py::module_::import("pycepgen").attr("FactorisedProcess");  // registers the base type
    const auto process_class = importObject(reference);
    if (!PyType_Check(process_class.ptr()) || !PyObject_IsSubclass(process_class.ptr(), base_class.ptr()))
      throw CG_ERROR("python:FactorisedProcess")
          << "Python object '" << reference << "' is not a class deriving from pycepgen.FactorisedProcess.";
    for (const auto* method : {"computeFactorisedMatrixElement"})
      if (process_class.attr(method).is(base_class.attr(method)))
        throw CG_ERROR("python:FactorisedProcess")
            << "Python process '" << reference << "' does not implement the '" << method << "' method.";

    objects_->instance = process_class(parametersListToDict(params_));
    auto& interface = py::cast<FactorisedProcessInterface&>(objects_->instance);
    if (interface.central.empty())
      throw CG_ERROR("python:FactorisedProcess")
          << "Python process '" << reference
          << "' did not define its central system. Pass the list of PDG ids to the base class constructor, "
             "e.g. 'super().__init__(params, [13, -13])'.";
    interface.proxy = this;
    setCentral(interface.central);

    objects_->matrix_element = objects_->instance.attr("computeFactorisedMatrixElement");
    if (!process_class.attr("prepareFactorisedPhaseSpace").is(base_class.attr("prepareFactorisedPhaseSpace")))
      objects_->prepare = objects_->instance.attr("prepareFactorisedPhaseSpace");
  } catch (py::error_already_set& error) {
    error.restore();
    throw PY_ERROR << "Failed to build the Python process '" << reference << "'.";
  }
  CG_DEBUG("python:FactorisedProcess") << "Python process '" << reference << "' built with central system " << central()
                                       << ".";
}

FactorisedProcess::~FactorisedProcess() {
  try {
    if (!Py_IsInitialized())  // interpreter already gone: nothing to release safely
      return;
    const py::gil_scoped_acquire gil;
    if (objects_->instance && py::isinstance<FactorisedProcessInterface>(objects_->instance))
      py::cast<FactorisedProcessInterface&>(objects_->instance).proxy = nullptr;  // if the Python object outlives us
    objects_.reset();  // release all Python references while the GIL is held
  } catch (...) {  // a destructor should never throw
    std::fputs("Failed to release the Python objects of a Python-defined process.\n", stderr);
  }
}

cepgen::proc::ProcessPtr FactorisedProcess::clone() const { return std::make_unique<FactorisedProcess>(parameters()); }

void FactorisedProcess::prepareFactorisedPhaseSpace() {
  if (!objects_->prepare)
    return;
  py::gil_scoped_acquire gil;
  try {
    objects_->prepare();
  } catch (py::error_already_set& error) {
    error.restore();
    throw PY_ERROR << "Python process phase space preparation failed.";
  }
}

double FactorisedProcess::computeFactorisedMatrixElement() {
  py::gil_scoped_acquire gil;
  py::object value;
  try {
    value = objects_->matrix_element();
  } catch (py::error_already_set& error) {
    error.restore();
    throw PY_ERROR << "Python matrix element evaluation failed.";
  }
  try {
    return py::cast<double>(value);
  } catch (const py::cast_error&) {
    throw CG_ERROR("python:FactorisedProcess:me")
        << "Python matrix element did not return a floating point value: " << py::cast<std::string>(py::repr(value))
        << ".";
  }
}

cepgen::ParametersDescription FactorisedProcess::description() {
  auto desc = proc::FactorisedProcess::description();
  desc.setDescription("Python-defined factorised process");
  desc.add("processClass", ""s)
      .setDescription(
          "Python process class (deriving from pycepgen.FactorisedProcess), or its importable reference "
          "('module:ClassName')");
  desc.add("path", ""s).setDescription("additional path to prepend to the Python search path (for references)");
  desc.add("environment", Environment::description()).setDescription("Python environment steering");
  return desc;
}
using PythonFactorisedProcess = cepgen::python::FactorisedProcess;
REGISTER_PROCESS("python", PythonFactorisedProcess);
