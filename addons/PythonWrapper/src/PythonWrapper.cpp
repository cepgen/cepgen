/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2023-2026  Laurent Forthomme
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

#include <CepGen/Core/Exception.h>
#include <CepGen/FormFactors/Parameterisation.h>
#include <CepGen/Generator.h>
#include <CepGen/Modules/FormFactorsFactory.h>
#include <CepGen/Modules/PartonFluxFactory.h>
#include <CepGen/Modules/StructureFunctionsFactory.h>
#include <CepGen/PartonFluxes/CollinearFlux.h>
#include <CepGen/PartonFluxes/KTFlux.h>
#include <CepGen/Physics/PDG.h>
#include <CepGen/StructureFunctions/Parameterisation.h>
#include <CepGen/StructureFunctions/SigmaRatio.h>

#include <sstream>

#include "CepGenPython/Types.h"

namespace py = pybind11;

namespace {
  /// Singletons are owned by the C++ side, and are only exposed through their static members
  template <typename T>
  using singleton_class = py::class_<T, std::unique_ptr<T, py::nodelete> >;

  /// Convert a Python dictionary into a parameters list, keeping track of the ranges to allow for a two-way conversion
  cepgen::ParametersList parameters(const py::dict& dict) {
    return cepgen::python::dictToParametersList(dict, /* pairs_as_limits= */ true);
  }

  /// Expose the modules builder of a factory
  template <typename Factory>
  void expose_builder(py::module_& module, const char* name, const char* description) {
    const auto describe = [](const auto& mod) {
      std::ostringstream os;
      os << Factory::get().describeParameters(mod);
      return os.str();
    };
    singleton_class<Factory>(module, name, description)
        .def_static(
            "build",
            [](const std::string& mod, const py::dict& params) {
              return Factory::get().build(mod, parameters(params));
            },
            "Build a module from its name, and an optional set of parameters",
            py::arg("name"),
            py::arg("params") = py::dict())
        .def_static(
            "build",
            [](int mod, const py::dict& params) { return Factory::get().build(mod, parameters(params)); },
            "Build a module from its integer index, and an optional set of parameters",
            py::arg("index"),
            py::arg("params") = py::dict())
        .def_static(
            "build",
            [](const py::dict& params) { return Factory::get().build(parameters(params)); },
            "Build a module from a set of parameters, including its name (as 'mod_name')",
            py::arg("params"))
        .def_static(
            "describe",
            [describe](const std::string& mod) { return describe(mod); },
            "Describe a module and its parameters from its name",
            py::arg("name"))
        .def_static(
            "describe",
            [describe](int mod) { return describe(mod); },
            "Describe a module and its parameters from its integer index",
            py::arg("index"))
        .def_property_readonly_static(
            "modules", [](const py::object&) { return Factory::get().modules(); }, "List of modules names");
  }
}  // namespace

/// Python interfacing module definition
PYBIND11_MODULE(pycepgen, module) {
  cepgen::initialise();
  // fatal errors are translated into Python exceptions, and should not terminate the Python session
  cepgen::Exception::setFatalHandler([] {});

  // forward the complete message, rather than the fixed-size buffer returned by Exception::what()
  py::register_exception_translator([](std::exception_ptr exception) {
    try {
      if (exception)
        std::rethrow_exception(exception);
    } catch (const cepgen::Exception& error) {
      PyErr_SetString(PyExc_RuntimeError, error.message().c_str());
    }
  });

  py::class_<cepgen::Steerable>(module, "_Steerable", "base steerable object")
      .def_property(
          "parameters",
          [](const cepgen::Steerable& steerable) {
            return cepgen::python::parametersListToDict(steerable.parameters());
          },
          [](cepgen::Steerable& steerable, const py::dict& dict) { steerable.setParameters(parameters(dict)); },
          "Operational parameters")
      .def_property_readonly(
          "name",
          [](const cepgen::Steerable& steerable) { return steerable.parameters().getString(cepgen::MODULE_NAME); },
          "Module name");

  py::class_<cepgen::strfun::Parameterisation, cepgen::Steerable>(
      module, "_StructureFunctions", "nucleon structure functions modelling")
      .def("F2", &cepgen::strfun::Parameterisation::F2)
      .def("FL", &cepgen::strfun::Parameterisation::FL)
      .def("F1", &cepgen::strfun::Parameterisation::F1);

  expose_builder<cepgen::StructureFunctionsFactory>(
      module, "StructureFunctions", "nucleon structure functions modellings builder");

  py::class_<cepgen::sigrat::Parameterisation, cepgen::Steerable>(
      module, "_SigmaRatio", "L/T cross section ratio modelling")
      .def("__call__", [](const cepgen::sigrat::Parameterisation& parameterisation, double xbj, double q2) {
        double uncertainty{0.};
        const auto sigma_ratio = parameterisation(xbj, q2, uncertainty);
        return py::make_tuple(sigma_ratio, uncertainty);
      });

  expose_builder<cepgen::SigmaRatiosFactory>(module, "SigmaRatios", "L/T cross section ratio modellings builder");

  py::class_<cepgen::formfac::Parameterisation, cepgen::Steerable>(
      module, "_FormFactors", "nucleon electromagnetic form factors modelling")
      .def("__call__", &cepgen::formfac::Parameterisation::operator(), py::return_value_policy::reference_internal);

  py::class_<cepgen::formfac::FormFactors>(module, "FormFactorsValues", "nucleon electromagnetic form factors values")
      .def(py::init<>())
      .def_readonly("FE", &cepgen::formfac::FormFactors::FE, "Electric form factor")
      .def_readonly("FM", &cepgen::formfac::FormFactors::FM, "Magnetic form factor")
      .def_readonly("GE", &cepgen::formfac::FormFactors::GE, "Sachs electric form factor")
      .def_readonly("GM", &cepgen::formfac::FormFactors::GM, "Sachs magnetic form factor");

  expose_builder<cepgen::FormFactorsFactory>(
      module, "FormFactors", "nucleon electromagnetic form factors modellings builder");

  py::class_<cepgen::PartonFlux, cepgen::Steerable>(module, "_PartonFlux", "generic parton flux evaluator")
      .def_property_readonly("partonPdgId", &cepgen::PartonFlux::partonPdgId)
      .def_property_readonly("fragmenting", &cepgen::PartonFlux::fragmenting)
      .def_property_readonly("ktFactorised", &cepgen::PartonFlux::ktFactorised)
      .def(
          "__call__",
          [](const cepgen::PartonFlux& flux) -> py::object {
            if (flux.ktFactorised())
              return py::cast(&dynamic_cast<const cepgen::KTFlux&>(flux), py::return_value_policy::reference);
            return py::cast(&dynamic_cast<const cepgen::CollinearFlux&>(flux), py::return_value_policy::reference);
          },
          "Expose the flux evaluator object from its type");

  py::class_<cepgen::CollinearFlux, cepgen::PartonFlux>(
      module, "_CollinearFlux", "fractional momentum/virtuality-dependent parton flux evaluator")
      .def("fluxMX2", &cepgen::CollinearFlux::fluxMX2)
      .def("fluxQ2", &cepgen::CollinearFlux::fluxQ2);

  expose_builder<cepgen::CollinearFluxFactory>(module, "CollinearFluxes", "collinear parton fluxes builder");

  py::class_<cepgen::KTFlux, cepgen::PartonFlux>(
      module, "_KTFlux", "fractional momentum/(transverse-longitudinal) virtuality-dependent parton flux evaluator")
      .def("fluxMX2", &cepgen::KTFlux::fluxMX2)
      .def("fluxQ2", &cepgen::KTFlux::fluxQ2);

  expose_builder<cepgen::KTFluxFactory>(module, "KTFluxes", "kt-factorised parton fluxes builder");

  singleton_class<cepgen::PDG>(module, "PDG", "collection of particle definitions and properties")
      .def_static("colours", [](cepgen::pdgid_t pdgid) { return cepgen::PDG::get().colours(pdgid); })
      .def_static("mass", [](cepgen::pdgid_t pdgid) { return cepgen::PDG::get().mass(pdgid); })
      .def_static("width", [](cepgen::pdgid_t pdgid) { return cepgen::PDG::get().width(pdgid); })
      .def_static("charge", [](cepgen::pdgid_t pdgid) { return cepgen::PDG::get().charge(pdgid); });
}
