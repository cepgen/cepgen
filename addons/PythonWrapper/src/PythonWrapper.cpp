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
#include <CepGen/Modules/ProcessFactory.h>
#include <CepGen/Modules/StructureFunctionsFactory.h>
#include <CepGen/PartonFluxes/CollinearFlux.h>
#include <CepGen/PartonFluxes/KTFlux.h>
#include <CepGen/Physics/Momentum.h>
#include <CepGen/Physics/PDG.h>
#include <CepGen/StructureFunctions/Parameterisation.h>
#include <CepGen/StructureFunctions/SigmaRatio.h>

#include <sstream>

#include "CepGenPython/FactorisedProcess.h"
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
  void expose_builder(py::module_& module_, const char* name, const char* description) {
    const auto describe = [](const auto& mod) {
      std::ostringstream os;
      os << Factory::get().describeParameters(mod);
      return os.str();
    };
    singleton_class<Factory>(module_, name, description)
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

  /// Python accessor to a kinematics quantity of the C++ process a Python process object is attached to
  /// \note Only const member functions match this signature: for an overloaded accessor (e.g. pA), passing its
  ///  address selects the read-only overload
  template <typename R, typename C>
  auto process_accessor(R (C::*accessor)() const) {
    return [accessor](const cepgen::python::FactorisedProcessInterface& self) { return (self.process().*accessor)(); };
  }
}  // namespace

/// Python interfacing module definition
PYBIND11_MODULE(pycepgen, module_) {
  if (!cepgen::ProcessFactory::get().has("python")) {
    cepgen::initialise();
    // fatal errors are translated into Python exceptions, and should not terminate the Python session
    cepgen::Exception::setFatalHandler([] {});
  }

  // forward the complete message, rather than the fixed-size buffer returned by Exception::what()
  py::register_exception_translator([](std::exception_ptr exception) {
    try {
      if (exception)
        std::rethrow_exception(exception);
    } catch (const cepgen::Exception& error) {
      PyErr_SetString(PyExc_RuntimeError, error.message().c_str());
    }
  });

  py::class_<cepgen::Steerable>(module_, "_Steerable", "base steerable object")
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
      module_, "_StructureFunctions", "nucleon structure functions modelling")
      .def("F2", &cepgen::strfun::Parameterisation::F2)
      .def("FL", &cepgen::strfun::Parameterisation::FL)
      .def("F1", &cepgen::strfun::Parameterisation::F1);

  expose_builder<cepgen::StructureFunctionsFactory>(
      module_, "StructureFunctions", "nucleon structure functions modellings builder");

  py::class_<cepgen::sigrat::Parameterisation, cepgen::Steerable>(
      module_, "_SigmaRatio", "L/T cross section ratio modelling")
      .def("__call__", [](const cepgen::sigrat::Parameterisation& parameterisation, double xbj, double q2) {
        double uncertainty{0.};
        const auto sigma_ratio = parameterisation(xbj, q2, uncertainty);
        return py::make_tuple(sigma_ratio, uncertainty);
      });

  expose_builder<cepgen::SigmaRatiosFactory>(module_, "SigmaRatios", "L/T cross section ratio modellings builder");

  py::class_<cepgen::formfac::Parameterisation, cepgen::Steerable>(
      module_, "_FormFactors", "nucleon electromagnetic form factors modelling")
      .def("__call__", &cepgen::formfac::Parameterisation::operator(), py::return_value_policy::reference_internal);

  py::class_<cepgen::formfac::FormFactors>(module_, "FormFactorsValues", "nucleon electromagnetic form factors values")
      .def(py::init<>())
      .def_readonly("FE", &cepgen::formfac::FormFactors::FE, "Electric form factor")
      .def_readonly("FM", &cepgen::formfac::FormFactors::FM, "Magnetic form factor")
      .def_readonly("GE", &cepgen::formfac::FormFactors::GE, "Sachs electric form factor")
      .def_readonly("GM", &cepgen::formfac::FormFactors::GM, "Sachs magnetic form factor");

  expose_builder<cepgen::FormFactorsFactory>(
      module_, "FormFactors", "nucleon electromagnetic form factors modellings builder");

  py::class_<cepgen::PartonFlux, cepgen::Steerable>(module_, "_PartonFlux", "generic parton flux evaluator")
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
      module_, "_CollinearFlux", "fractional momentum/virtuality-dependent parton flux evaluator")
      .def("fluxMX2", &cepgen::CollinearFlux::fluxMX2)
      .def("fluxQ2", &cepgen::CollinearFlux::fluxQ2);

  expose_builder<cepgen::CollinearFluxFactory>(module_, "CollinearFluxes", "collinear parton fluxes builder");

  py::class_<cepgen::KTFlux, cepgen::PartonFlux>(
      module_, "_KTFlux", "fractional momentum/(transverse-longitudinal) virtuality-dependent parton flux evaluator")
      .def("fluxMX2", &cepgen::KTFlux::fluxMX2)
      .def("fluxQ2", &cepgen::KTFlux::fluxQ2);

  expose_builder<cepgen::KTFluxFactory>(module_, "KTFluxes", "kt-factorised parton fluxes builder");

  singleton_class<cepgen::PDG>(module_, "PDG", "collection of particle definitions and properties")
      .def_static("colours", [](cepgen::pdgid_t pdgid) { return cepgen::PDG::get().colours(pdgid); })
      .def_static("mass", [](cepgen::pdgid_t pdgid) { return cepgen::PDG::get().mass(pdgid); })
      .def_static("width", [](cepgen::pdgid_t pdgid) { return cepgen::PDG::get().width(pdgid); })
      .def_static("charge", [](cepgen::pdgid_t pdgid) { return cepgen::PDG::get().charge(pdgid); });

  py::class_<cepgen::Momentum>(module_, "Momentum", "a four-momentum (in GeV)")
      .def(py::init<double, double, double, double>(),
           py::arg("px") = 0.,
           py::arg("py") = 0.,
           py::arg("pz") = 0.,
           py::arg("energy") = -1.)
      .def_static("fromPtEtaPhiM", &cepgen::Momentum::fromPtEtaPhiM)
      .def_static("fromPxPyPzE", &cepgen::Momentum::fromPxPyPzE)
      .def_static("fromPxPyPzM", &cepgen::Momentum::fromPxPyPzM)
      .def_property_readonly("px", &cepgen::Momentum::px)
      .def_property_readonly("py", &cepgen::Momentum::py)
      .def_property_readonly("pz", &cepgen::Momentum::pz)
      .def_property_readonly("energy", &cepgen::Momentum::energy)
      .def_property_readonly("p", &cepgen::Momentum::p)
      .def_property_readonly("pt", &cepgen::Momentum::pt)
      .def_property_readonly("mass", &cepgen::Momentum::mass)
      .def_property_readonly("mass2", &cepgen::Momentum::mass2)
      .def_property_readonly("theta", &cepgen::Momentum::theta)
      .def_property_readonly("phi", &cepgen::Momentum::phi)
      .def_property_readonly("eta", &cepgen::Momentum::eta)
      .def_property_readonly("rapidity", &cepgen::Momentum::rapidity)
      .def("threeProduct", &cepgen::Momentum::threeProduct)
      .def("fourProduct", &cepgen::Momentum::fourProduct)
      .def("__add__", [](const cepgen::Momentum& a, const cepgen::Momentum& b) { return a + b; })
      .def("__sub__", [](const cepgen::Momentum& a, const cepgen::Momentum& b) { return a - b; })
      .def("__neg__", [](const cepgen::Momentum& a) { return -a; })
      .def("__mul__", [](const cepgen::Momentum& a, double b) { return a * b; })
      .def("__rmul__", [](const cepgen::Momentum& a, double b) { return b * a; })
      .def("__repr__", [](const cepgen::Momentum& mom) {
        std::ostringstream os;
        os << "Momentum(px=" << mom.px() << ", py=" << mom.py() << ", pz=" << mom.pz() << ", energy=" << mom.energy()
           << ")";
        return os.str();
      });

  py::class_<cepgen::python::FactorisedProcessInterface>(
      module_,
      "FactorisedProcess",
      py::dynamic_attr(),
      "base class for a parton-factorised process defined in Python\n\n"
      "Derive from it, pass the central system content (PDG ids) to its "
      "constructor, and implement computeFactorisedMatrixElement(self) -> float.")
      .def(py::init([](const py::dict& params, const std::vector<cepgen::spdgid_t>& central) {
             return std::make_unique<cepgen::python::FactorisedProcessInterface>(params.ptr(), central);
           }),
           py::arg("params") = py::dict(),
           py::arg("central") = std::vector<cepgen::spdgid_t>{})
      .def_property_readonly(
          "parameters",
          [](const cepgen::python::FactorisedProcessInterface& self) {
            return py::reinterpret_borrow<py::object>(self.parameters());
          },
          "process steering parameters (dictionary)")
      .def_readwrite(
          "central", &cepgen::python::FactorisedProcessInterface::central, "central system content (PDG ids)")
      .def_property_readonly(
          "attached",
          [](const cepgen::python::FactorisedProcessInterface& self) { return self.proxy != nullptr; },
          "is this object attached to a CepGen process?")
      .def(
          "computeFactorisedMatrixElement",
          [](const cepgen::python::FactorisedProcessInterface&) -> double {
            throw py::type_error("computeFactorisedMatrixElement must be implemented by the derived process class");
          },
          "factorised matrix element (event weight) for the current phase space point")
      .def(
          "prepareFactorisedPhaseSpace",
          [](const cepgen::python::FactorisedProcessInterface&) {},
          "called once the process kinematics is set, before the integration")
      .def("sqrtS", process_accessor(&cepgen::python::FactorisedProcess::sqrtS), "two-beam centre of mass energy (GeV)")
      .def("s",
           process_accessor(&cepgen::python::FactorisedProcess::s),
           "two-beam squared centre of mass energy (GeV^2)")
      .def("shat", process_accessor(&cepgen::python::FactorisedProcess::shat), "partonic s-hat (GeV^2)")
      .def("that", process_accessor(&cepgen::python::FactorisedProcess::that), "partonic t-hat (GeV^2)")
      .def("uhat", process_accessor(&cepgen::python::FactorisedProcess::uhat), "partonic u-hat (GeV^2)")
      .def("wCM", process_accessor(&cepgen::python::FactorisedProcess::wCM), "two-parton centre of mass energy (GeV)")
      .def("mA",
           process_accessor(&cepgen::python::FactorisedProcess::mA),
           "positive-z incoming beam particle mass (GeV)")
      .def("mB",
           process_accessor(&cepgen::python::FactorisedProcess::mB),
           "negative-z incoming beam particle mass (GeV)")
      .def("mX",
           process_accessor(&cepgen::python::FactorisedProcess::mX),
           "positive-z outgoing beam particle mass (GeV)")
      .def("mY",
           process_accessor(&cepgen::python::FactorisedProcess::mY),
           "negative-z outgoing beam particle mass (GeV)")
      .def("x1",
           process_accessor(&cepgen::python::FactorisedProcess::x1),
           "positive-z incoming parton longitudinal momentum fraction")
      .def("x2",
           process_accessor(&cepgen::python::FactorisedProcess::x2),
           "negative-z incoming parton longitudinal momentum fraction")
      .def("t1",
           process_accessor(&cepgen::python::FactorisedProcess::t1),
           "positive-z incoming parton virtuality (GeV^2)")
      .def("t2",
           process_accessor(&cepgen::python::FactorisedProcess::t2),
           "negative-z incoming parton virtuality (GeV^2)")
      .def("q1", process_accessor(&cepgen::python::FactorisedProcess::q1), "positive-z incoming parton 4-momentum")
      .def("q2", process_accessor(&cepgen::python::FactorisedProcess::q2), "negative-z incoming parton 4-momentum")
      .def("pA",
           process_accessor(&cepgen::python::FactorisedProcess::pA),
           "positive-z incoming beam particle 4-momentum")
      .def("pB",
           process_accessor(&cepgen::python::FactorisedProcess::pB),
           "negative-z incoming beam particle 4-momentum")
      .def("pX",
           process_accessor(&cepgen::python::FactorisedProcess::pX),
           "positive-z outgoing beam particle 4-momentum")
      .def("pY",
           process_accessor(&cepgen::python::FactorisedProcess::pY),
           "negative-z outgoing beam particle 4-momentum")
      .def(
          "pc",
          [](const cepgen::python::FactorisedProcessInterface& self, size_t i) { return self.process().pc(i); },
          py::arg("i"),
          "i-th central particle 4-momentum")
      .def(
          "alphaEM",
          [](const cepgen::python::FactorisedProcessInterface& self, double q) { return self.process().alphaEM(q); },
          py::arg("q"),
          "electromagnetic running coupling at scale q (GeV)")
      .def(
          "alphaS",
          [](const cepgen::python::FactorisedProcessInterface& self, double q) { return self.process().alphaS(q); },
          py::arg("q"),
          "strong running coupling at scale q (GeV)");
}
