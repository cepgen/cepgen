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

// clang-format off
#include "CepGenPython/Environment.h"
#include "CepGenPython/Error.h"
#include "CepGenPython/Types.h"
// clang-format on

#include "CepGen/Core/Exception.h"
#include "CepGen/Integration/Integrand.h"
#include "CepGen/Integration/Integrator.h"
#include "CepGen/Modules/IntegratorFactory.h"
#include "CepGen/Utils/String.h"

namespace py = pybind11;
using namespace std::string_literals;

namespace cepgen::python {
  class PYBIND11_EXPORT Integrator final : public cepgen::Integrator {
  public:
    explicit Integrator(const ParametersList& params)
        : cepgen::Integrator(params), env_(ParametersList().setName("python_integrator")) {
      try {
        func_ = py::module_::import(steer<std::string>("module").data()).attr("integrate");
      } catch (py::error_already_set& error) {
        error.restore();
        throw PY_ERROR << "Failed to retrieve the integrate() function from the Python module '"
                       << steer<std::string>("module") << "'.";
      }
      if (!py::isinstance<py::function>(func_))
        throw CG_ERROR("python:Integrator") << "Failed to retrieve/cast the object to a Python functional.";
    }

    static ParametersDescription description() {
      auto desc = cepgen::Integrator::description();
      desc.setDescription("Python integration algorithm");
      desc.add("module", "IntegrationAlgos.Vegas"s)
          .setDescription("name of the Python module embedding the integrate() function");
      desc.add("iterations", 10);
      desc.add("evals", 1000);
      return desc;
    }

    Value run(Integrand& integrand, const std::vector<Limits>& range) override {
      std::exception_ptr integrand_error;  // any C++ exception is to be forwarded through the Python algorithm
      const py::cpp_function function(
          [&integrand, &integrand_error](const std::vector<double>& coordinates) {
            try {
              return integrand.eval(coordinates);
            } catch (...) {
              integrand_error = std::current_exception();
              throw;
            }
          },
          py::name("integrand"),
          "A python-wrapped integrand");
      try {
        const py::object value =
            func_(function, integrand.size(), steer<int>("iterations"), 1000, steer<int>("evals"), range);
        if (!isVectorOf<py::float_>(value) || py::len(value) < 2)
          throw CG_FATAL("python:Integrator")
              << "Wrong result returned from Python's integration algorithm: " << py::cast<std::string>(py::repr(value))
              << ".";
        const auto vals = py::cast<std::vector<double> >(value);
        return Value{vals.at(0), vals.at(1)};
      } catch (py::error_already_set& error) {
        if (integrand_error)
          std::rethrow_exception(integrand_error);
        error.restore();
        throw PY_ERROR << "Failed to run the Python integration algorithm.";
      }
    }

    bool singleThreaded() const override { return true; }  ///< Python interpreter

  private:
    const Environment env_;  // to be destroyed after all Python objects
    py::object func_;
  };
}  // namespace cepgen::python
using PythonIntegrator = cepgen::python::Integrator;
REGISTER_INTEGRATOR("python", PythonIntegrator);
