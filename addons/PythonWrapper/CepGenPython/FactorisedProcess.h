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

#ifndef CepGenPython_FactorisedProcess_h
#define CepGenPython_FactorisedProcess_h

#include <pybind11/pybind11.h>

#include <memory>

#include "CepGen/Process/FactorisedProcess.h"

namespace cepgen::python {
  class Environment;
  class FactorisedProcess;
}  // namespace cepgen::python

namespace cepgen::python {
  /// Python-side base object of a user-defined factorised process
  /// \note Python users derive from this object (exposed as pycepgen.FactorisedProcess), and implement the
  ///  `computeFactorisedMatrixElement(self) -> float` method (and, optionally, `prepareFactorisedPhaseSpace(self)`).
  ///  The kinematics accessors are forwarded to the C++ process actually integrated by CepGen, which is attached to
  ///  this object once the Python instance is built.
  struct FactorisedProcessInterface {
    /// Build the interface from the steering parameters dictionary and the central system content (PDG ids)
    /// \note The parameters are kept as a Python object (a new reference is held) to avoid any conversion
    explicit FactorisedProcessInterface(PyObject* params, const std::vector<spdgid_t>& central_system)
        : central(central_system), parameters_(params) {
      Py_XINCREF(parameters_);
    }
    ~FactorisedProcessInterface() { Py_XDECREF(parameters_); }  // always destroyed by Python, with the GIL held
    FactorisedProcessInterface(const FactorisedProcessInterface&) = delete;
    FactorisedProcessInterface& operator=(const FactorisedProcessInterface&) = delete;

    /// Process steering parameters, as passed to the constructor
    PyObject* parameters() const { return parameters_; }
    /// C++ process this Python object is attached to (throws if not yet attached)
    const FactorisedProcess& process() const;  ///< (read-only: only the const accessors are reachable)

    std::vector<spdgid_t> central;      ///< Central system content (PDG ids)
    FactorisedProcess* proxy{nullptr};  ///< C++ process integrated by CepGen

  private:
    PyObject* parameters_;  ///< Process steering parameters (Python dictionary)
  };

  /// C++ proxy for a factorised process with Python matrix element
  /// \author Laurent Forthomme <laurent.forthomme@cern.ch>
  /// \date Dec 2026
  class FactorisedProcess final : public proc::FactorisedProcess {
  public:
    explicit FactorisedProcess(const ParametersList&);
    ~FactorisedProcess() override;

    proc::ProcessPtr clone() const override;
    bool singleThreaded() const override { return true; }  ///< One interpreter, one GIL

    static ParametersDescription description();

    //--- phase space point accessors (protected in the base classes), made public for the Python bindings
    using proc::FactorisedProcess::alphaEM;
    using proc::FactorisedProcess::alphaS;
    using proc::FactorisedProcess::mA;
    using proc::FactorisedProcess::mB;
    using proc::FactorisedProcess::mX;
    using proc::FactorisedProcess::mY;
    using proc::FactorisedProcess::pA;
    using proc::FactorisedProcess::pB;
    using proc::FactorisedProcess::pc;
    using proc::FactorisedProcess::pX;
    using proc::FactorisedProcess::pY;
    using proc::FactorisedProcess::q1;
    using proc::FactorisedProcess::q2;
    using proc::FactorisedProcess::s;
    using proc::FactorisedProcess::shat;
    using proc::FactorisedProcess::sqrtS;
    using proc::FactorisedProcess::t1;
    using proc::FactorisedProcess::t2;
    using proc::FactorisedProcess::that;
    using proc::FactorisedProcess::uhat;
    using proc::FactorisedProcess::wCM;
    using proc::FactorisedProcess::x1;
    using proc::FactorisedProcess::x2;

  private:
    void prepareFactorisedPhaseSpace() override;
    double computeFactorisedMatrixElement() override;

    struct PythonObjects;                             ///< Python objects handled by this process
    const std::shared_ptr<Environment> environment_;  ///< Python interpreter
    std::unique_ptr<PythonObjects> objects_;          ///< Collection of additional objects
  };

  inline const FactorisedProcess& FactorisedProcessInterface::process() const {
    if (!proxy)
      throw pybind11::value_error(
          "This Python process is not attached to a CepGen process: kinematics quantities are only available "
          "during the integration/generation (i.e. in prepareFactorisedPhaseSpace and "
          "computeFactorisedMatrixElement).");
    return *proxy;
  }
}  // namespace cepgen::python

#endif
