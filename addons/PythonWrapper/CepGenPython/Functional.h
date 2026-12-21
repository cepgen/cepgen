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

#ifndef CepGenPython_Functional_h
#define CepGenPython_Functional_h

#include <pybind11/pybind11.h>

#include "CepGen/Utils/Functional.h"
#include "CepGenPython/Environment.h"

namespace cepgen::python {
  class PYBIND11_EXPORT Functional final : public utils::Functional {
  public:
    explicit Functional(const ParametersList&);
    explicit Functional(const pybind11::object&);

    static ParametersDescription description();

    double eval() const override;
    const std::vector<std::string>& arguments() const;
    bool singleThreaded() const override { return true; }  ///< Python interpreter

  private:
    void parseArguments();  ///< Retrieve the list of arguments from the Python function definition

    const std::unique_ptr<Environment> environment_;  // to be destroyed after all Python objects
    const std::string name_;
    pybind11::object mod_;
    pybind11::object func_;
  };
}  // namespace cepgen::python

#endif
