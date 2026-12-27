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
#include "CepGenPython/Functional.h"
#include "CepGenPython/Utils.h"
// clang-format on

#include "CepGen/Core/Exception.h"
#include "CepGen/Core/ParametersDescription.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Test.h"

using namespace std;

int main(int argc, char* argv[]) {
  cepgen::ArgumentsParser(argc, argv).parse();

  const auto build = [](const string& expression, const vector<string>& variables) {
    return make_unique<cepgen::python::Functional>(cepgen::python::Functional::description().parameters() +
                                                   cepgen::utils::Functional::fromExpression(expression, variables));
  };
  {  // all functionals share the same Python interpreter, which must survive the destruction of any of them
    auto twice = build("2*x", {"x"});
    const auto sum = build("x+y", {"x", "y"});
    CG_TEST_EQUAL((*twice)(1.5), 3., "first functional");
    CG_TEST_EQUAL((*sum)({1.5, 2.}), 3.5, "second functional");
    twice.reset();
    CG_TEST_EQUAL((*sum)({1.5, 2.}), 3.5, "second functional, after destruction of the first one");
  }
  {  // no environment is left at this stage, but the interpreter is still running
    const auto inverse = build("1/x", {"x"});
    CG_TEST_EQUAL((*inverse)(2.), 0.5, "functional in a new environment");
    const auto division_by_zero = [&inverse]() { (void)(*inverse)(0.); };
    CG_TEST_EXCEPT(division_by_zero, "Python exception in evaluation");
    CG_TEST_EQUAL((*inverse)(4.), 0.25, "functional evaluation after a Python exception");
  }
  {  // functional built from an existing Python function
    const cepgen::python::Environment env(cepgen::ParametersList{});
    const auto mod = cepgen::python::defineModule("test", "def diff(a, b):\n  c = a - b\n  return c");
    const cepgen::python::Functional diff(mod.attr("diff"));
    const vector<string> expected_arguments{"a", "b"};
    CG_TEST_EQUAL(diff.arguments(), expected_arguments, "arguments of a Python function");
    CG_TEST_EQUAL(diff({3., 1.}), 2., "evaluation of a Python function");
  }
  const auto invalid_syntax = [&build]() { build("sqrt(x", {"x"}); };
  CG_TEST_EXCEPT(invalid_syntax, "invalid expression");

  CG_TEST_SUMMARY;
}
