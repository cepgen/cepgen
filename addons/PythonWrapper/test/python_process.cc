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

#include "CepGen/Core/Exception.h"
#include "CepGen/Core/GeneratorWorker.h"
#include "CepGen/Core/RunParameters.h"
#include "CepGen/Generator.h"
#include "CepGen/Integration/ProcessIntegrand.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Modules/RandomGeneratorFactory.h"
#include "CepGen/Process/Process.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/RandomGenerator.h"
#include "CepGen/Utils/Test.h"

using namespace std::string_literals;

/// Compare, point by point, the C++ on-shell γγ → μ⁺μ⁻ process and its Python re-implementation
int main(int argc, char* argv[]) {
  int num_points;
  int seed;
  std::string python_card;
  std::string reference_process;
  std::string rng_name;
  cepgen::ArgumentsParser(argc, argv)
      .addOptionalArgument("num-points,n", "number of phase space points to compare", &num_points, 1'000'000)
      .addOptionalArgument("python-card,p", "Python process card", &python_card, "Cards/pptoll_python_cfg.py"s)
      .addOptionalArgument("reference-process,r", "C++ reference process", &reference_process, "pptoff"s)
      .addOptionalArgument("random-generator,g", "random number generator", &rng_name, "stl"s)
      .addOptionalArgument("seed,s", "random number generator seed", &seed, 42)
      .parse();
  cepgen::initialise();

  CG_TEST(cepgen::ProcessFactory::get().has("python"), "Python process registered");

  cepgen::Generator gen_python;
  cepgen::Generator gen_reference;
  gen_python.parseRunParameters(python_card);
  gen_reference.parseRunParameters(python_card);
  auto reference_parameters = gen_python.runParameters().process().parameters();
  reference_parameters.setName(reference_process).set("method", 0);  // on-shell matrix element
  reference_parameters.erase("processClass");
  gen_reference.runParameters().setProcess(cepgen::ProcessFactory::get().build(reference_parameters));

  // the integrated processes are clones of the steered ones, initialised once the generator worker is built
  const auto phase_space_dimension = [](cepgen::Generator& gen) -> size_t {
    const auto previous_handler = cepgen::Exception::setFatalHandler([] {});
    try {
      gen.computePoint({});  // builds the generator worker, then refuses the empty point
    } catch (const cepgen::Exception&) {
    }
    cepgen::Exception::setFatalHandler(previous_handler);
    return gen.generatorWorker().integrand().process().ndim();
  };
  const auto ndim = phase_space_dimension(gen_python);
  CG_TEST(ndim > 0, "non-trivial phase space");
  CG_TEST_EQUAL(ndim, phase_space_dimension(gen_reference), "phase space dimension");

  const auto rng = cepgen::RandomGeneratorFactory::get().build(
      rng_name, cepgen::ParametersList().set<unsigned long long>("seed", seed));
  std::vector<double> coordinates(ndim);
  size_t num_mismatches = 0, num_non_zero = 0, num_zero_mismatches = 0;
  double max_relative_difference = 0.;
  for (int i = 0; i < num_points; ++i) {
    for (auto& coordinate : coordinates)
      coordinate = rng->uniform();
    const auto weight_python = gen_python.computePoint(coordinates),
               weight_reference = gen_reference.computePoint(coordinates);
    if ((weight_python == 0.) != (weight_reference == 0.)) {
      ++num_zero_mismatches;
      continue;
    }
    if (weight_reference == 0.)
      continue;
    ++num_non_zero;
    const auto relative_difference = std::fabs(weight_python / weight_reference - 1.);
    max_relative_difference = std::max(max_relative_difference, relative_difference);
    if (relative_difference > 1.e-10)
      ++num_mismatches;
  }
  CG_LOG << "Compared " << num_points << " points (" << num_non_zero << " with non-zero weight), "
         << "max relative difference: " << max_relative_difference << ".";
  CG_TEST(num_non_zero > 0, "non-zero weights sampled");
  CG_TEST_EQUAL(num_zero_mismatches, 0ul, "same phase space acceptance");
  CG_TEST_EQUAL(num_mismatches, 0ul, "same weights at 1e-10 relative precision");

  // a Python class not implementing the matrix element must be refused at construction time
  CG_TEST_EXCEPT(
      [] {
        cepgen::ProcessFactory::get().build(
            "python", cepgen::ParametersList().set("processClass", "pycepgen:FactorisedProcess"s));
      },
      "base class without matrix element refused");

  CG_TEST_SUMMARY;
}
