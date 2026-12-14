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

#include <cmath>
#include <vector>

#include "CepGen/Generator.h"
#include "CepGen/Modules/RandomGeneratorFactory.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/RandomGenerator.h"
#include "CepGen/Utils/ResonanceModel.h"
#include "CepGen/Utils/Test.h"

using namespace cepgen;

int main(int argc, char* argv[]) {
  cepgen::ArgumentsParser(argc, argv).parse();

  cepgen::initialise();
  const double mass = 1500.;
  const auto base = ParametersList().set<double>("mass", mass);
  const std::vector<std::pair<std::string, ParametersList> > models{
      {"breitWigner", ParametersList(base).set<double>("width", 20.)},
      {"gaussian", ParametersList(base).set<double>("sigma", 15.)},
      {"crystalBall", ParametersList(base).set<double>("sigma", 15.).set<double>("alpha", 1.5).set<double>("n", 3.)},
      {"doubleCrystalBall",
       ParametersList(base)
           .set<double>("sigma", 15.)
           .set<double>("alpha", 1.5)
           .set<double>("n", 3.)
           .set<double>("alphaR", 2.)
           .set<double>("nR", 5.)}};

  {  // invalid parameters are refused
    const auto throws = [](const std::string& name, const ParametersList& plist) {
      try {
        ResonanceModelFactory::get().build(name, plist);
      } catch (const Exception&) {
        return true;
      }
      return false;
    };
    CG_TEST(throws("breitWigner", ParametersList()), "BW: unset mass");
    CG_TEST(throws("breitWigner", ParametersList(base)), "BW: unset width");
    CG_TEST(throws("gaussian", ParametersList(base).set<double>("sigma", -1.)), "Gaussian: negative sigma");
    CG_TEST(throws("crystalBall", ParametersList(base).set<double>("n", 1.)), "CB: non-normalisable tail");
  }

  const auto rng = RandomGeneratorFactory::get().build("stl");
  const auto integrate = [](const ResonanceModel& shape, const Limits& limits, size_t num_points = 400000) {
    const auto step = limits.range() / num_points;
    double sum = 0.;
    for (size_t i = 0; i < num_points; ++i)
      sum += shape.pdf(limits.min() + (i + 0.5) * step) * step;
    return sum;
  };
  for (const auto& [name, plist] : models) {
    const auto shape = ResonanceModelFactory::get().build(name, plist);
    // normalisation: BW tails (power-law in s) beyond the integration range are the only non-negligible bit
    CG_TEST_SET_PRECISION(1.e-2);
    CG_TEST_EQUIV(integrate(*shape, {1.e-3, 30. * mass}, 3000000), 1., name + ": normalised pdf");

    const auto window = 25. * shape->scale();
    const auto lo = std::max(1.e-3, mass - window), hi = mass + window;
    shape->initialise(Limits{lo, hi});
    const auto& sampler = *shape;
    CG_TEST_SET_PRECISION(1.e-5);
    CG_TEST_EQUIV(sampler.fraction(), integrate(*shape, {lo, hi}), name + ": window fraction");
    CG_TEST(sampler.fraction() <= 1. + 1.e-5, name + ": window fraction is at most unity");

    // sampling is unbiased: <w> = window fraction, <w m^2> = int p m^2, and the weights are almost constant
    const size_t num_samples = 200000;
    double sum_w = 0., sum_w2 = 0., sum_wm2 = 0.;
    for (size_t i = 0; i < num_samples; ++i) {
      const auto [m, w] = sampler.sample(rng->uniform());
      sum_w += w, sum_w2 += w * w, sum_wm2 += w * m * m;
    }
    const auto mean_w = sum_w / num_samples;
    double ref_m2 = 0.;
    {
      const size_t n = 400000;
      const auto step = (hi - lo) / n;
      for (size_t i = 0; i < n; ++i) {
        const auto m = lo + (i + 0.5) * step;
        ref_m2 += shape->pdf(m) * m * m * step;
      }
    }
    CG_TEST_SET_PRECISION(1.e-3);
    CG_TEST_EQUIV(mean_w / sampler.fraction(), 1., name + ": <w> unbiased");
    CG_TEST_EQUIV(sum_wm2 / num_samples / ref_m2, 1., name + ": <w m^2> unbiased");
    const auto spread = std::sqrt(std::max(0., sum_w2 / num_samples - mean_w * mean_w)) / mean_w;
    CG_TEST(spread < 1.e-2, name + ": near-constant weights");
  }
  CG_TEST_SUMMARY;
}
