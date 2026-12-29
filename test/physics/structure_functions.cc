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
#include <string>
#include <vector>

#include "CepGen/Generator.h"
#include "CepGen/Modules/StructureFunctionsFactory.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Physics/Utils.h"
#include "CepGen/StructureFunctions/Parameterisation.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Test.h"

using namespace cepgen;

int main(int argc, char* argv[]) {
  ArgumentsParser(argc, argv).parse();
  initialise();

  CG_TEST_SET_PRECISION(1.e-6);
  // FL does not depend on whether F2 was requested first
  for (const auto& name : std::vector<std::string>{
           "SuriYennie", "ALLM97", "GD11p", "BlockDurandHa", "ChristyBosted", "KulaginBarinov", "LUXLike"}) {
    const auto f2_first = StructureFunctionsFactory::get().build(name),
               fl_first = StructureFunctionsFactory::get().build(name);
    for (const auto& xbj : {1.e-3, 1.e-2, 0.1}) {
      f2_first->F2(xbj, 5.);
      const auto ref = f2_first->FL(xbj, 5.);
      CG_TEST(ref > 0., name + ": positive FL at xBj=" + std::to_string(xbj));
      CG_TEST_EQUIV(fl_first->FL(xbj, 5.), ref, name + ": FL called first at xBj=" + std::to_string(xbj));
    }
  }
  {  // Kulagin-Barinov: structure functions vanish at the pion production threshold
    const auto kb = StructureFunctionsFactory::get().build("KulaginBarinov");
    const auto mp = PDG::get().mass(PDG::proton), wth = mp + PDG::get().mass(PDG::piZero);
    const auto f2 = [&](double w2) { return kb->F2(utils::xBj(3., mp * mp, w2), 3.); };
    CG_TEST(f2(wth * wth - 0.01) == 0., "KB: no strength below threshold");
    CG_TEST(f2(wth * wth + 1.e-3) < 1.e-2 * f2(1.5), "KB: F2 vanishes at threshold");
    CG_TEST(std::isfinite(f2(wth * wth + 1.e-6)), "KB: finite F2 at threshold");
  }
  CG_TEST_SUMMARY;
}
