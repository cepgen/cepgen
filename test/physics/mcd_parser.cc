/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2013-2024  Laurent Forthomme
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

#include "CepGen/Physics/MCDFileParser.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Environment.h"
#include "CepGen/Utils/Test.h"

using namespace std;

int main(int argc, char* argv[]) {
  string path;
  cepgen::ArgumentsParser(argc, argv)
      .addOptionalArgument("input,i",
                           "path to the MCD file",
                           &path,
                           cepgen::utils::env::get("CEPGEN_PATH") + "/External/mass_width_2023.txt")
      .parse();

  pdg::MCDFileParser::parse(path);
  CG_DEBUG("main").log([](auto& log) { cepgen::PDG::get().dump(&log.stream()); });
  CG_TEST_SET_PRECISION(1.e-6);

  CG_TEST_EQUIV(cepgen::PDG::get().mass(cepgen::PDG::diffractiveProton), 0., "diffractive proton bare mass");
  CG_TEST_EQUIV(cepgen::PDG::get().mass(6), 172.5, "top mass");
  CG_TEST_EQUIV(cepgen::PDG::get().width(13), 2.9959836e-19, "muon width");
  CG_TEST_EQUIV(cepgen::PDG::get().mass(12), 0., "electron neutrino mass");
  CG_TEST_EQUIV(cepgen::PDG::get().mass(14), 0., "muon neutrino mass");
  CG_TEST_EQUIV(cepgen::PDG::get().mass(16), 0., "tau neutrino mass");
  {
    const auto exp_ele_ch = std::vector<double>{-1., 1.};
    CG_TEST_EQUAL(cepgen::PDG::get().charges(11), exp_ele_ch, "electron/positron charges");
  }
  CG_TEST_EQUAL(cepgen::PDG::get().charge(11), -1, "electron charge");
  CG_TEST_EQUAL(cepgen::PDG::get().charge(-11), 1, "positron charge");
  CG_TEST_EQUAL(cepgen::PDG::get().charges(22), std::vector<double>{}, "photon charge");

  {  // spins deduced from the PDG numbering scheme
    const auto& pdg = cepgen::PDG::get();
    CG_TEST_EQUAL(pdg(11).spin, 0.5, "electron spin");
    CG_TEST_EQUAL(pdg(6).spin, 0.5, "top spin");
    CG_TEST_EQUAL(pdg(22).spin, 1., "photon spin");
    CG_TEST_EQUAL(pdg(23).spin, 1., "Z spin");
    CG_TEST_EQUAL(pdg(24).spin, 1., "W spin");
    CG_TEST_EQUAL(pdg(21).spin, 1., "gluon spin");
    CG_TEST_EQUAL(pdg(25).spin, 0., "Higgs spin");
    CG_TEST_EQUAL(pdg(211).spin, 0., "charged pion spin");
    CG_TEST_EQUAL(pdg(310).spin, 0., "K0S spin");
    CG_TEST_EQUAL(pdg(213).spin, 1., "charged rho spin");
    CG_TEST_EQUAL(pdg(2212).spin, 0.5, "proton spin");
    CG_TEST_EQUAL(pdg(2224).spin, 1.5, "Delta++ spin");
    CG_TEST_EQUAL(pdg(225).spin, 2., "f2(1270) spin");
    CG_TEST(!pdg(cepgen::PDG::pomeron).hasSpin(), "pomeron spin is undefined");
    CG_TEST(pdg(11).fermion() && pdg(2212).fermion() && pdg(6).fermion(), "fermions: electron, proton, top");
    CG_TEST(!pdg(22).fermion() && !pdg(25).fermion() && !pdg(211).fermion() && !pdg(21).fermion(),
            "bosons: photon, Higgs, pion, gluon");
  }
  CG_TEST_SUMMARY;
}
