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

#include "CepGen/Physics/ParticleProperties.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Test.h"

using namespace std;
using namespace std::string_literals;

int main(int argc, char* argv[]) {
  cepgen::ArgumentsParser(argc, argv).parse();
  {
    cepgen::ParametersList plist;
    plist.set<string>("name", "laurenteron"s);

    cepgen::ParticleProperties prop(plist);
    CG_TEST_EQUAL(prop.name, plist.get<string>("name"), "custom particle name");
    prop.pdgid = 42;
    CG_TEST_EQUAL(prop.parameters().get<cepgen::pdgid_t>("pdgid"), prop.pdgid, "post-defined particle id change");
  }
  {  // spin
    CG_TEST(!cepgen::ParticleProperties().hasSpin(), "spin is undefined by default");
    const auto muon_like = cepgen::ParticleProperties(cepgen::ParametersList().set<double>("spin", 0.5));
    CG_TEST(muon_like.hasSpin() && muon_like.fermion(), "half-integer spin implies a fermion");
    CG_TEST(!cepgen::ParticleProperties(cepgen::ParametersList().set<double>("spin", 2.)).fermion(),
            "integer spin: boson");
    CG_TEST_EQUAL(
        cepgen::ParticleProperties(cepgen::ParametersList().set<double>("spin", 1.5)).parameters().get<double>("spin"),
        1.5,
        "spin in the steering parameters");
    const auto invalid_spin = [] { cepgen::ParticleProperties(cepgen::ParametersList().set<double>("spin", 0.3)); };
    CG_TEST_EXCEPT(invalid_spin, "spin must be a multiple of 1/2");
  }
  CG_TEST_SUMMARY;
}
