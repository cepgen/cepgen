/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2027  Laurent Forthomme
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

#include "CepGen/Core/ParametersList.h"
#include "CepGen/Event/Event.h"
#include "CepGen/Generator.h"
#include "CepGen/Integration/ProcessIntegrand.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Process/Process.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Test.h"

using namespace std::string_literals;
using cepgen::Particle;

/// Toy process producing a pair of 50 GeV photons, through a resonance (optionally) kept in the central system
class ResonanceProcess final : public cepgen::proc::Process {
public:
  explicit ResonanceProcess(const cepgen::ParametersList& params)
      : Process(params), keep_resonance_(steer<bool>("keepResonance")) {}
  cepgen::proc::ProcessPtr clone() const override { return std::make_unique<ResonanceProcess>(*this); }
  static cepgen::ParametersDescription description() {
    auto desc = Process::description();
    desc.setDescription("Toy resonance production");
    desc.add("keepResonance", false);
    return desc;
  }

private:
  void addEventContent() override {
    setEventContent({{Particle::Role::IncomingBeam1, {cepgen::PDG::proton}},
                     {Particle::Role::IncomingBeam2, {cepgen::PDG::proton}},
                     {Particle::Role::Parton1, {cepgen::PDG::photon}},
                     {Particle::Role::Parton2, {cepgen::PDG::photon}},
                     {Particle::Role::OutgoingBeam1, {cepgen::PDG::proton}},
                     {Particle::Role::OutgoingBeam2, {cepgen::PDG::proton}},
                     {Particle::Role::CentralSystem, {}}});
  }
  void prepareKinematics() override { defineVariable(x_, Mapping::linear, {0., 1.}, "x"); }
  double computeWeight() override { return 1.; }
  void fillKinematics() override {
    auto mother = event().oneWithRole(Particle::Role::Intermediate).id();
    if (keep_resonance_) {
      auto& resonance = event().addParticle(Particle::Role::CentralSystem).get();
      resonance.setPdgId(cepgen::PDG::Z);
      resonance.setMomentum(cepgen::Momentum::fromPxPyPzE(0., 0., 0., 100.), true);
      resonance.addMother(event()[mother]);
      mother = resonance.id();
    }
    for (const auto& px : {-50., 50.}) {
      auto& photon = event().addParticle(Particle::Role::CentralSystem).get();
      photon.setPdgId(cepgen::PDG::photon);
      photon.setStatus(Particle::Status::FinalState);
      photon.setMomentum(cepgen::Momentum::fromPxPyPzE(px, 0., 0., 50.), true);
      photon.addMother(event()[mother]);
    }
    if (keep_resonance_)
      event()[mother].setStatus(Particle::Status::Resonance);
  }

  const bool keep_resonance_;
  double x_{0.};
};

int main(int argc, char* argv[]) {
  cepgen::ArgumentsParser(argc, argv).parse();
  cepgen::initialise();

  const auto weight = [](bool keep_resonance, const std::string& cut, const cepgen::Limits& range) {
    ResonanceProcess process(
        ResonanceProcess::description().validate(cepgen::ParametersList()
                                                     .set("keepResonance", keep_resonance)
                                                     .set("kinematics",
                                                          cepgen::ParametersList()
                                                              .set("pdgIds", std::vector<int>{2212, 2212})
                                                              .set("sqrtS", 13.e3)
                                                              .set(cut, range))));
    return cepgen::ProcessIntegrand(process).eval({0.5});
  };

  for (const auto& keep_resonance : {false, true}) {
    const auto name = keep_resonance ? " (with resonance)"s : " (without resonance)"s;
    CG_TEST(weight(keep_resonance, "invmass", {90., 110.}) > 0., "system mass, accepted" + name);
    CG_TEST(weight(keep_resonance, "invmass", {190., 210.}) == 0., "system mass, rejected" + name);
    CG_TEST(weight(keep_resonance, "pt", {40.}) > 0., "single particle pt, accepted" + name);
    CG_TEST(weight(keep_resonance, "pt", {60.}) == 0., "single particle pt, rejected" + name);
  }
  CG_TEST_SUMMARY;
}
