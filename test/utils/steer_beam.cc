#include "CepGen/Generator.h"
#include "CepGen/Physics/Beam.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Test.h"

using namespace std::string_literals;

int main(int argc, char* argv[]) {
  cepgen::ArgumentsParser(argc, argv).parse();
  cepgen::initialise();

  auto beam = cepgen::Beam(cepgen::ParametersList().set("pdgId"s, 2212).set("pz"s, 6500.));
  CG_TEST_EQUAL(beam.parameters().get<int>("pdgId"s), 2212, "beam PDG id from parameters at construction");
  CG_TEST_EQUAL(beam.parameters().get<double>("pz"s), 6500., "beam pz from parameters at construction");

  beam.setIntegerPdgId(-11).setMomentum(cepgen::Momentum::fromPxPyPzM(0., 0., -100., 0.));
  CG_TEST_EQUAL(beam.integerPdgId(), -11, "beam PDG id member after setter");
  CG_TEST_EQUAL(beam.parameters().get<int>("pdgId"s), -11, "beam PDG id from parameters after setter");
  CG_TEST_EQUAL(beam.parameters().get<double>("pz"s), -100., "beam pz from parameters after setter");

  auto copy = cepgen::Beam(beam.parameters());  // round-trip through the parameters list
  CG_TEST_EQUAL(copy.integerPdgId(), -11, "beam PDG id after parameters round-trip");
  CG_TEST_EQUAL(copy.momentum().pz(), -100., "beam pz after parameters round-trip");

  CG_TEST_SUMMARY;
}
