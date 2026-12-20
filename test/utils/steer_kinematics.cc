#include "CepGen/Generator.h"
#include "CepGen/Physics/Kinematics.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Test.h"

using namespace std::string_literals;

int main(int argc, char* argv[]) {
  cepgen::ArgumentsParser(argc, argv).parse();
  cepgen::initialise();

  const auto min_final_state = std::vector<int>{13, -13};
  const auto params = cepgen::ParametersList().set("minFinalState"s, min_final_state);
  {  // steering at construction
    const auto kin = cepgen::Kinematics(params);
    CG_TEST_EQUAL(kin.minimumFinalState().size(), 2, "min. final state size at construction");
    CG_TEST_EQUAL(kin.parameters().get<std::vector<int> >("minFinalState"s),
                  min_final_state,
                  "min. final state from parameters at construction");
  }
  {  // repeated steering and parameters retrieval must not accumulate entries
    auto kin = cepgen::Kinematics(cepgen::ParametersList());
    CG_TEST(kin.minimumFinalState().empty(), "empty min. final state by default");
    kin.setParameters(params);
    CG_TEST_EQUAL(kin.minimumFinalState().size(), 2, "min. final state size after one setParameters");
    for (size_t i = 0; i < 3; ++i)
      CG_TEST_EQUAL(kin.parameters().get<std::vector<int> >("minFinalState"s),
                    min_final_state,
                    "min. final state from parameters (call #" + std::to_string(i) + ")");
    kin.setParameters(params);
    CG_TEST_EQUAL(kin.minimumFinalState().size(), 2, "min. final state size after two setParameters");
    kin.setParameters(cepgen::ParametersList().set("minFinalState"s, std::vector<int>{11}));
    CG_TEST_EQUAL(kin.minimumFinalState().size(), 1, "min. final state replaced by setParameters");
    CG_TEST_EQUAL(kin.minimumFinalState().at(0), cepgen::pdgid_t{11}, "min. final state content after replacement");
  }
  CG_TEST_SUMMARY;
}
