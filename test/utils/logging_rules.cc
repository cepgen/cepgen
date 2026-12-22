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

#include <sstream>
#include <string>

#include "CepGen/Generator.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Logger.h"
#include "CepGen/Utils/Message.h"
#include "CepGen/Utils/Test.h"

using namespace std::string_literals;
using Level = cepgen::utils::Logger::Level;

int main(int argc, char* argv[]) {
  cepgen::initialise();
  cepgen::ArgumentsParser(argc, argv).parse();

  auto& logger = cepgen::utils::Logger::get();
  int num_evaluations = 0;
  const auto evaluate = [&num_evaluations] { return std::to_string(++num_evaluations); };

  logger.setLevel(Level::information);
  CG_TEST(CG_LOG_MATCH("Test:module", information), "level reached, no rule");
  CG_TEST(!CG_LOG_MATCH("Test:module", debug), "level not reached, no rule");
  CG_DEBUG("Test:module") << evaluate();
  CG_DEBUG("Test:module").log([&evaluate](auto& log) { log << evaluate(); });
  CG_DEBUG_LOOP("Test:module") << evaluate();
  CG_TEST_EQUAL(num_evaluations, 0, "arguments not evaluated if disabled");

  logger.addExceptionRule("Test:.*");
  CG_TEST(CG_LOG_MATCH("Test:module", debugInsideLoop), "matching rule");
  CG_TEST(CG_LOG_MATCH("Test:module"s, debug), "matching rule, module name as a string");
  CG_TEST(!CG_LOG_MATCH("Other:Test:module", debug), "rule has to match the full module name");
  CG_DEBUG("Other:module") << evaluate();
  CG_TEST_EQUAL(num_evaluations, 0, "arguments not evaluated if no rule is matched");
  CG_DEBUG("Test:module") << evaluate();
  CG_TEST_EQUAL(num_evaluations, 1, "arguments evaluated if a rule is matched");

  logger.addExceptionRule("Other:module");
  CG_TEST(CG_LOG_MATCH("Other:module", debug), "second rule matched");

  // same call site, probed before and after a new rule is added, or the level is changed
  num_evaluations = 0;
  const auto debug_call = [&evaluate] { CG_DEBUG_LOOP("Late:module") << evaluate(); };
  debug_call();
  debug_call();
  CG_TEST_EQUAL(num_evaluations, 0, "call site disabled before its rule is added");
  logger.addExceptionRule("Late:.*");
  debug_call();
  debug_call();
  CG_TEST_EQUAL(num_evaluations, 2, "call site enabled once its rule is added");
  const auto other_call = [&evaluate] { CG_DEBUG_LOOP("Unmatched") << evaluate(); };
  other_call();
  CG_TEST_EQUAL(num_evaluations, 2, "unmatched call site disabled");
  logger.setLevel(Level::debugInsideLoop);
  other_call();
  CG_TEST_EQUAL(num_evaluations, 3, "unmatched call site enabled by the level");
  logger.setLevel(Level::information);
  other_call();
  CG_TEST_EQUAL(num_evaluations, 3, "unmatched call site disabled again by the level");

  CG_TEST_SUMMARY;
}
