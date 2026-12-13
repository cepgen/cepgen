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

#include <CepGen/Core/Exception.h>
#include <CepGen/Utils/StreamCollector.h>

#include "CepGenTMDlib/Interface.h"

using namespace cepgen;
using namespace cepgen::tmdlib;

Interface::Interface(const ParametersList& params) : SteeredObject(params), quiet_(steer<bool>("quiet")) {
  const auto set = steer<std::string>("set");
  if (set.empty())
    throw CG_FATAL("tmdlib:Interface") << "Failed to retrieve a set name.";
  tmd_.setVerbosity(steer<int>("verbosity"));
  call([this, &set, replica = steer<int>("replica")] {
    if (replica >= 0)
      tmd_.TMDinit(set, replica);
    else
      tmd_.TMDinit(set);
  });
}

ParametersDescription Interface::description() {
  auto desc = ParametersDescription();
  desc.add("set", std::string("PB-NLO+QED-HERAI+II-set2")).setDescription("dataset name");
  desc.add("verbosity", 99).setDescription("TMDlib evaluator verbosity");
  desc.add("replica", -1).setDescription("dataset replica (default if <0)");
  desc.add("quiet", true)
      .setDescription("silence the TMDlib output (redirects the process-wide stdout/stderr at each call)");
  return desc;
}

template <typename F>
auto Interface::call(F&& function) const -> decltype(function()) {
  if (!quiet_)
    return function();
  std::string buffer;
  utils::StreamCollector collector(buffer);
  return function();
}

TMDlib::TMD& Interface::tmd() const { return tmd_; };
