/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2024-2026  Laurent Forthomme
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

#include <tmdlib/TMDlib.h>

#include "CepGen/Core/Exception.h"
#include "CepGen/Modules/CouplingFactory.h"
#include "CepGen/Physics/Coupling.h"
#include "CepGen/Utils/StreamCollector.h"

using namespace cepgen;
using namespace std::string_literals;

class TMDAlphaS final : public Coupling {
public:
  explicit TMDAlphaS(const ParametersList& params) : Coupling(params) {
    const auto name = steer<std::string>("name");
    if (name.empty())
      throw CG_FATAL("TMDAlphaS") << "Failed to retrieve a set name.";
    tmd_.setVerbosity(steer<int>("verbosity"));
    std::string buf;
    utils::StreamCollector sc(buf);
    if (const auto replica = steer<int>("replica"); replica >= 0)
      tmd_.TMDinit(name, replica);
    else
      tmd_.TMDinit(name);
  }

  static ParametersDescription description() {
    auto desc = Coupling::description();
    desc.setDescription("TMDlib alpha(S) evolution algorithm");
    desc.add("name", "PB-NLO+QED-HERAI+II-set2"s).setDescription("dataset name (same default as the 'tmd' flux)");
    desc.add("verbosity", 99).setDescription("TMDlib evaluator verbosity");
    desc.add("replica", -1).setDescription("dataset replica");
    return desc;
  }

  double operator()(double q) const override { return tmd_.TMDalphas(q); }
  bool singleThreaded() const override { return true; }

private:
  mutable TMDlib::TMD tmd_;
};
REGISTER_ALPHAS_MODULE("tmd", TMDAlphaS);
