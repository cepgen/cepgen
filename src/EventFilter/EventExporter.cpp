/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2016-2025  Laurent Forthomme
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

#include <algorithm>
#include <iomanip>
#include <sstream>

#include "CepGen/Core/ParametersList.h"
#include "CepGen/Core/RunParameters.h"
#include "CepGen/EventFilter/EventExporter.h"
#include "CepGen/EventFilter/EventModifier.h"
#include "CepGen/Utils/String.h"
#include "CepGen/Version.h"

using namespace cepgen;

static constexpr size_t kBannerLength = 45;

EventExporter::EventExporter(const ParametersList& params) : EventHandler(params) {}

std::string EventExporter::banner(const std::string& prep) const {
  const size_t len = kBannerLength + version::tag.size();
  std::ostringstream os;
  os << prep << "******* Sample generated with CepGen " << version::tag << " *******\n";
  if (runParameters().hasProcess()) {
    os << prep << " Process: " << runParameters().processName() << " ("
       << runParameters().kinematics().incomingBeams().mode() << ")\n";
    if (runParameters().kinematics().incomingBeams().mode() != mode::Kinematics::ElasticElastic)
      os << prep << " Structure functions: " << runParameters().kinematics().incomingBeams().structureFunctions()
         << "\n";
  }
  if (!runParameters().eventModifiersSequence().empty()) {
    os << prep << " " << utils::s("Event modifier", runParameters().eventModifiersSequence().size()) << ": ";
    std::string sep;
    for (const auto& mod : runParameters().eventModifiersSequence())
      os << sep << mod->name(), sep = ", ";
    os << "\n";
  }
  if (runParameters().hasProcess()) {
    const auto& cuts = runParameters().kinematics().cuts();
    auto dump_cuts = [&os, &prep](const auto& obj) {
      for (const auto& lim : obj.parameters().template keysOf<Limits>()) {
        const auto& limit = obj.parameters().template get<Limits>(lim);
        if (limit.valid() && obj.description().has(lim))
          os << prep << " " << obj.description().get(lim).description() << ": " << limit << "\n";
      }
      for (const auto& lim : obj.parameters().template keysOf<std::vector<Limits> >())
        if (const auto& limits = obj.parameters().template get<std::vector<Limits> >(lim);
            obj.description().has(lim) &&
            std::any_of(limits.begin(), limits.end(), [](const auto& range) { return range.valid(); }))
          os << prep << " " << obj.description().get(lim).description() << ": " << utils::repr(limits, " and ") << "\n";
    };
    os << prep << std::left << std::setw(len) << std::setfill('*') << "*** Incoming state "
       << "\n";
    dump_cuts(cuts.initial);
    os << prep << std::setw(len) << std::setfill('*') << "*** Central system "
       << "\n";
    dump_cuts(cuts.central);
    os << prep << std::setw(len) << std::setfill('*') << "*** Outgoing beams/remnants "
       << "\n";
    dump_cuts(cuts.remnants);
  }
  os << prep << std::string(kBannerLength + version::tag.size(), '*');
  return os.str();
}
