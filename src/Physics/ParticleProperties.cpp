/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2017-2026  Laurent Forthomme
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
#include <iostream>

#include "CepGen/Core/Exception.h"
#include "CepGen/Physics/ParticleProperties.h"
#include "CepGen/Utils/String.h"

using namespace cepgen;
using namespace std::string_literals;

ParticleProperties::ParticleProperties(const ParametersList& params) : SteeredObject(params) {
  charges.reserve(4);
  add("pdgid"s, &ParticleProperties::pdgid)
      .add("name", &ParticleProperties::name)
      .add("description", &ParticleProperties::human_name)
      .add("colours", &ParticleProperties::colours)
      .add("mass", &ParticleProperties::mass)
      .add("width", &ParticleProperties::width)
      .add("charges", &ParticleProperties::charges)
      .add("spin", &ParticleProperties::spin);
  if (hasSpin() && std::fabs(2. * spin - std::round(2. * spin)) > 1.e-9)
    throw CG_ERROR("ParticleProperties") << "Invalid spin for particle '" << name << "': " << spin
                                         << ". It must be a multiple of 1/2.";
}

ParticleProperties::ParticleProperties(pdgid_t _pdg_id,
                                       const std::string& _name,
                                       const std::string& _description,
                                       int _colours,
                                       double _mass,
                                       double _width,
                                       const std::vector<int>& _charges,
                                       double _spin)
    : ParticleProperties(ParametersList()
                             .set("pdgid"s, _pdg_id)
                             .set("name", _name)
                             .set("description", _description)
                             .set("colours", _colours)
                             .set("mass", _mass)
                             .set("width", _width)
                             .set("charges", _charges)
                             .set("spin", _spin)) {}

bool ParticleProperties::fermion() const { return hasSpin() && static_cast<long>(std::lround(2. * spin)) % 2 == 1; }

short ParticleProperties::integerCharge() const {
  if (charges.empty())
    return 0;
  if (charges.size() > 2)
    throw CG_ERROR("ParticleProperties:integerCharge")
        << "Multiple charges are possible for the given particle: " << charges << ".";
  return charges.at(0);
}

ParticleProperties& ParticleProperties::operator=(const ParticleProperties& oth) {
  if (this != &oth)
    setParameters(oth.parameters());  // members are bound by reference: never copy the steering maps
  return *this;
}

ParametersDescription ParticleProperties::description() {
  auto desc = ParametersDescription();
  desc.addAs<pdgid_t>("pdgid"s, 0).setDescription("PDG unique identifier");
  desc.add("name", "n/a"s).setDescription("particle computer-readable name");
  desc.add("description", "n/a"s).setDescription("particle human-readable name");
  desc.add("colours", 0).setDescription("colour factor");
  desc.add("mass", 0.).setDescription("particle mass (in GeV/c^2)");
  desc.add("width", 0.).setDescription("particle width (in GeV)");
  desc.add("charges", std::vector<int>{}).setDescription("possible electric charges (in units of e)");
  desc.add("spin", -1.)
      .setDescription(
          "particle spin, in units of hbar (multiple of 1/2; negative: not defined). Half-integer: fermion");
  return desc;
}

namespace cepgen {
  std::ostream& operator<<(std::ostream& os, const ParticleProperties& prop) {
    return os << (prop.name.empty() ? "unnamed" : prop.name) << "{"
              << "pdgid="s << prop.pdgid << ",desc=" << prop.human_name << ",colours=" << prop.colours
              << ",mass=" << prop.mass << ",width=" << prop.width << ",charges={" << utils::merge(prop.charges, ", ")
              << "}" << (prop.fermion() ? ",fermion" : "")
              << (prop.hasSpin() ? ",spin=" + std::to_string(prop.spin) : "") << "}";
  }
}  // namespace cepgen
