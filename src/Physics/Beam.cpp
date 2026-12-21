/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2013-2025  Laurent Forthomme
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

#include "CepGen/Core/Exception.h"
#include "CepGen/Physics/Beam.h"
#include "CepGen/Physics/HeavyIon.h"
#include "CepGen/Physics/PDG.h"

using namespace cepgen;

Beam::Beam(const ParametersList& params)
    : SteeredObject(params),
      pdg_id_(steerAs<int, pdgid_t>("pdgId")),
      momentum_(Momentum::fromPxPyPzM(0., 0., steer<double>("pz"), PDG::get().mass(pdg_id_))) {
  (*this).add("formFactors", &Beam::form_factors_).add("partonFlux", &Beam::flux_info_).add("elastic", &Beam::elastic_);
}

ParametersDescription Beam::description() {
  auto desc = ParametersDescription();
  desc.addAs<int, pdgid_t>("pdgId", PDG::proton);
  desc.add("pz", 0.);
  return desc;
}

namespace cepgen {
  std::ostream& operator<<(std::ostream& os, const Beam& beam) {
    os << static_cast<PDG::Id>(beam.pdg_id_) << " (" << beam.momentum_.pz() << " GeV/c) "
       << (beam.elastic_ ? "elastic" : "inelastic");
    // always report both the form factors and the parton flux modelling, to avoid hiding the latter
    if (const auto& form_factors_name = beam.form_factors_.name(); !form_factors_name.empty())
      os << " [form factors: " << beam.form_factors_.print(true) << "]";
    if (const auto& part_flux_name = beam.flux_info_.name(); !part_flux_name.empty())
      os << " [parton flux: " << beam.flux_info_.print(true) << "]";
    else
      os << " [parton flux: none set in beam]";
    return os;
  }
}  // namespace cepgen
