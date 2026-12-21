/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2014-2025  Laurent Forthomme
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

#include "CepGen/Physics/GluonGrid.h"
#include "CepGen/Physics/Kinematics.h"
#include "CepGen/Utils/Message.h"

using namespace cepgen;
using namespace std::string_literals;

Kinematics::Kinematics(const ParametersList& params) : SteeredObject(params) {
  add("minFinalState"s, &Kinematics::minimum_final_state_);
}

void Kinematics::setParameters(const ParametersList& params) {
  SteeredObject::setParameters(params);
  CG_DEBUG("Kinematics") << "Building a Kinematics parameters container "
                         << "with the following parameters:\n\t" << params_ << ".";

  incoming_beams_.setParameters(params_);
  cuts_.setParameters(params_);
  if (const auto kmr_grid_path = steerPath("kmrGridPath"); !kmr_grid_path.empty())  // grid path for gluon emission
    kmr::GluonGrid::get(ParametersList(params_).set("path", kmr_grid_path));
}

const ParametersList& Kinematics::parameters() const {
  params_ += incoming_beams_.parameters() + cuts_.parameters();
  return SteeredObject::parameters();
}

ParametersDescription Kinematics::description() {
  auto desc = ParametersDescription();
  desc += IncomingBeams::description();
  desc += CutsList::description();
  desc.add("kmrGridPath", ""s).setDescription("path to the KMR interpolation grid");
  desc.add("minFinalState"s, std::vector<int>{})
      .setDescription("minimum list of particle ids to find in the final state");
  return desc;
}
