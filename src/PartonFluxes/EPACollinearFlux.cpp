/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2023-2026  Laurent Forthomme
 *                2009-2012  Nicolas Schul, Jerome de Favereau de Jeneret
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

#include "CepGen/FormFactors/Parameterisation.h"
#include "CepGen/Modules/FormFactorsFactory.h"
#include "CepGen/Modules/PartonFluxFactory.h"
#include "CepGen/Modules/StructureFunctionsFactory.h"
#include "CepGen/PartonFluxes/CollinearFlux.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Physics/Utils.h"
#include "CepGen/StructureFunctions/Parameterisation.h"

using namespace cepgen;

class EPACollinearFlux final : public CollinearFlux {
public:
  explicit EPACollinearFlux(const ParametersList& params)
      : CollinearFlux(params),
        ff_(FormFactorsFactory::get().build(steer<ParametersList>("formFactors"))),
        beam_particle_mass2_(std::pow(steer<ParticleProperties>("pdgId").mass, 2)) {
    if (ff_->fragmenting()) {
      // for a dissociative emission, the flux may also be evaluated differentially in the remnant mass, from the
      // structure functions (and remnant mass range) the fragmenting form factors are integrated over
      const auto ff_params = FormFactorsFactory::get()
                                 .describeParameters(steer<ParametersList>("formFactors").name())
                                 .validate(steer<ParametersList>("formFactors"));
      if (Limits mx_range; ff_params.has<ParametersList>("structureFunctions") && ff_params.cast("mxRange", mx_range) &&
                           mx_range.valid()) {
        sf_ = StructureFunctionsFactory::get().build(ff_params.get<ParametersList>("structureFunctions"));
        mx2_range_ = Limits{mx_range.min() * mx_range.min(), mx_range.max() * mx_range.max()};
        compute_fm_ = ff_params.has<bool>("computeFM") && ff_params.get<bool>("computeFM");
      }
    }
  }

  static ParametersDescription description() {
    auto desc = CollinearFlux::description();
    desc.setDescription("EPA FF-dependent flux");
    desc.add("formFactors", FormFactorsFactory::get().describeParameters("StandardDipole"));
    desc.addAs<int, pdgid_t>("pdgId", PDG::proton).setDescription("beam particle PDG id");
    return desc;
  }

  bool fragmenting() const override { return ff_->fragmenting(); }
  spdgid_t partonPdgId() const override { return PDG::photon; }
  bool singleThreaded() const override {
    return CollinearFlux::singleThreaded() || ff_->singleThreaded() || (sf_ && sf_->singleThreaded());
  }

  double fluxQ2(double x, double q2) const override {
    if (!x_range_.contains(x, true))
      return 0.;
    const auto q2min = utils::kt::q2(x, 0., mass2());
    if (q2min == 0. || q2 < q2min)
      return 0.;
    const auto form_factors = (*ff_)(q2);
    return alpha_over_pi_ * ((1. - x) * (1. - q2min / q2) * form_factors.FE + 0.5 * x * x * form_factors.FM);
  }

  bool differentialInRemnantMass() const override { return sf_ != nullptr; }

  double fluxQ2MX2(double x, double q2, double mx2) const override {
    if (!x_range_.contains(x, true))
      return 0.;
    const auto q2min = utils::kt::q2(x, 0., mass2(), mx2);  // kinematic minimum for a remnant of mass mX
    if (q2min <= 0. || q2 < q2min)
      return 0.;
    if (!sf_ || !mx2_range_.contains(mx2))
      return 0.;
    // integrands (in mX^2) of the fragmenting form factors FE = 1/Q^2 int dmX^2 F2 xbj, FM = 1/Q^2 int dmX^2 F2/xbj
    const auto xbj = utils::xBj(q2, mp2_, mx2), f2 = sf_->F2(xbj, q2);
    const auto fe = f2 * xbj / q2, fm = compute_fm_ ? f2 / xbj / q2 : 0.;
    return alpha_over_pi_ * ((1. - x) * (1. - q2min / q2) * fe + 0.5 * x * x * fm);
  }

private:
  double mass2() const override { return beam_particle_mass2_; }
  const std::unique_ptr<formfac::Parameterisation> ff_;
  const double beam_particle_mass2_;
  const double mp2_{std::pow(PDG::get().mass(PDG::proton), 2)};
  std::unique_ptr<strfun::Parameterisation> sf_;  ///< structure functions for the mX-differential evaluation
  Limits mx2_range_;                              ///< remnant squared mass range for the mX-differential flux
  bool compute_fm_{false};
};
REGISTER_COLLINEAR_FLUX("EPAFlux", EPACollinearFlux);
