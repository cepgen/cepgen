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

#include "CepGen/Core/Exception.h"
#include "CepGen/Modules/CentralPhaseSpaceFactory.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Process/CentralPhaseSpace.h"
#include "CepGen/Process/Process.h"
#include "CepGen/Utils/ResonanceModel.h"
#include "CepGen/Utils/ResonanceSampler.h"

using namespace std::string_literals;
using namespace cepgen;

/// 2-to-1 central system phase space mapper
class CentralPhaseSpace2to1 final : public CentralPhaseSpace {
public:
  explicit CentralPhaseSpace2to1(const ParametersList& params) : CentralPhaseSpace(params) {}

  static ParametersDescription description() {
    auto desc = CentralPhaseSpace::description();
    desc.setDescription("2-to-1 central system phase space mapper (single resonance)");
    desc.add("resonanceModel", ParametersDescription{}).setDescription("mass lineshape model (empty: fixed mass)");
    desc.add("numWidths", 25.);
    desc.add("tableSize", 8192).setDescription("number of cells of the inverse-CDF table");
    return desc;
  }

  size_t multiplicity() const override { return 1; }

  std::vector<IntegrationVariable> integrationVariables() override {
    if (mass_ = mass(0); mass_ <= 0.)
      throw CG_FATAL("CentralPhaseSpace2to1") << "Resonance must be massive (m=" << mass_ << " GeV).";
    sampler_.reset();  // the sampler refers to the model: to be destroyed first
    resonance_model_.reset();
    auto m_min = mass_;
    if (auto resonance_model = steer<ParametersList>("resonanceModel"); !resonance_model.empty()) {
      resonance_model.set<double>("mass", mass_);  // the resonance mass is always the one of the produced particle
      if (resonance_model.get<double>("width", -1.) < 0.)
        if (const auto width = PDG::get()(particles().at(0)).width; width > 0.)
          resonance_model.set<double>("width", width);
      resonance_model_ = ResonanceModelFactory::get().build(resonance_model);
      const auto num_widths = steer<double>("numWidths");
      const Limits m_range{std::max(1.e-3, mass_ - num_widths * resonance_model_->scale()),
                           /*           */ mass_ + num_widths * resonance_model_->scale()};
      m_min = m_range.min();
      sampler_ =
          std::make_unique<utils::ResonanceSampler>(*resonance_model_, m_range, steerAs<int, size_t>("tableSize"));
      CG_INFO("CentralPhaseSpace2to1") << "Lineshape '" << resonance_model_->name() << "' sampled in m = " << m_range
                                       << " GeV, containing " << 100. * sampler_->fraction()
                                       << "% of the lineshape (the rest is cut from the cross section).";
    }

    const auto& kin_cuts = kinematics().cuts().central;
    const auto max_rapidity = std::max(1., std::log(kinematics().incomingBeams().sqrtS() / m_min));
    const auto lim_rap =
        kin_cuts.rapidity_single.truncate(Limits{labRapidity() - max_rapidity, labRapidity() + max_rapidity}) -
        labRapidity();
    std::vector<IntegrationVariable> vars{{y_, proc::Process::Mapping::linear, lim_rap, "y", "Resonance rapidity"}};
    if (sampler_)
      vars.push_back({u_, proc::Process::Mapping::linear, Limits{0., 1.}, "u_mass", "Resonance mass (inverse CDF)"});
    return vars;
  }

  double generate(const Momentum& qt_sum, std::vector<Momentum>& central_momenta) const override {
    const auto& cuts = kinematics().cuts().central;
    const auto pt = qt_sum.pt(), phi = qt_sum.phi();
    if (!cuts.pt_single.contains(pt) || !particleCuts(0).pt_single.contains(pt))
      return 0.;
    if (!cuts.phi_single.contains(phi) || !particleCuts(0).phi_single.contains(phi))
      return 0.;

    double m_res = mass_, weight = 1.;
    if (sampler_) {
      std::tie(m_res, weight) = sampler_->sample(u_);
      if (weight <= 0.)
        return 0.;
    }
    central_momenta.resize(1);
    central_momenta[0] = Momentum::fromPtYPhiM(pt, y_, phi, m_res);
    return weight / (m_res * m_res + pt * pt);
  }

private:
  double mass_{0.};
  std::unique_ptr<ResonanceModel> resonance_model_;
  std::unique_ptr<utils::ResonanceSampler> sampler_;
  // mapped variables
  double y_{0.};  ///< Resonance rapidity
  double u_{0.};  ///< Mass-sampling variable
};
REGISTER_CENTRAL_PHASE_SPACE("2to1", CentralPhaseSpace2to1);
