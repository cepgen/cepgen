/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2018-2026  Laurent Forthomme
 *                2017-2019  Wolfgang Schaefer
 *                2019       Marta Luszczak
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
#include "CepGen/Event/Event.h"
#include "CepGen/HelicityAmplitudes/HelicityAmplitudes.h"
#include "CepGen/PartonFluxes/PartonFlux.h"
#include "CepGen/Physics/Constants.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Physics/Utils.h"
#include "CepGen/Process/FactorisedProcess.h"
#include "CepGen/Utils/Math.h"
#include "CepGen/Utils/RandomGenerator.h"
#include "ColourlessColourless2Pair.h"

using namespace cepgen;
using namespace cepgen::proc;
using namespace std::string_literals;

ColourlessColourless2Pair::ColourlessColourless2Pair(const ParametersList& params,
                                                     const PolarisationState& polarisation,
                                                     const spdgids_t& central)
    : cepgen::proc::FactorisedProcess(params, central),
      osp_(steer<ParametersList>("offShellParameters")),
      polarisation_state_(polarisation),
      method_(steerAs<int, Mode>("method")) {}

ParametersDescription ColourlessColourless2Pair::description() {
  auto desc = FactorisedProcess::description();
  desc.setDescription("colourless colourless → XXbar");
  desc.addAs<int, pdgid_t>("pair", PDG::muon).setDescription("type of central particles emitted");
  desc.addAs<int, Mode>("method", Mode::offShell)
      .setDescription("Matrix element computation method")
      .allow(0, "on-shell")
      .allow(1, "off-shell")
      .allow(2, "off-shell (helicity amplitudes)");
  desc.add("offShellParameters", OffShellParameters::description());
  desc.add("model", amplitudes::HelicityAmplitudes::description())
      .setDescription("Helicity amplitudes model (only used for the method 2)");
  return desc;
}

void ColourlessColourless2Pair::prepareFactorisedPhaseSpace() {
  if (method_ == Mode::offShell && !partonsKtFactorised())
    throw CG_FATAL("ColourlessColourless2Pair:prepare")
        << "Off-shell matrix element only defined for factorised process with colourless initiators kt.";
  const auto cs_prop = PDG::get()(central().at(0));
  // define central particle properties and couplings with colourless initiators
  if (method_ == Mode::helicity)
    amplitudes_ = amplitudes::HelicityAmplitudesFactory::get().build(steer<ParametersList>("model"));
  mx12_ = cs_prop.mass * cs_prop.mass;
  mx22_ = std::pow(PDG::get()(central().at(central().size() > 1 ? 1 : 0)).mass, 2);
  if (method_ != Mode::helicity && mx12_ != mx22_)
    throw CG_FATAL("ColourlessColourless2Pair:prepare")
        << "Central particles of different masses are only supported by the helicity "
           "amplitudes method (method 2).";
  qx2_ = std::pow(cs_prop.integerCharge() * (1. / 3), 2);
  const auto generate_coupling = [this, &cs_prop](PartonSampler::Side side) -> std::function<double(double)> {
    switch (const auto parton_id = partonSampler(side).flux().partonPdgId()) {
      case PDG::gluon: {
        if (cs_prop.colours == 0)
          throw CG_FATAL("ColourlessColourless2Pair:prepare")
              << "Invalid fermion type for gluon coupling. Should be a quark.";
        return [this](double q) { return constants::FOUR_PI * 0.5 * alphaS(q); };
      }
      case PDG::photon:
        return [this](double q) { return constants::FOUR_PI * qx2_ * alphaEM(q); };
      case PDG::pomeron: {
        if (cs_prop.colours == 0)
          throw CG_FATAL("ColourlessColourless2Pair:prepare")
              << "Invalid fermion type for pomeron coupling. Should be a quark.";
        if (method_ != Mode::offShell)
          throw CG_FATAL("ColourlessColourless2Pair:prepare")
              << "Pomeron-initiated modes are only defined for the off-shell matrix element.";
        return [this, side](double /*no scale dependence*/) { return partonSampler(side).flux().beta2(0.); };
      }
      default:
        throw CG_FATAL("ColourlessColourless2Pair:prepare")
            << "Unsupported colourless initiator id: '" << parton_id << "'.";
    }
  };
  g_part1_ = generate_coupling(PartonSampler::Side::positive);
  g_part2_ = generate_coupling(PartonSampler::Side::negative);
  // pomeron-quark vertex form factors: one factor per pomeron leg for each off-shell internal quark line
  pomeron_fluxes_.clear();
  for (const auto& side : {PartonSampler::Side::positive, PartonSampler::Side::negative})
    if (const auto& flux = partonSampler(side).flux(); flux.partonPdgId() == PDG::pomeron)
      pomeron_fluxes_.emplace_back(&flux);
  antiquark_sign_ = -1.;
  mat1_weight_ = 0.5 * osp_.mat1, mat2_weight_ = 0.5 * osp_.mat2;
  if (pomeron_fluxes_.size() == 1) {  // C=+1 pomeron exchanged between the proton and the pair the photon splits into
    antiquark_sign_ = +1.;
    const auto weight = mat1_weight_ + mat2_weight_;
    const auto photon_on_positive_side = partons().at(0) != PDG::pomeron;
    mat1_weight_ = photon_on_positive_side ? weight : 0., mat2_weight_ = photon_on_positive_side ? 0. : weight;
  }
  // sum over final-state colours for colour-neutral (photon/pomeron) initial states
  // (colour factor already accounted for in coupling for gluon-induced processes)
  const auto colour_singlet = [](pdgid_t id) { return id == PDG::photon || id == PDG::pomeron; };
  colour_factor_ = (colour_singlet(event().oneWithRole(Particle::Role::Parton1).pdgId()) &&
                    colour_singlet(event().oneWithRole(Particle::Role::Parton2).pdgId()) && cs_prop.colours > 0)
                       ? cs_prop.colours
                       : 1.;
}

double ColourlessColourless2Pair::pomeronFF(double virtuality2) const {
  auto ff = 1.;
  for (const auto* flux : pomeron_fluxes_) {
    const auto beta2_0 = flux->beta2(0.);
    ff *= beta2_0 > 0. ? std::sqrt(flux->beta2(virtuality2) / beta2_0) : 0.;
  }
  return ff;
}

double ColourlessColourless2Pair::offShellME() const {
  if (q1().pt2() == 0. || q2().pt2() == 0)  // only works for kt-factorised case
    return 0.;
  const auto mt1 = pc(0).massT(), mt2 = pc(1).massT();  // transverse masses
  const auto compute_zs = [this, &mt1, &mt2](short pol, double x) -> std::pair<double, double> {
    const auto norm_pol = pol / std::abs(pol);
    const auto fact = inverseSqrtS() / x;
    return std::make_pair(fact * mt1 * std::exp(norm_pol * pc(0).rapidity()),
                          fact * mt2 * std::exp(norm_pol * pc(1).rapidity()));
  };
  //--- t-channel
  const auto q2_1 = utils::kt::q2(x1(), q1().pt2(), mA2(), mX2());
  const auto [zp_1, zm_1] = compute_zs(+1, x1());
  const auto amat2_1 = phiMatrixElement(zp_1, zm_1, q2_1, q1(), q2().transverse());

  //--- u-channel
  const auto q2_2 = utils::kt::q2(x2(), q2().pt2(), mB2(), mY2());
  const auto [zp_2, zm_2] = compute_zs(-1, x2());
  const auto amat2_2 = phiMatrixElement(zp_2, zm_2, q2_2, q2(), q1().transverse());

  //--- symmetrisation
  const auto amat2 = mat1_weight_ * amat2_1 + mat2_weight_ * amat2_2;
  if (!utils::positive(amat2))
    return 0.;

  const auto t_limits = Limits{0., std::pow(std::max(mt1, mt2), 2)};
  if (const auto prefactor =
          colour_factor_ * g_part1_(std::sqrt(t_limits.trim(q2_1))) * g_part2_(std::sqrt(t_limits.trim(q2_2)));
      utils::positive(prefactor))
    return prefactor * amat2;
  return 0.;
}

bool ColourlessColourless2Pair::aboveThreshold(double s_hat) const {
  return s_hat > std::pow(std::sqrt(mx12_) + std::sqrt(mx22_), 2);
}

double ColourlessColourless2Pair::helicityME() const {
  if (!partonsKtFactorised())  // no colourless initiator kT: no preferred colourless particle polarisation direction
    return unpolarisedHelicityME();
  // off-shell matrix element built from the on-shell γγ → f f̄ helicity amplitudes, with the colourless initiators
  // polarised along their respective transverse momenta (see e.g. \cite Luszczak:2018ntp for the γγ → W⁺W⁻ case)
  if (q1().pt2() == 0. || q2().pt2() == 0.)
    return 0.;
  const auto s_hat = shat();
  if (!aboveThreshold(s_hat))
    return 0.;
  const amplitudes::Kinematics kin(s_hat, that(), uhat(), mx12_, mx22_);
  // the helicity amplitudes are defined in the scattering plane: polarisations are taken relative to the pair azimuth
  const auto phi_pair = std::atan2(pc(0).py() - pc(1).py(), pc(0).px() - pc(1).px());
  const auto e1 = std::polar(1., std::atan2(q1().py(), q1().px()) - phi_pair),
             e2 = std::polar(1., std::atan2(q2().py(), q2().px()) - phi_pair);
  double amat2{0.};
  const auto& polarisations = polarisation_state_.polarisations();
  for (const short lam3 : polarisations.first)
    for (const short lam4 : polarisations.second)
      amat2 += std::norm(amplitudes_->amplitudeLinearPolarisations(kin, lam3, lam4, e1, e2));
  amat2 /= s_hat * s_hat;
  if (!utils::positive(amat2))
    return 0.;

  const auto mt1 = pc(0).massT(), mt2 = pc(1).massT();  // transverse masses
  const auto q2_1 = utils::kt::q2(x1(), q1().pt2(), mA2(), mX2()), q2_2 = utils::kt::q2(x2(), q2().pt2(), mB2(), mY2());
  const auto t_limits = Limits{0., std::pow(std::max(mt1, mt2), 2)};
  if (const auto prefactor = helicityPrefactor(std::sqrt(t_limits.trim(q2_1)), std::sqrt(t_limits.trim(q2_2)));
      utils::positive(prefactor))
    return prefactor * amat2;
  return 0.;
}

double ColourlessColourless2Pair::unpolarisedHelicityME() const {
  // collinear (on-shell, unpolarised) colourless particles: the squared helicity amplitudes are averaged over the four incoming
  // colourless particle helicity combinations (a basis-independent unpolarised limit of the linear-polarisation sum used for the kT case)
  const auto s_hat = shat();
  if (!aboveThreshold(s_hat))
    return 0.;
  const auto t_hat = that();
  const amplitudes::Kinematics kin(s_hat, t_hat, uhat(), mx12_, mx22_);
  double amat2{0.};
  const auto& polarisations = polarisation_state_.polarisations();
  for (const short lam3 : polarisations.first)
    for (const short lam4 : polarisations.second)
      for (const short h1 : {-1, +1})
        for (const short h2 : {-1, +1})
          amat2 += std::norm(amplitudes_->amplitude(kin, {h1, h2, lam3, lam4}));
  amat2 /= 4. * s_hat * s_hat;
  if (!utils::positive(amat2))
    return 0.;
  // colourless particle scale for the (possibly running) couplings of the QED models: same convention as the on-shell method 0
  const auto q = std::sqrt(std::fabs(t_hat));
  if (const auto prefactor = helicityPrefactor(q, q); utils::positive(prefactor))
    return prefactor * amat2;
  return 0.;
}

double ColourlessColourless2Pair::helicityPrefactor(double q1, double q2) const {
  return colour_factor_ * constants::FOUR_PI * constants::FOUR_PI * qx2_ * qx2_ * alphaEM(q1) * alphaEM(q2);
}

/// Parameters for the off-shell matrix element
ColourlessColourless2Pair::OffShellParameters::OffShellParameters(const ParametersList& params)
    : SteeredObject(params) {
  (*this)
      .add("mat1"s, &OffShellParameters::mat1)
      .add("mat2"s, &OffShellParameters::mat2)
      .add("termLL"s, &OffShellParameters::term_ll)
      .add("termLT"s, &OffShellParameters::term_lt)
      .add("termTT"s, &OffShellParameters::term_tt1)
      .add("termtt"s, &OffShellParameters::term_tt2);
}

ParametersDescription ColourlessColourless2Pair::OffShellParameters::description() {
  auto desc = ParametersDescription();
  desc.add("mat1"s, 1).setDescription("symmetry factor for the first colourless initiator");
  desc.add("mat2"s, 1).setDescription("symmetry factor for the second colourless initiator");
  desc.add("termLL"s, 1).setDescription("fully longitudinal relative weight");
  desc.add("termLT"s, 1).setDescription("cross-polarisation relative weight");
  desc.add("termTT"s, 1).setDescription("fully transverse relative weight");
  desc.add("termtt"s, 1).setDescription("transverse-transverse azimuthal correlation relative weight");
  return desc;
}
