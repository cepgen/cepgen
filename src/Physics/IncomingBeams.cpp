/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2013-2026  Laurent Forthomme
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

#include "CepGen/Core/Exception.h"
#include "CepGen/FormFactors/Parameterisation.h"
#include "CepGen/Modules/FormFactorsFactory.h"
#include "CepGen/Modules/PartonFluxFactory.h"
#include "CepGen/Modules/StructureFunctionsFactory.h"
#include "CepGen/Physics/HeavyIon.h"
#include "CepGen/Physics/IncomingBeams.h"
#include "CepGen/Physics/Modes.h"
#include "CepGen/Physics/Momentum.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/Environment.h"
#include "CepGen/Utils/Math.h"

using namespace cepgen;
using namespace std::string_literals;

namespace {
  /// Number of nucleons in a beam particle (1 for anything but a heavy ion)
  double numNucleons(int pdg_id) {
    return HeavyIon::isHI(pdg_id) ? static_cast<double>(HeavyIon::fromPdgId(std::abs(pdg_id)).A) : 1.;
  }
}  // namespace

IncomingBeams::IncomingBeams(const ParametersList& params) : SteeredObject(params) {
  add("structureFunctions", &IncomingBeams::strfun_);
}

void IncomingBeams::setParameters(const ParametersList& params) {
  SteeredObject::setParameters(params);
  ParametersList plist_pos, plist_neg;

  //----- single beam definition

  auto& pos_pdg = plist_pos.operator[]<int>("pdgId");  // positive-z incoming beam
  if (pos_pdg = steer<int>("beam1id"); pos_pdg == PDG::invalid) {
    if (const auto& hi_Z1 = steerAs<int, Element>("beam1Z"); hi_Z1 != Element::invalid)
      pos_pdg = HeavyIon{steerAs<int, unsigned short>("beam1A"), hi_Z1};
    else if (const auto& hi_beam1 = steer<std::vector<int> >("heavyIon1"); hi_beam1.size() >= 2)
      pos_pdg = HeavyIon{static_cast<unsigned short>(hi_beam1.at(0)), static_cast<Element>(hi_beam1.at(1))};
  }
  auto& neg_pdg = plist_neg.operator[]<int>("pdgId");  // negative-z incoming beam
  if (neg_pdg = steer<int>("beam2id"); neg_pdg == PDG::invalid) {
    if (const auto& hi_Z2 = steerAs<int, Element>("beam2Z"); hi_Z2 != Element::invalid)
      neg_pdg = HeavyIon{steerAs<int, unsigned short>("beam2A"), hi_Z2};
    else if (const auto& hi_beam2 = steer<std::vector<int> >("heavyIon2"); hi_beam2.size() >= 2)
      neg_pdg = HeavyIon{static_cast<unsigned short>(hi_beam2.at(0)), static_cast<Element>(hi_beam2.at(1))};
  }

  //----- combined two-beam system

  //--- beams PDG ids
  if (std::vector<ParametersList> plist_pdg_ids;
      params_.cast("pdgIds", plist_pdg_ids) &&
      plist_pdg_ids.size() >= 2) {  // PDG ids may either be steered as a list of particle properties...
    pos_pdg = plist_pdg_ids.at(0).get<int>("pdgid"s);
    neg_pdg = plist_pdg_ids.at(1).get<int>("pdgid"s);
  } else if (std::vector<int> pdg_ids;
             params_.cast("pdgIds", pdg_ids) && pdg_ids.size() >= 2) {  // ... or as a list of integer PDG ids
    pos_pdg = pdg_ids.at(0);
    neg_pdg = pdg_ids.at(1);
  }

  //--- beams longitudinal momentum
  double p1z = 0., p2z = 0;
  if (const auto& beams_pz = steer<std::vector<double> >("pz"); beams_pz.size() >= 2) {
    // fill from beam momenta
    p1z = beams_pz.at(0) * numNucleons(pos_pdg);  // heavy ions: momentum per nucleon -> momentum per ion
    p2z = beams_pz.at(1) * numNucleons(neg_pdg);
  } else if (const auto& beams_ene = steer<std::vector<double> >("energies"); beams_ene.size() >= 2) {
    // fill from beam energies
    p1z = utils::fastSqrtSqDiff(beams_ene.at(0), PDG::get().mass(pos_pdg));
    p2z = utils::fastSqrtSqDiff(beams_ene.at(1), PDG::get().mass(neg_pdg));
  } else {
    // when everything failed, retrieve "beamNpz" attributes
    params_.fill<double>("beam1pz", p1z);
    params_.fill<double>("beam2pz", p2z);
    p1z *= numNucleons(pos_pdg);  // heavy ions: momentum per nucleon -> momentum per ion
    p2z *= numNucleons(neg_pdg);
    if (std::abs(pos_pdg) == std::abs(neg_pdg)) {  // special case: symmetric beams -> fill from centre-of-mass energy
      if (const auto sqrt_s = params_.has<double>("sqrtS") && steer<double>("sqrtS") > 0. ? steer<double>("sqrtS")
                              : params_.has<double>("cmEnergy") && steer<double>("cmEnergy") > 0.
                                  ? steer<double>("cmEnergy")
                                  : 0.;
          sqrt_s > 0.) {  // compute momenta from energy
        const auto pz_abs = utils::fastSqrtSqDiff(0.5 * sqrt_s, PDG::get().mass(pos_pdg));
        p1z = +pz_abs;
        p2z = -pz_abs;
      }
    }
  }
  //--- check the sign of both beams' pz
  if (p1z * p2z < 0. && p1z < 0.)
    std::swap(p1z, p2z);
  else if (p1z * p2z > 0. && p2z > 0.)
    p2z *= -1.;

  plist_pos.set("pz", +fabs(p1z)).set<int>("pdgId", pos_pdg);
  plist_neg.set("pz", -fabs(p2z)).set<int>("pdgId", neg_pdg);

  //--- form factors
  ParametersList pos_form_factors, neg_form_factors;
  if (std::vector<ParametersList> vec_form_factors;
      params_.cast("formFactors", vec_form_factors) && vec_form_factors.size() >= 2) {
    pos_form_factors = vec_form_factors.at(0);
    neg_form_factors = vec_form_factors.at(1);
  } else if (ParametersList form_factors; params_.cast("formFactors", form_factors) && !form_factors.empty())
    pos_form_factors = neg_form_factors = form_factors;
  const bool pos_form_factors_steered = !pos_form_factors.name().empty(),
             neg_form_factors_steered = !neg_form_factors.name().empty();
  // point-like lepton beams cannot be described by the (default) nucleon dipole form factors: use point-like fermions
  const auto set_lepton_form_factors = [](ParametersList& form_factors, int pdg_id) {
    if (const auto abs_pdg = std::abs(pdg_id);
        (abs_pdg == PDG::electron || abs_pdg == PDG::muon || abs_pdg == PDG::tau) &&
        (form_factors.name().empty() || form_factors.name() == "StandardDipole"))
      form_factors = ParametersList().setName("PointLikeFermion");
  };
  set_lepton_form_factors(pos_form_factors, pos_pdg);
  set_lepton_form_factors(neg_form_factors, neg_pdg);
  pos_form_factors.set<int>("pdgId", std::abs(pos_pdg));
  neg_form_factors.set<int>("pdgId", std::abs(neg_pdg));
  plist_pos.set("formFactors", pos_form_factors);
  plist_neg.set("formFactors", neg_form_factors);

  //--- structure functions
  const auto structure_functions_parameters = steer<ParametersList>("structureFunctions");
  if (!structure_functions_parameters.empty()) {
    plist_pos.set("structureFunctions", structure_functions_parameters);
    plist_neg.set("structureFunctions", structure_functions_parameters);
  }
  //--- parton fluxes
  ParametersList pos_flux, neg_flux;
  auto set_part_fluxes_from_name_vector = [&](const std::vector<std::string>& fluxes) {
    pos_flux = PartonFluxFactory::get().describeParameters(fluxes.at(0)).parameters();
    neg_flux = fluxes.size() > 1 ? PartonFluxFactory::get().describeParameters(fluxes.at(1)).parameters() : pos_flux;
  };
  auto set_part_fluxes_from_name = [&](const std::string& fluxes) {
    pos_flux = neg_flux = PartonFluxFactory::get().describeParameters(fluxes).parameters();
  };

  bool fluxes_steered_as_modules = false;  // fluxes given with their full parameters (and possibly form factors)?
  if (std::vector<ParametersList> vec_parton_fluxes;
      params_.cast("partonFluxes", vec_parton_fluxes) && vec_parton_fluxes.size() >= 2) {
    pos_flux = vec_parton_fluxes.at(0);
    neg_flux = vec_parton_fluxes.at(1);
    fluxes_steered_as_modules = true;
  } else if (ParametersList parton_fluxes; params_.cast("partonFluxes", parton_fluxes) && !parton_fluxes.empty()) {
    pos_flux = neg_flux = parton_fluxes;
    fluxes_steered_as_modules = true;
  } else if (std::vector<std::string> vec_parton_fluxes_names;
             params_.cast("partonFluxes", vec_parton_fluxes_names) && !vec_parton_fluxes_names.empty())
    set_part_fluxes_from_name_vector(vec_parton_fluxes_names);
  else if (std::string parton_fluxes_name;
           params_.cast("partonFluxes", parton_fluxes_name) && !parton_fluxes_name.empty())
    set_part_fluxes_from_name(parton_fluxes_name);
  else if (std::vector<std::string> kt_fluxes_names;
           params_.cast("ktFluxes", kt_fluxes_names) && !kt_fluxes_names.empty()) {
    set_part_fluxes_from_name_vector(kt_fluxes_names);
    CG_WARNING("IncomingBeams") << "Key 'ktFluxes' is deprecated. Please use 'partonFluxes' instead.";
  } else if (std::string kt_fluxes_name; params_.cast("ktFluxes", kt_fluxes_name) && !kt_fluxes_name.empty()) {
    set_part_fluxes_from_name(kt_fluxes_name);
    CG_WARNING("IncomingBeams") << "Key 'ktFluxes' is deprecated. Please use 'partonFluxes' instead.";
  }
  // form factors explicitly steered in a parton flux module take precedence over the beam ones
  const auto set_flux_form_factors =
      [&fluxes_steered_as_modules](
          ParametersList& flux, ParametersList& beam_plist, ParametersList beam_ff, bool beam_ff_steered) {
        if (fluxes_steered_as_modules && flux.has<ParametersList>("formFactors"))
          if (auto flux_ff = flux.get<ParametersList>("formFactors"); !flux_ff.name().empty()) {
            if (beam_ff_steered && flux_ff.name() == beam_ff.name()) {  // same modelling: merge the parameters
              auto merged_ff = beam_ff;
              merged_ff += flux_ff;
              flux_ff = merged_ff;
            } else if (beam_ff_steered)
              CG_WARNING("IncomingBeams")
                  << "Form factors '" << flux_ff.name() << "' steered for the '" << flux.name()
                  << "' parton flux take precedence over the beam form factors '" << beam_ff.name() << "'.";
            if (!flux_ff.has<int>("pdgId"))
              flux_ff.set<int>("pdgId", beam_ff.get<int>("pdgId"));
            flux.set("formFactors", flux_ff);
            beam_plist.set("formFactors", flux_ff);  // keep the beam description consistent
            return;
          }
        flux.set("formFactors", beam_ff);
      };
  set_flux_form_factors(pos_flux, plist_pos, pos_form_factors, pos_form_factors_steered);
  set_flux_form_factors(neg_flux, plist_neg, neg_form_factors, neg_form_factors_steered);
  if (!structure_functions_parameters.empty()) {
    pos_flux.set("structureFunctions", structure_functions_parameters);
    neg_flux.set("structureFunctions", structure_functions_parameters);
  }
  plist_pos.set("partonFlux", pos_flux);
  plist_neg.set("partonFlux", neg_flux);

  if (auto mode = steerAs<int, mode::Kinematics>("mode"); mode != mode::Kinematics::invalid) {
    plist_pos.set("elastic", mode == mode::Kinematics::ElasticElastic || mode == mode::Kinematics::ElasticInelastic);
    plist_neg.set("elastic", mode == mode::Kinematics::ElasticElastic || mode == mode::Kinematics::InelasticElastic);
  } else {
    const auto set_beam_elasticity = [](ParametersList& plist_beam) {
      if (const auto& parton_flux_mod = plist_beam.get<ParametersList>("partonFlux"); !parton_flux_mod.name().empty())
        plist_beam.set("elastic", PartonFluxFactory::get().elastic(parton_flux_mod));
      else if (const auto& form_factors = plist_beam.get<ParametersList>("formFactors"); !form_factors.name().empty())
        plist_beam.set("elastic", !FormFactorsFactory::get().build(form_factors)->fragmenting());
      else {
        CG_WARNING("IncomingBeams") << "Neither kinematics mod, parton flux modelling, or form factors modelling "
                                       "were set. Assuming elastic emission.";
        plist_beam.set("elastic", true);
      }
    };
    set_beam_elasticity(plist_pos);
    set_beam_elasticity(plist_neg);
  }

  CG_DEBUG("IncomingBeams") << "Will build the following incoming beams:\n"
                            << "* " << plist_pos << "\n"
                            << "* " << plist_neg << ".";
  pos_beam_ = Beam(plist_pos);
  neg_beam_ = Beam(plist_neg);
}

void IncomingBeams::setSqrtS(double sqrt_s) {
  if (std::abs(pos_beam_.integerPdgId()) != std::abs(neg_beam_.integerPdgId()))
    throw CG_FATAL("IncomingBeams:setSqrtS")
        << "Trying to set √s with asymmetric beams"
        << " (" << pos_beam_.integerPdgId() << "/" << neg_beam_.integerPdgId() << ").\n"
        << "Please fill incoming beams objects manually!";
  const auto pz_abs = utils::fastSqrtSqDiff(0.5 * sqrt_s, PDG::get().mass(pos_beam_.integerPdgId()));
  pos_beam_.setMomentum(Momentum::fromPxPyPzM(0., 0., +pz_abs, PDG::get().mass(pos_beam_.integerPdgId())));
  neg_beam_.setMomentum(Momentum::fromPxPyPzM(0., 0., -pz_abs, PDG::get().mass(neg_beam_.integerPdgId())));
}

double IncomingBeams::s() const {
  const auto s_value = (pos_beam_.momentum() + neg_beam_.momentum()).mass2();
  CG_DEBUG("IncomingBeams:s") << "Beams momenta:\n"
                              << "\t" << pos_beam_.momentum() << "\n"
                              << "\t" << neg_beam_.momentum() << "\n"
                              << "\ts = (p1 + p2)^2 = " << s_value << ", sqrt(s) = " << std::sqrt(s_value) << ".";
  return s_value;
}

double IncomingBeams::sqrtS() const { return std::sqrt(s()); }

mode::Kinematics IncomingBeams::mode() const {
  if (const auto& mode = steerAs<int, mode::Kinematics>("mode"); mode != mode::Kinematics::invalid)
    return mode;
  return modeFromBeams(pos_beam_, neg_beam_);
}

mode::Kinematics IncomingBeams::modeFromBeams(const Beam& pos, const Beam& neg) {
  if (pos.elastic()) {
    if (neg.elastic())
      return mode::Kinematics::ElasticElastic;
    return mode::Kinematics::ElasticInelastic;
  }
  if (neg.elastic())
    return mode::Kinematics::InelasticElastic;
  return mode::Kinematics::InelasticInelastic;
}

void IncomingBeams::setStructureFunctions(int sf_model, int sr_model) const {
  static constexpr unsigned long kLHAPDFCodeDec = 10000000, kLHAPDFPartDec = 1000000;
  sf_model = (sf_model == 0 ? 11 /* SuriYennie */ : sf_model);
  sr_model = (sr_model == 0 ? 4 /* SibirtsevBlunden */ : sr_model);
  auto& sf_params = params_.operator[]<ParametersList>("structureFunctions");
  sf_params = StructureFunctionsFactory::get().describeParameters(sf_model).parameters().set(
      "sigmaRatio", SigmaRatiosFactory::get().describeParameters(sr_model).parameters());
  if (sf_model / kLHAPDFCodeDec == 1) {  // SF from parton
    const unsigned long integer_pdf_id = sf_model % kLHAPDFCodeDec;
    sf_params.setName("lhapdf"s)
        .set<int>("pdfId", integer_pdf_id % kLHAPDFPartDec)
        .set<int>("mode", integer_pdf_id / kLHAPDFPartDec);  // 0, 1, 2
  }
  params_.set("structureFunctions", sf_params);
  CG_DEBUG("IncomingBeams:setStructureFunctions") << "Structure functions modelling to be built: " << sf_params << ".";
}

const ParametersList& IncomingBeams::parameters() const {
  params_ = ParametersList(SteeredObject::parameters())
                .set<int>("beam1id", pos_beam_.integerPdgId())
                .set("beam1pz", +pos_beam_.momentum().pz() / numNucleons(pos_beam_.integerPdgId()))
                .set<int>("beam2id", neg_beam_.integerPdgId())
                .set("beam2pz", -neg_beam_.momentum().pz() / numNucleons(neg_beam_.integerPdgId()))
                .setAs<int, mode::Kinematics>("mode", mode());
  if (HeavyIon::isHI(pos_beam_.integerPdgId())) {
    const auto hi1 = HeavyIon::fromPdgId(std::abs(pos_beam_.integerPdgId()));
    params_.set<int>("beam1A", hi1.A).set<int>("beam1Z", static_cast<int>(hi1.Z));
  }
  if (HeavyIon::isHI(neg_beam_.integerPdgId())) {
    const auto hi2 = HeavyIon::fromPdgId(std::abs(neg_beam_.integerPdgId()));
    params_.set<int>("beam2A", hi2.A).set<int>("beam2Z", static_cast<int>(hi2.Z));
  }
  return params_;
}

ParametersDescription IncomingBeams::description() {
  auto desc = ParametersDescription();
  desc.addAs<int, pdgid_t>("beam1id", PDG::invalid).setDescription("PDG id of the positive-z beam particle");
  desc.add("beam1A", 0).setDescription("Atomic weight of the positive-z ion beam");
  desc.addAs<int, Element>("beam1Z", Element::invalid).setDescription("Atomic number of the positive-z ion beam");
  desc.addAs<int, pdgid_t>("beam2id", PDG::invalid).setDescription("PDG id of the negative-z beam particle");
  desc.add("beam2A", 0).setDescription("Atomic weight of the negative-z ion beam");
  desc.addAs<int, Element>("beam2Z", Element::invalid).setDescription("Atomic number of the negative-z ion beam");
  desc.add("pdgIds", std::vector<ParametersList>{}).setDescription("PDG description of incoming beam particles");
  desc.add("pdgIds", std::vector<int>{}).setDescription("PDG ids of incoming beam particles");
  desc.add("pz", std::vector<double>{}).setDescription("Beam momenta (in GeV/c; per nucleon for heavy ions)");
  desc.add("energies", std::vector<double>{}).setDescription("Beam energies (in GeV/c)");
  desc.add("sqrtS", 0.).setDescription("Two-beam centre of mass energy (in GeV)");
  desc.addAs<int, mode::Kinematics>("mode", mode::Kinematics::invalid)
      .setDescription("Process kinematics mode")
      .allow(1, "elastic")
      .allow(2, "elastic-inelastic")
      .allow(3, "inelastic-elastic")
      .allow(4, "double-dissociative")
      .allowAll();
  desc.addParametersDescriptionVector(
          "formFactors",
          FormFactorsFactory::get().describeParameters(formfac::gFFStandardDipoleHandler),
          std::vector<ParametersList>(
              2, FormFactorsFactory::get().describeParameters(formfac::gFFStandardDipoleHandler).parameters()))
      .setDescription("Beam form factors modelling");
  desc.add("structureFunctions", StructureFunctionsFactory::get().describeParameters("SuriYennie"))
      .setDescription("Beam inelastic structure functions modelling");
  return desc;
}
