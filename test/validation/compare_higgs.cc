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

#include <cmath>

#include "CepGen/Core/RunParameters.h"
#include "CepGen/Generator.h"
#include "CepGen/Modules/DrawerFactory.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Physics/Modes.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Process/Process.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Collections.h"
#include "CepGen/Utils/Drawer.h"
#include "CepGen/Utils/Histogram.h"
#include "CepGen/Utils/Message.h"
#include "CepGen/Utils/String.h"
#include "Comparator.h"
#include "InitialStates.h"

// GENERAL REMARKS:
//  - mg5_aMC averages over the photon helicities, hence is to be compared to the unpolarised matrix element of pptos
//    (method:0), used as a reference. The kT-polarised matrix element (method:1) is expected to differ from both in the
//   photons azimuthal separation, and in the resonance pT.
//  - The same resonance mass is used in both generators (steered through the MASS block of the parameters card for
//    mg5_aMC). Unless --partial-width is set, the partial width used by pptos is the one of the "heft" model. For any
//    other mg5_aMC model, it has to be set by hand for the cross sections to be comparable.
//  - If "heft" cannot be downloaded by mg5_aMC, the same vertices are shipped with it in its "hgg_plugin": run once
//   "import model sm", "add model hgg_plugin" in mg5_aMC, and use --mg5-model sm__hgg_plugin.
//  - The default is pp at --sqrts. Any other initial state of InitialStates.h (pp, pPb, PbPb, ep) can be selected with
//    --initial-state, for elastic (coherent) emissions only. No survival factor is applied, in particular the hadronic
//    overlap of the two ions is not removed for PbPb.
//  - For a pseudoscalar, use --cp-odd, and a mg5_aMC model with a pseudoscalar-photon-photon vertex ("heft" only couples
//    its pseudoscalar to gluons). For a coupling g normalised as L = -g/4 S F Fdual, its value can be steered from the
//    partial width with --mg5-coupling, e.g. --pdgid 9000006 --mg5-process "a a > h1" --mg5-coupling pseudo/1.
//  - The helicity-averaged |M|^2 is the same for a scalar and a pseudoscalar: the comparison with mg5_aMC alone does not
//    probe the CP properties, unlike the kT-polarised matrix element (cos^2 vs. sin^2 of the photons azimuth).

using namespace std;
using namespace std::string_literals;

/// LO H -> gamma gamma partial width (in GeV) (effective coupling of mg5_aMC "heft" model, for default EWK
/// params, Gamma = A_H^2 m_H^3 / (64 pi))
static double heftPartialWidth(double mh) {
  constexpr double alpha_em = 1. / 132.507, g_f = 1.16639e-5, mz = 91.188, mt = 173.;
  const auto mz2 = mz * mz, mw2 = 0.5 * mz2 + sqrt(0.25 * mz2 * mz2 - alpha_em * M_PI * mz2 / (g_f * M_SQRT2));
  const auto vev = pow(g_f * M_SQRT2, -0.5), rt = pow(mh / mt, 2), rw = mh * mh / mw2;
  const auto a_h = 47. * 4. * M_PI * alpha_em / (72. * M_PI * M_PI * vev) *
                   (1. - 2. / 987. * rt * rt - 14. / 705. * rt + 33. / 470. * rw + 57. / 6580. * pow(rw, 2) +
                    87. / 65800. * pow(rw, 3) + 41. / 180950. * pow(rw, 4) + 5. / 119756. * pow(rw, 5) +
                    213. / 2.634632e7 * pow(rw, 6));
  return a_h * a_h * pow(mh, 3) / (64. * M_PI);
}

/// Compare the two-photon production of a single (pseudo)scalar resonance between CepGen's pptos and mg5_aMC, using by
/// default the hgg/haa effective couplings of the "heft" model for the latter.
int main(int argc, char* argv[]) {
  int num_gen, num_threads, mode, pdg_id;
  double mass, partial_width, sqrt_s, qt_max;
  vector<string> processes;
  string filename, plotter, mg5_process, mg5_model, mg5_coupling, initial_state, flux;
  bool coll_factor, cp_odd, ratio_plot;
  cepgen::ArgumentsParser(argc, argv)
      .addOptionalArgument("coll,c", "use collinear factorisation?", &coll_factor, false)
      .addOptionalArgument("processes,P",
                           "processes to generate (the first one is the reference)",
                           &processes,
                           vector{"pptos<method:0"s, "mg5_aMC"s, "pptos<method:1"s})
      .addOptionalArgument("num-gen,n", "number of events to generate", &num_gen, 50'000)
      .addOptionalArgument("num-threads,t", "number of threads to generate events", &num_threads, 4)
      .addOptionalArgument("mode", "kinematics mode (1=el-el, 2=el-inel, 3=inel-el, 4=inel-inel)", &mode, 1)
      .addOptionalArgument("pdgid", "resonance PDG id", &pdg_id, 25)
      .addOptionalArgument("mass,m", "resonance mass (in GeV)", &mass, 125.)
      .addOptionalArgument("partial-width,w",
                           "resonance partial width to two photons (in GeV; negative: mg5_aMC 'heft' model value)",
                           &partial_width,
                           -1.)
      .addOptionalArgument("cp-odd", "pseudoscalar resonance? (pptos only)", &cp_odd, false)
      .addOptionalArgument(
          "initial-state,i", "initial state (any of: pp, pPb, PbPb, ep; empty: pp at --sqrts)", &initial_state, "")
      .addOptionalArgument("flux,F",
                           "kT-factorised flux modelling family for --initial-state (default, elastic, budnev, klein)",
                           &flux,
                           "default")
      .addOptionalArgument("sqrts,s", "centre of mass energy (in GeV)", &sqrt_s, 14.e3)
      .addOptionalArgument("qtmax", "maximum parton kT (in GeV)", &qt_max, 50.)
      .addOptionalArgument("mg5-model", "mg5_aMC model", &mg5_model, "heft")
      .addOptionalArgument("mg5-process", "mg5_aMC process", &mg5_process, "a a > h")
      .addOptionalArgument("mg5-coupling",
                           "block/index of the resonance-photon-photon coupling in the mg5_aMC parameters card, to be "
                           "steered from the partial width (empty: keep the model value)",
                           &mg5_coupling,
                           "")
      .addOptionalArgument("plotter,p", "type of plotter to user", &plotter, "root")
      .addOptionalArgument("ratio,r", "draw the ratio plot", &ratio_plot, false)
      .addOptionalArgument("filename,f", "output base filename", &filename, "validation/comparison_higgs_")
      .parse();

  // beams kinematics
  cepgen::ParametersList kinematics;
  string beams_label;
  double pt_max = mode == 1 /*el*/ ? 2. : 50., qt_sublead_max = mode == 1 /*el*/ ? 1. : (mode == 4 /*DD*/ ? 50. : 2.);
  if (initial_state.empty()) {
    kinematics.set<vector<int> >("pdgIds", {2212, 2212}).set<double>("sqrtS", sqrt_s).set<int>("mode", mode);
    beams_label = cepgen::utils::format("%g TeV", sqrt_s * 1.e-3);
  } else {
    if (mode != static_cast<int>(cepgen::mode::Kinematics::ElasticElastic))
      throw CG_FATAL("compare_higgs") << "Only elastic emissions are supported for the '" << initial_state
                                      << "' initial state.";
    const auto& state = cepgen::validation::InitialState::get(initial_state);
    if (coll_factor && (initial_state == "pPb" || initial_state == "PbPb"))
      CG_WARNING("compare_higgs")
          << "The default collinear flux for heavy ions is not scaled by Z^2, and is computed for "
          << "the proton mass: only the ratios between samples are meaningful.";
    kinematics = state.kinematics(coll_factor ? "default"s : flux);
    beams_label = state.label;
    if (initial_state == "PbPb")  // coherent emission: kT < 1/R
      pt_max = 0.25, qt_sublead_max = 0.1;
    else if (initial_state == "pPb")
      qt_sublead_max = 0.1;
    else if (initial_state == "ep")  // no form factor suppression for the lepton
      pt_max = qt_max;
  }
  kinematics.set<double>("qtmax", qt_max);

  if (partial_width < 0.) {
    if (mass > 160.)
      CG_WARNING("compare_higgs")
          << "The 'heft' effective coupling is an expansion in (m/2mW)^2: the cross sections of "
          << "both generators are unphysical for a resonance mass of " << mass << " GeV.";
    partial_width = heftPartialWidth(mass);
  }
  CG_LOG << "Partial width to two photons used for pptos: " << partial_width * 1.e6 << " keV.";

  struct comparison_t final : cepgen::validation::Comparator {
    using cepgen::validation::Comparator::Comparator;
    void initialise() override {
      book("y", "$y(S)$", "", cepgen::utils::Hist1D(50, {-6., 6.}));
      book("logxi1", "$log_{10}(\\xi_{1})$", "", cepgen::utils::Hist1D(50, {-5., 0.}));
      book("logxi2", "$log_{10}(\\xi_{2})$", "", cepgen::utils::Hist1D(50, {-5., 0.}));
      vector<string> log_plots;
      if (!coll_factor) {  // photons are collinear to the beams otherwise
        book("pt", "$p_{T}(S)$", "GeV", cepgen::utils::Hist1D(50, {0., pt_max}));
        book("qtlead", "$q_{T}^{lead}(\\gamma)$", "GeV", cepgen::utils::Hist1D(50, {0., pt_max}));
        book("qtsublead", "$q_{T}^{sublead}(\\gamma)$", "GeV", cepgen::utils::Hist1D(50, {0., qt_sublead_max}));
        book("dphi", "$|\\Delta\\phi(\\gamma,\\gamma)/\\pi|$", "", cepgen::utils::Hist1D(50, {0., 1.}));
        log_plots = {"pt", "qtlead", "qtsublead"};
      }
      if (mode >= 3) {  // positive-z beam dissociates
        book("mx", "$M_{X}$", "GeV", cepgen::utils::Hist1D(50, {0., 1000.}));
        log_plots.emplace_back("mx");
      }
      for (const auto& plot : log_plots)
        drawMode(plot) |= cepgen::utils::Drawer::Mode::logy;
      if (ratio_plot)
        for (const auto& plot : {"y", "logxi1", "logxi2", "pt", "qtlead", "qtsublead", "dphi", "mx"})
          drawMode(plot) |= cepgen::utils::Drawer::Mode::ratio;
    }
    void process(const cepgen::Event& evt) override {
      const auto &res = evt(cepgen::Particle::Role::CentralSystem).at(0).momentum(),
                 &q1 = evt(cepgen::Particle::Role::Parton1).at(0).momentum(),
                 &q2 = evt(cepgen::Particle::Role::Parton2).at(0).momentum(),
                 &p1 = evt(cepgen::Particle::Role::IncomingBeam1).at(0).momentum(),
                 &p2 = evt(cepgen::Particle::Role::IncomingBeam2).at(0).momentum();
      fill("y", res.rapidity());
      fill("logxi1", log10(q1.energy() / p1.energy()));
      fill("logxi2", log10(q2.energy() / p2.energy()));
      if (!coll_factor) {
        fill("pt", res.pt());
        fill("qtlead", max(q1.pt(), q2.pt()));
        fill("qtsublead", min(q1.pt(), q2.pt()));
        fill("dphi", fabs(q1.deltaPhi(q2)) * M_1_PI);
      }
      if (mode >= 3)  // positive-z beam dissociates
        fill("mx", evt(cepgen::Particle::Role::OutgoingBeam1).at(0).momentum().mass());
    }
    bool coll_factor{false};
    bool ratio_plot{false};
    int mode{0};
    double pt_max{2.}, qt_sublead_max{1.};
  };

  cepgen::Generator gen;
  // use the same resonance properties in the whole CepGen runtime (once the PDG library is loaded)
  const auto resonance_id = static_cast<cepgen::pdgid_t>(pdg_id);
  auto resonance = cepgen::PDG::get().has(resonance_id)
                       ? cepgen::PDG::get()(pdg_id)
                       : cepgen::ParticleProperties(resonance_id, "S", "S", 0, mass, 0., {}, 0.);
  resonance.mass = mass;
  cepgen::PDG::get().define(resonance);

  auto comp = comparison_t(
      gen,
      cepgen::ParametersList()
          .set("topLabel",
               cepgen::validation::Comparator::modeFromId(mode) +
                   cepgen::utils::format(
                       " $\\gamma\\gamma \\rightarrow S$ (%s), $m_{S}$ = %g GeV, "s, beams_label.data(), mass) +
                   (cp_odd ? "CP-odd, "s : ""s) + (coll_factor ? "coll."s : "$k_{T}$"s))
          .set("numEvents", num_gen)
          .set("numThreads", num_threads)
          .set("pathTemplate", filename)
          .set("plotter", cepgen::ParametersList().setName(plotter).feed(plotter).set("format", "png,pdf"s)));
  comp.coll_factor = coll_factor;
  comp.mode = mode;
  comp.pt_max = pt_max;
  comp.qt_sublead_max = qt_sublead_max;
  comp.ratio_plot = ratio_plot;

  auto& pars = gen.runParameters();
  for (const auto& proc_name : processes) {
    const auto module_name = cepgen::utils::split(proc_name, '<').at(0);
    auto proc = proc_name;
    if (!cepgen::utils::contains(cepgen::ProcessFactory::get().modules(), module_name)) {
      CG_WARNING("compare_higgs") << "Process module '" << module_name << "' is not registered; skipping.";
      continue;
    }
    if (coll_factor && proc_name == "pptos<method:1") {  // falls back to the on-shell matrix element
      CG_INFO("compare_higgs") << "No polarised matrix element for collinear photons; skipping '" << proc_name << "'.";
      continue;
    }
    auto proc_params = cepgen::ParametersList().set("partonsGenerator", coll_factor ? "coll"s : "kt"s);
    if (module_name == "mg5_aMC") {
      proc += "<process:'"s + mg5_process + "'";
      proc += "<model:'"s + mg5_model + "'";
      proc += "<modelParameters/mass/"s + to_string(pdg_id) + ":" + to_string(mass);  // resonance mass (SLHA)
      if (!mg5_coupling.empty())
        proc += "<modelParameters/"s + mg5_coupling + ":" +  // Gamma = g^2 m^3 / (64 pi)
                cepgen::utils::format("%.12e", sqrt(64. * M_PI * partial_width / pow(mass, 3)));
    } else {
      proc_params.set<int>("resonance", pdg_id).set<double>("partialWidth", partial_width);
      if (cp_odd)  // can also be steered through the process name
        proc_params.set<bool>("cpOdd", true);
    }
    pars.setProcess(cepgen::ProcessFactory::get().build(proc, proc_params));
    cepgen::PDG::get().define(resonance);  // may have been overridden by the mg5_aMC model properties
    pars.process().kinematics().setParameters(kinematics);
    comp.loop(proc_name);
  }
  return 0;
}
