/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2026-2027  Laurent Forthomme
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
#include <cmath>
#include <map>

#include "CepGen/Core/RunParameters.h"
#include "CepGen/Generator.h"
#include "CepGen/Modules/DrawerFactory.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Physics/Constants.h"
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

// Elastic (coherent) photon emissions only, with no survival factor!

using namespace std;
using namespace std::string_literals;

namespace {
  /// Phase space probed for a given initial state
  struct PhaseSpace {
    cepgen::Limits mass;  ///< diphoton invariant mass range (GeV)
    double pt_min;        ///< single photon transverse momentum threshold (GeV)
    double pt_max;        ///< upper bound for the leading photon transverse momentum plot (GeV)
    double pt_pair_max;   ///< upper bound for the pair transverse momentum plot (GeV)
    double qt_max;        ///< maximum (incoming) photon transverse momentum (GeV)
  };
  const map<string, PhaseSpace> kPhaseSpaces = {{"pp", {{100., 2000.}, 20., 500., 2., 2.}},
                                                {"pPb", {{10., 200.}, 4., 50., 2., 2.}},
                                                {"PbPb", {{5., 50.}, 2., 15., 0.25, 0.5}},
                                                {"ep", {{10., 200.}, 4., 50., 10., 10.}}};
  const vector<string> kPlots = {"invmass", "ypair", "ptpair", "acop", "ptgamma", "etagamma", "costhstar"};
  /// Loop content -> FPMC process id
  const map<string, int> kFpmcProcesses = {{"all", 16060}, {"W", 16061}, {"fermions", 16062}};

  /// Electromagnetic coupling in the default parameters card of the "loop_qcd_qed_sm" mg5_aMC model
  constexpr double MADLOOP_ALPHA = 1. / 137.;

  /// kT-integrated version of the kT-factorised fluxes for both beams
  vector<cepgen::ParametersList> integratedFluxes(const cepgen::validation::InitialState& state,
                                                  const string& flux,
                                                  double qt_max) {
    vector<cepgen::ParametersList> fluxes;
    for (const auto& pdg_id : state.pdg_ids)
      fluxes.emplace_back(
          cepgen::ParametersList()
              .setName("KTIntegrated")
              .set<cepgen::Limits>("kt2range", {0., qt_max * qt_max})
              .set("ktFlux", cepgen::ParametersList().setName(cepgen::validation::InitialState::ktFlux(flux, pdg_id))));
    return fluxes;
  }

  struct comparison_t final : cepgen::validation::Comparator {
    comparison_t(cepgen::Generator& gen, const cepgen::ParametersList& params, const PhaseSpace& ps, bool ratio)
        : cepgen::validation::Comparator(gen, params), ps_(ps), ratio_(ratio) {}

    void initialise() override {
      (*this)
          .book("invmass", "$m(\\gamma\\gamma)$", "GeV", cepgen::utils::Hist1D(50, ps_.mass))
          .book("ypair", "$y(\\gamma\\gamma)$", "", cepgen::utils::Hist1D(50, {-5., 5.}))
          .book("ptpair", "$p_{T}(\\gamma\\gamma)$", "GeV", cepgen::utils::Hist1D(50, {0., ps_.pt_pair_max}))
          .book("acop", "$1-|\\Delta\\phi(\\gamma,\\gamma)/\\pi|$", "", cepgen::utils::Hist1D(50, {0., 0.01}))
          .book("ptgamma", "$p_{T}(\\gamma_{lead})$", "GeV", cepgen::utils::Hist1D(50, {0., ps_.pt_max}))
          .book("etagamma", "$\\eta(\\gamma_{lead})$", "", cepgen::utils::Hist1D(50, {-5., 5.}))
          .book("costhstar", "$|cos(\\theta^{*})|$", "", cepgen::utils::Hist1D(40, {0., 1.}));
      for (const auto& plot : {"invmass", "ptpair", "acop", "ptgamma"})
        drawMode(plot) |= cepgen::utils::Drawer::Mode::logy;
      if (ratio_)
        for (const auto& plot : kPlots)
          drawMode(plot) |= cepgen::utils::Drawer::Mode::ratio;
    }
    void process(const cepgen::Event& evt) override {
      const auto& central = evt(cepgen::Particle::Role::CentralSystem);
      const auto &g1 = central.at(0).momentum(), &g2 = central.at(1).momentum(),
                 &q1 = evt(cepgen::Particle::Role::Parton1).at(0).momentum(),
                 &q2 = evt(cepgen::Particle::Role::Parton2).at(0).momentum();
      const auto pair = g1 + g2;
      // photon polar angle in the pair rest frame, from the Mandelstam variables (t-u = s cos(theta*))
      const auto cos_theta_star = ((q1 - g1).mass2() - (q2 - g1).mass2()) / pair.mass2();
      (*this)
          .fill("invmass", pair.mass())
          .fill("ypair", pair.rapidity())
          .fill("ptpair", pair.pt())
          .fill("acop", 1. - fabs(g1.deltaPhi(g2) * M_1_PI))
          .fill("costhstar", fabs(cos_theta_star));
      // identical photons: one entry per event (leading photon) to keep the bins statistically independent
      const auto& lead = g1.pt() > g2.pt() ? g1 : g2;
      (*this).fill("ptgamma", lead.pt()).fill("etagamma", lead.eta());
    }

  private:
    const PhaseSpace ps_;
    const bool ratio_;
  };
}  // namespace

/// Compare SM LbL between CepGen's pptopp, FPMC, and SuperChic
int main(int argc, char* argv[]) {
  int num_gen, num_threads;
  double mass_min, mass_max, pt_min;
  vector<string> states, processes, addons;
  string filename, plotter, flux, loops;
  bool ratio_plot;
  cepgen::ArgumentsParser(argc, argv)
      .addOptionalArgument("states,s",
                           "initial states to validate (any of: pp, pPb, PbPb, ep)",
                           &states,
                           vector{"pp"s, "pPb"s, "PbPb"s, "ep"s})
      .addOptionalArgument("processes,P",
                           "processes to generate (the first one is the reference)",
                           &processes,
                           vector{"pptopp"s, "pptopp:coll"s, "fpmc"s, "superchic"s})
      .addOptionalArgument(
          "addons,a", "additional libraries to load (e.g. path to libCepGenFpmc.so)", &addons, vector<string>{})
      .addOptionalArgument("flux,F", "kT-factorised flux modelling family (elastic, budnev, klein)", &flux, "budnev"s)
      .addOptionalArgument("loops,l", "particles in the loop (all, fermions, W)", &loops, "all"s)
      .addOptionalArgument("mass-min,m", "minimal pair mass (in GeV; <0: initial state default)", &mass_min, -1.)
      .addOptionalArgument("mass-max,M", "maximal pair mass (in GeV; <0: initial state default)", &mass_max, -1.)
      .addOptionalArgument("ptmin", "minimal photon pT (in GeV; <0: initial state default)", &pt_min, -1.)
      .addOptionalArgument("num-gen,n", "number of events to generate", &num_gen, 10'000)
      .addOptionalArgument("num-threads,t", "number of threads to generate events", &num_threads, 4)
      .addOptionalArgument("plotter,p", "type of plotter to user", &plotter, "root"s)
      .addOptionalArgument("ratio,r", "draw the ratio plot", &ratio_plot, false)
      .addOptionalArgument("filename,o", "output base filename", &filename, "validation/comparison_lightbylight_"s)
      .parse();
  if (kFpmcProcesses.count(loops) == 0)
    throw CG_FATAL("compare_lightbylight") << "Invalid loop content: '" << loops << "'.";

  cepgen::Generator gen;
  for (const auto& addon : addons)
    if (!cepgen::loadLibrary(addon))
      throw CG_FATAL("compare_lightbylight") << "Failed to load the '" << addon << "' add-on.";

  for (const auto& state_name : states) {
    const auto& state = cepgen::validation::InitialState::get(state_name);
    if (kPhaseSpaces.count(state_name) == 0)
      throw CG_FATAL("compare_lightbylight") << "No phase space defined for the '" << state_name << "' initial state.";
    auto ps = kPhaseSpaces.at(state_name);
    if (mass_min >= 0.)
      ps.mass.min() = mass_min;
    if (mass_max >= 0.)
      ps.mass.max() = mass_max;
    if (pt_min >= 0.)
      ps.pt_min = pt_min;

    comparison_t comp(
        gen,
        cepgen::ParametersList()
            .set("topLabel",
                 state.label + ", elastic $\\gamma\\gamma \\rightarrow \\gamma\\gamma$" +
                     (loops == "all" ? ""s : " ("s + loops + " loops only)"))
            .set("numEvents", num_gen)
            .set("numThreads", num_threads)
            .set("pathTemplate", filename + state.name + "_")
            .set("plotter", cepgen::ParametersList().setName(plotter).feed(plotter).set("format", "png,pdf"s)),
        ps,
        ratio_plot);

    auto& pars = gen.runParameters();
    for (const auto& proc_name : processes) {
      const auto tokens = cepgen::utils::split(proc_name, ':');
      const auto& module_name = tokens.at(0);
      const auto coll = tokens.size() > 1 && tokens.at(1) == "coll";
      if (!cepgen::utils::contains(cepgen::ProcessFactory::get().modules(), module_name)) {
        CG_WARNING("compare_lightbylight") << "Process '" << module_name << "' is not available. Skipping.";
        continue;
      }
      auto kin_params = state.kinematics(flux);
      cepgen::ParametersList proc_params;
      if (loops != "all" && (module_name == "superchic")) {
        CG_INFO("compare_lightbylight") << "'" << module_name << "' is only compared for all loops. Skipping it.";
        continue;
      }
      if (module_name == "fpmc") {
        if (state.pdg_ids != vector{2212, 2212} || state.pz.at(0) != state.pz.at(1)) {
          CG_INFO("compare_lightbylight")
              << "FPMC only handles symmetric pp beams. Skipping it for '" << state.name << "'.";
          continue;
        }
        kin_params = state.kinematics();  // photon fluxes are the ones of FPMC
        // looser than the CepGen cuts, as defined in the two-parton frame
        proc_params.set("fpmc",
                        cepgen::ParametersList()
                            .set("typepr", "EXC"s)
                            .set("typint", "QED"s)
                            .set<int>("iproc", kFpmcProcesses.at(loops))
                            .set<int>("nflux", 15)  // Budnev
                            .set<int>("isoftm", 0)  // no survival factor
                            .set<int>("aaexotic", 1)
                            .set<double>("ptmin", max(0.5 * ps.pt_min, ps.pt_min - ps.qt_max))
                            .set<double>("yjmin", -10.)
                            .set<double>("yjmax", 10.)
                            .set<double>("q2wwmx", ps.qt_max * ps.qt_max)
                            .set<double>("ywwmin", 0.9 * pow(0.5 * ps.mass.min() / state.pz.at(0), 2))
                            .set<double>("ywwmax", 0.99));
      } else if (module_name == "superchic") {
        if (state_name != "pp" && state_name != "PbPb") {
          CG_INFO("compare_lightbylight") << "SuperChic is not compared for '" << state.name << "'. Skipping it.";
          continue;
        }
        kin_params = state.kinematics();  // photon fluxes are the ones of SuperChic
        proc_params.set<int>("process", 59).set<cepgen::Limits>("massRange", ps.mass);
      } else {
        auto model = cepgen::ParametersList().setName("lightByLight").set<bool>("wLoop", loops != "fermions");
        if (loops == "W")
          model.set<vector<int> >("fermions", {});
        proc_params.set("partonsGenerator", coll ? "coll"s : "kt"s).set("model", model);
        if (coll) {  // use the kT-integrated version of the same fluxes
          kin_params.set("partonFluxes", integratedFluxes(state, flux, ps.qt_max));
        }
      }
      pars.setProcess(cepgen::ProcessFactory::get().build(module_name, proc_params));
      pars.process().kinematics().setParameters(kin_params.set<double>("qtmax", ps.qt_max)
                                                    .set<double>("ptmin", ps.pt_min)
                                                    .set<cepgen::Limits>("invmass", ps.mass)
                                                    .set<cepgen::Limits>("rapidity", {-10., 10.})
                                                    .set<cepgen::Limits>("ptdiff", {0., 2. * ps.mass.max()}));
      comp.loop(proc_name);
    }
  }
  return 0;
}
