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

#include <algorithm>
#include <cmath>
#include <map>

#include "CepGen/Core/RunParameters.h"
#include "CepGen/Generator.h"
#include "CepGen/Modules/DrawerFactory.h"
#include "CepGen/Modules/ProcessFactory.h"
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
//  - Elastic (coherent) photon emissions only, with no survival factor. In particular, the hadronic overlap of the two
//    ions is not removed for PbPb.
//  - The samples compared are:
//     * "pptogz": kT-factorised fluxes, linearly polarised photons (reference),
//     * "pptogz:coll": same matrix element for unpolarised, collinear photons. The fluxes are the kT-integrated versions
//        of the ones used above. The pair pT and acoplanarity are hence not expected to match,
//     * "fpmc": FPMC process 16072, through the CepGenFpmc add-on (https://github.com/cepgen/CepGenFpmc), to be loaded
//        with e.g. --addons /path/to/libCepGenFpmc.so. It is only defined for symmetric pp beams, and skipped otherwise.
//  - The mZ-dependent terms of the FPMC matrix element (eft_sqme_aaaz) are 3 times larger than in Eq. (2.3) of
//    arXiv:1703.10600, and it uses a massless Z in its two-to-two kinematics. It is hence not symmetric under t <-> u,
//    and is negative close to the production threshold. An agreement is only expected for m(gamma Z) >> mZ.
//  - The photons kT (hence pair pT, and acoplanarity) are harder in FPMC: for its flux 15, the virtuality is sampled in
//    [Q2min*Q2max, Q2max] instead of [Q2min, Q2max], and kT = Q is used. Cross sections are not affected.
//  - FPMC does not check the gamma-Z production threshold: its pT cut has to be larger than mZ/2 to remain above it.
//  - The xi cuts of CepGen are not applied to elastic beams: the phase space is defined through the pair mass instead.

using namespace std;
using namespace std::string_literals;

namespace {
  /// Phase space probed for a given initial state
  struct PhaseSpace {
    cepgen::Limits mass;  ///< photon-Z invariant mass range (GeV)
    double pt_min;        ///< photon/Z transverse momentum threshold (GeV)
    double pt_max;        ///< upper bound for the photon transverse momentum plot (GeV)
    double pt_pair_max;   ///< upper bound for the pair transverse momentum plot (GeV)
    double qt_max;        ///< maximum photon transverse momentum (GeV)
  };
  const map<string, PhaseSpace> kPhaseSpaces = {{"pp", {{300., 2000.}, 50., 1000., 2., 2.}},
                                                {"pPb", {{100., 500.}, 10., 250., 2., 2.}},
                                                {"PbPb", {{100., 300.}, 10., 150., 0.25, 0.5}},
                                                {"ep", {{100., 1000.}, 10., 500., 10., 10.}}};
  constexpr double kFpmcPtMin = 46.;  ///< smallest FPMC pT cut ensuring a photon-Z production above threshold (GeV)

  struct comparison_t final : cepgen::validation::Comparator {
    comparison_t(cepgen::Generator& gen, const cepgen::ParametersList& params, const PhaseSpace& ps, bool ratio)
        : cepgen::validation::Comparator(gen, params), ps_(ps), ratio_(ratio) {}

    void initialise() override {
      (*this)
          .book("invmass", "$m(\\gamma Z)$", "GeV", cepgen::utils::Hist1D(50, ps_.mass))
          .book("ypair", "$y(\\gamma Z)$", "", cepgen::utils::Hist1D(50, {-5., 5.}))
          .book("ptpair", "$p_{T}(\\gamma Z)$", "GeV", cepgen::utils::Hist1D(50, {0., ps_.pt_pair_max}))
          .book("acop", "$1-|\\Delta\\phi(\\gamma,Z)/\\pi|$", "", cepgen::utils::Hist1D(50, {0., 0.01}))
          .book("ptgamma", "$p_{T}(\\gamma)$", "GeV", cepgen::utils::Hist1D(50, {0., ps_.pt_max}))
          .book("etagamma", "$\\eta(\\gamma)$", "", cepgen::utils::Hist1D(50, {-5., 5.}))
          .book("yz", "$y(Z)$", "", cepgen::utils::Hist1D(50, {-5., 5.}))
          .book("costhstar", "$cos(\\theta^{*}_{\\gamma})$", "", cepgen::utils::Hist1D(40, {-1., 1.}));
      for (const auto& plot : {"ptpair", "acop"})
        drawMode(plot) |= cepgen::utils::Drawer::Mode::logy;
      if (ratio_)
        for (const auto& plot : {"invmass", "ypair", "ptpair", "acop", "ptgamma", "etagamma", "yz", "costhstar"})
          drawMode(plot) |= cepgen::utils::Drawer::Mode::ratio;
    }
    void process(const cepgen::Event& evt) override {
      const auto& central = evt(cepgen::Particle::Role::CentralSystem);
      const size_t i_gamma = central.at(0).pdgId() == cepgen::PDG::photon ? 0 : 1;
      const auto &gamma = central.at(i_gamma).momentum(), &z = central.at(1 - i_gamma).momentum(),
                 &q1 = evt(cepgen::Particle::Role::Parton1).at(0).momentum(),
                 &q2 = evt(cepgen::Particle::Role::Parton2).at(0).momentum();
      const auto pair = gamma + z;
      // photon polar angle in the pair rest frame, from the Mandelstam variables (t-u = (s-mZ^2) cos(theta*))
      const auto cos_theta_star = ((q1 - gamma).mass2() - (q2 - gamma).mass2()) / (pair.mass2() - z.mass2());
      (*this)
          .fill("invmass", pair.mass())
          .fill("ypair", pair.rapidity())
          .fill("ptpair", pair.pt())
          .fill("acop", 1. - fabs(gamma.deltaPhi(z) * M_1_PI))
          .fill("ptgamma", gamma.pt())
          .fill("etagamma", gamma.eta())
          .fill("yz", z.rapidity())
          .fill("costhstar", cos_theta_star);
    }

  private:
    const PhaseSpace ps_;
    const bool ratio_;
  };
}  // namespace

/// Compare the anomalous (dimension-8) two-photon production of a photon-Z pair between CepGen's pptogz and FPMC, for a
/// configurable set of initial states (see InitialStates.h). One set of plots is produced per initial state.
int main(int argc, char* argv[]) {
  int num_gen, num_threads;
  double zeta, zeta_tilde, mass_min, mass_max, pt_min;
  vector<string> states, processes, addons;
  string filename, plotter, flux;
  bool ratio_plot;
  cepgen::ArgumentsParser(argc, argv)
      .addOptionalArgument("states,s",
                           "initial states to validate (any of: pp, pPb, PbPb, ep)",
                           &states,
                           vector{"pp"s, "pPb"s, "PbPb"s, "ep"s})
      .addOptionalArgument("processes,P",
                           "processes to generate (the first one is the reference)",
                           &processes,
                           vector{"pptogz"s, "pptogz:coll"s, "fpmc"s})
      .addOptionalArgument(
          "addons,a", "additional libraries to load (e.g. path to libCepGenFpmc.so)", &addons, vector<string>{})
      .addOptionalArgument("flux,F", "kT-factorised flux modelling family (elastic, budnev, klein)", &flux, "budnev"s)
      .addOptionalArgument("zeta,z", "zeta anomalous coupling (in GeV^-4)", &zeta, 1.e-13)
      .addOptionalArgument("zeta-tilde,Z", "zeta-tilde anomalous coupling (in GeV^-4)", &zeta_tilde, 0.)
      .addOptionalArgument("mass-min,m", "minimal pair mass (in GeV; <0: initial state default)", &mass_min, -1.)
      .addOptionalArgument("mass-max,M", "maximal pair mass (in GeV; <0: initial state default)", &mass_max, -1.)
      .addOptionalArgument("ptmin", "minimal photon/Z pT (in GeV; <0: initial state default)", &pt_min, -1.)
      .addOptionalArgument("num-gen,n", "number of events to generate", &num_gen, 10'000)
      .addOptionalArgument("num-threads,t", "number of threads to generate events", &num_threads, 4)
      .addOptionalArgument("plotter,p", "type of plotter to user", &plotter, "root"s)
      .addOptionalArgument("ratio,r", "draw the ratio plot", &ratio_plot, false)
      .addOptionalArgument("filename,o", "output base filename", &filename, "validation/comparison_gammaz_"s)
      .parse();

  cepgen::Generator gen;
  for (const auto& addon : addons)
    if (!cepgen::loadLibrary(addon))
      throw CG_FATAL("compare_gammaz") << "Failed to load the '" << addon << "' add-on.";

  for (const auto& state_name : states) {
    const auto& state = cepgen::validation::InitialState::get(state_name);
    if (kPhaseSpaces.count(state_name) == 0)
      throw CG_FATAL("compare_gammaz") << "No phase space defined for the '" << state_name << "' initial state.";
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
                 state.label + ", elastic $\\gamma\\gamma \\rightarrow \\gamma Z$, " +
                     cepgen::utils::format("$\\zeta$ = %g, $\\tilde{\\zeta}$ = %g GeV$^{-4}$", zeta, zeta_tilde))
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
        CG_WARNING("compare_gammaz") << "Process '" << module_name << "' is not available. Skipping.";
        continue;
      }
      auto kin_params = state.kinematics(flux);
      cepgen::ParametersList proc_params;
      if (module_name == "fpmc") {
        if (state.pdg_ids != vector{2212, 2212} || state.pz.at(0) != state.pz.at(1)) {
          CG_INFO("compare_gammaz") << "FPMC only handles symmetric pp beams. Skipping it for '" << state.name << "'.";
          continue;
        }
        if (ps.pt_min < kFpmcPtMin) {
          CG_WARNING("compare_gammaz") << "FPMC requires a pT threshold above " << kFpmcPtMin << " GeV. Skipping it.";
          continue;
        }
        kin_params = state.kinematics();  // photon fluxes are the ones of FPMC
        // looser than the CepGen cuts, as defined in the two-parton frame for a massless Z
        proc_params.set("fpmc",
                        cepgen::ParametersList()
                            .set("typepr", "EXC"s)
                            .set("typint", "QED"s)
                            .set<int>("iproc", 16072)
                            .set<int>("nflux", 15)  // Budnev
                            .set<int>("isoftm", 0)  // no survival factor
                            .set<int>("aaexotic", 1)
                            .set<double>("a1a", zeta)
                            .set<double>("a2a", zeta_tilde)
                            .set<double>("anomcutoff", -1.)
                            .set<double>("ptmin", kFpmcPtMin)
                            .set<double>("yjmin", -10.)
                            .set<double>("yjmax", 10.)
                            .set<double>("q2wwmx", ps.qt_max * ps.qt_max)
                            .set<double>("ywwmin", 0.9 * pow(0.5 * ps.mass.min() / state.pz.at(0), 2))
                            .set<double>("ywwmax", 0.99));
      } else {
        proc_params.set("partonsGenerator", coll ? "coll"s : "kt"s)
            .set("model",
                 cepgen::ParametersList()
                     .setName("dim8EFTaz")
                     .set<double>("zeta", zeta)
                     .set<double>("zetaTilde", zeta_tilde));
        if (coll) {  // use the kT-integrated version of the same fluxes
          vector<cepgen::ParametersList> fluxes;
          for (const auto& pdg_id : state.pdg_ids)
            fluxes.emplace_back(
                cepgen::ParametersList()
                    .setName("KTIntegrated")
                    .set<cepgen::Limits>("kt2range", {0., ps.qt_max * ps.qt_max})
                    .set("ktFlux",
                         cepgen::ParametersList().setName(cepgen::validation::InitialState::ktFlux(flux, pdg_id))));
          kin_params.set("partonFluxes", fluxes);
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
