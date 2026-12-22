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

#include "CepGen/Core/RunParameters.h"
#include "CepGen/EventFilter/EventModifier.h"
#include "CepGen/Generator.h"
#include "CepGen/Modules/EventModifierFactory.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Process/Process.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Collections.h"
#include "CepGen/Utils/Message.h"
#include "Comparator.h"

using namespace std;
using namespace std::string_literals;

namespace {
  /// Bins of uniform width in log-scale
  vector<double> logBins(size_t num_bins, double min, double max) {
    vector<double> bins;
    for (size_t i = 0; i <= num_bins; ++i)
      bins.emplace_back(min * pow(max / min, static_cast<double>(i) / num_bins));
    return bins;
  }
  /// Bins centred on integers: unit width for the lowest multiplicities, and increasing with it above
  vector<double> multiplicityBins(double max_multiplicity) {
    vector<double> bins{0.5};
    while (bins.back() < max_multiplicity)
      bins.emplace_back(bins.back() + max(1., floor(0.1 * bins.back())));
    return bins;
  }
}  // namespace

/// Compare the stable products of a dissociated proton for all remnants fragmentation algorithms, in single-dissociative
/// dilepton production events
int main(int argc, char* argv[]) {
  int num_gen, num_threads;
  double sqrt_s, pt_min, eta_max;
  vector<string> hadronisers;
  string filename, plotter;
  cepgen::ArgumentsParser(argc, argv)
      .addOptionalArgument("hadronisers,H",
                           "hadronisation algorithms to compare (first one used as a reference)",
                           &hadronisers,
                           vector{"pythia8"s, "pythia6"s, "herwig6"s, "sherpa"s})
      .addOptionalArgument("num-gen,n", "number of events to generate", &num_gen, 50'000)
      .addOptionalArgument("num-threads,t", "number of threads to generate events", &num_threads, 1)
      .addOptionalArgument("sqrts,s", "centre of mass energy (in GeV)", &sqrt_s, 14.e3)
      .addOptionalArgument("ptmin", "minimum lepton pT (in GeV)", &pt_min, 25.)
      .addOptionalArgument("etamax", "maximum lepton |eta|", &eta_max, 2.5)
      .addOptionalArgument("plotter,p", "type of plotter to user", &plotter, "root")
      .addOptionalArgument("filename,f", "output base filename", &filename, "validation/comparison_hadronisers_")
      .parse();

  struct comparison_t final : cepgen::validation::Comparator {
    using cepgen::validation::Comparator::Comparator;
    void initialise() override {
      using Mode = cepgen::utils::Drawer::Mode;
      (*this)
          .book("mult", "$N_{fragments}$", "", cepgen::utils::Hist1D(multiplicityBins(300.)))
          .book("pt", "$p_{T}^{fragment}$", "GeV", cepgen::utils::Hist1D(logBins(50, 0.05, 100.)))
          .book("eta", "$\\eta^{fragment}$", "", cepgen::utils::Hist1D(50, {-5., 20.}))
          .book("phi", "$\\phi^{fragment}/\\pi$", "", cepgen::utils::Hist1D(50, {0., 2.}));
      for (const auto& plot : {"mult", "pt", "eta", "phi"})
        drawMode(plot) |= Mode::ratio;
      for (const auto& plot : {"mult", "pt"})
        drawMode(plot) |= Mode::logx;
      for (const auto& plot : {"mult", "pt", "eta"})
        drawMode(plot) |= Mode::logy;
    }
    /// Set the algorithm to run on all events of the next sample
    void setHadroniser(std::unique_ptr<cepgen::EventModifier> hadroniser) { hadroniser_ = std::move(hadroniser); }
    void process(const cepgen::Event& parton_level_evt) override {
      // only the unweighted events are fragmented here: as a part of the generator's event modification sequence, this
      // would also be done for all trials rejected by the unweighting procedure
      auto evt = parton_level_evt;
      double weight = 1.;
      if (!hadroniser_->run(evt, weight, false) || weight == 0.)
        return;  // system cannot be fragmented by this algorithm, e.g. too light for its constituents
      const auto fragments = evt.stableParticlesWithRole(cepgen::Particle::Role::OutgoingBeam1);
      fill("mult", fragments.size());
      for (const auto& fragment : fragments) {
        const auto& mom = fragment.momentum();
        (*this).fill("pt", mom.pt()).fill("eta", mom.eta()).fill("phi", mom.phi() * M_1_PI);
      }
    }

  private:
    std::unique_ptr<cepgen::EventModifier> hadroniser_;
  };

  cepgen::Generator gen;
  auto comp = comparison_t(
      gen,
      cepgen::ParametersList()
          .set("topLabel",
               cepgen::utils::format(
                   "SD $\\gamma\\gamma \\rightarrow \\mu^{+}\\mu^{-}$ (%g TeV), $p_{T}^{\\mu} >$ %g GeV",
                   sqrt_s * 1.e-3,
                   pt_min))
          .set("numEvents", num_gen)
          .set("numThreads", num_threads)
          .set("pathTemplate", filename)
          .set("chi2Tests", false)  // fragments of a same event are correlated, and models are expected to differ
          .set("plotter", cepgen::ParametersList().setName(plotter).feed(plotter).set("format", "png,pdf"s)));

  auto& pars = gen.runParameters();
  for (const auto& algorithm : hadronisers) {
    if (!cepgen::utils::contains(cepgen::EventModifierFactory::get().modules(), algorithm)) {
      CG_WARNING("compare_hadronisers") << "Hadroniser '" << algorithm << "' is not registered; skipping.";
      continue;
    }
    pars.setProcess(cepgen::ProcessFactory::get().build("lpair", cepgen::ParametersList().set<int>("pair", 13)));
    pars.process().kinematics().setParameters(cepgen::ParametersList()
                                                  .set<vector<int> >("pdgIds", {2212, 2212})
                                                  .set<double>("sqrtS", sqrt_s)
                                                  .set<int>("mode", 3 /* inelastic-elastic */)
                                                  .set<double>("ptmin", pt_min)
                                                  .set<cepgen::Limits>("eta", {-eta_max, eta_max}));
    auto hadroniser = cepgen::EventModifierFactory::get().build(algorithm);
    if (algorithm == "sherpa")
      // same definition of stable particles for all algorithms: only Sherpa keeps K0S and hyperons undecayed by default
      hadroniser->readString("HADRON_DECAYS: {Max_Proper_Lifetime: 1000.}");  // c*tau, in mm
    hadroniser->initialise(pars);
    comp.setHadroniser(std::move(hadroniser));
    comp.loop(algorithm);
  }
  return 0;
}
