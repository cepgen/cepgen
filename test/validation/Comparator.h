/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2024-2026  Laurent Forthomme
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

#ifndef CepGen_Validation_Comparator_h
#define CepGen_Validation_Comparator_h

#include <cmath>
#include <fstream>

#if __has_include(<boost/json/src.hpp>)
// header-only Boost.JSON, for the comparison summaries; to be included in a single translation unit, as each validation
// executable is built from one source file
#include <boost/json/src.hpp>
#define CEPGEN_VALIDATION_MANIFEST
#endif

#include "CepGen/Core/Exception.h"
#include "CepGen/Core/SteeredObject.h"
#include "CepGen/Generator.h"
#include "CepGen/Modules/DrawerFactory.h"
#include "CepGen/Utils/Drawer.h"
#include "CepGen/Utils/Histogram.h"
#include "CepGen/Utils/ProgressBar.h"
#include "CepGen/Utils/String.h"

namespace cepgen::validation {
  using namespace std::string_literals;

  class Comparator : public SteeredObject<Comparator> {
  public:
    explicit Comparator(Generator& gen, const ParametersList& params)
        : SteeredObject(params),
          gen_(gen),
          top_label_(steer<std::string>("topLabel")),
          path_tmpl_(steer<std::string>("pathTemplate")),
          num_events_(steer<int>("numEvents")),
          num_threads_(steer<int>("numThreads")),
          chi2_tests_(steer<bool>("chi2Tests")),
          bar_(num_events_) {
      bar_.setTimer();  // enable the time counter in progress bar
    }
    ~Comparator() override {
      try {
        finalise();
      } catch (const Exception& err) {
        err.handled();  // its content is reported in the message below
        CG_ERROR("Comparator") << "Caught exception while finalising the comparison:\n" << err.what();
      }
    }

    static ParametersDescription description() {
      auto desc = ParametersDescription();
      desc.add("topLabel", ""s);
      desc.add("pathTemplate", "."s);
      desc.add("numEvents", 10000);
      desc.add("numThreads", 4);
      desc.add("chi2Tests", true);
      return desc;
    }

    virtual void initialise() = 0;
    /// Add a monitorable distribution to the stack to be analysed
    inline Comparator& book(const std::string& name,
                            const std::string& var,
                            const std::string& unit,
                            utils::Hist1D hist) {
      hist.xAxis().setLabel(var + (unit.empty() ? "" : " (" + unit + ")"));
      hist.yAxis().setLabel("d$\\sigma$/d" + var + " (pb" + (unit.empty() ? "" : "/" + unit) + ")");
      m_hist1d_tmpl_.insert(std::make_pair(name, std::move(hist)));
      m_draw_modes_[name] = cepgen::utils::Drawer::Mode::nostack | cepgen::utils::Drawer::Mode::grid;
      return *this;
    }
    /// Perform the process initialisation and event generation
    inline void loop(const std::string& sample_name) {
      bar_.reset();
      if (!initialised_) {
        initialise();
        initialised_ = true;
      }
      addSample(sample_name);
      const auto cross_section = gen_.computeXsection();
      cross_sections_[this_sample_] = cross_section;
      weight_ = static_cast<double>(cross_section) / num_events_;
      gen_.generate(
          num_events_,
          [this](const Event& event, size_t event_id) {
            process(event);
            bar_.update(++event_id);
          },
          num_threads_);
    }
    /// Fill a named histogram with a scalar value
    inline Comparator& fill(const std::string& plot_name, double value) {
      m_hist1ds_.at(plot_name).at(this_sample_).fill(value, weight_);
      return *this;
    }
    /// Human-readable label for a CepGen kinematics mode (cepgen::mode::Kinematics numbering)
    static std::string modeFromId(int mode) {
      switch (static_cast<cepgen::mode::Kinematics>(mode)) {
        case cepgen::mode::Kinematics::ElasticElastic:
          return "Elastic";
        case cepgen::mode::Kinematics::InelasticElastic:  // beam 1 dissociates
          return "SD^{+}";
        case cepgen::mode::Kinematics::ElasticInelastic:  // beam 2 dissociates
          return "SD^{-}";
        case cepgen::mode::Kinematics::InelasticInelastic:
          return "DD";
        default:
          return "invalid";
      }
    }

  protected:
    /// Event-level processing for analysis
    virtual void process(const Event&) = 0;
    /// Include a sample to the comparison
    inline Comparator& addSample(const std::string& sample_name) {
      this_sample_ = sample_name;
      if (std::find(samples_.begin(), samples_.end(), this_sample_) == samples_.end()) {
        samples_.emplace_back(sample_name);
        for (const auto& h_tmpl : m_hist1d_tmpl_)
          m_hist1ds_[h_tmpl.first].insert(std::make_pair(this_sample_, h_tmpl.second));
      }
      if (ref_sample_.empty())
        setReferenceSample(this_sample_);
      return *this;
    }
    /// Specify which sample is used as reference for ratio plots
    inline Comparator& setReferenceSample(const std::string& sample_name) {
      ref_sample_ = sample_name;
      return *this;
    }
    /// Provide some drawing options for the comparison output plots
    inline utils::Drawer::Mode& drawMode(const std::string& plot_name) { return m_draw_modes_[plot_name]; }
    /// Perform all comparisons: plots/analyses
    inline void finalise() {
      auto plotter = steer<ParametersList>("plotter");
      if (plotter.empty())
        return;
      auto plt = cepgen::DrawerFactory::get().build(plotter.set<std::string>("format", "png,pdf"));
      std::map<std::string, std::map<std::string, std::pair<double, size_t> > > chi2_tests;  // plot -> sample -> test
      for (auto& plot : m_hist1ds_) {
        for (auto& gr : plot.second)
          gr.second.scale(1., true);  // differential cross section (labels are in pb/unit)
        cepgen::utils::DrawableColl coll;
        for (auto& gr : plot.second) {
          std::string chi2_info;
          if (chi2_tests_ && gr.first != ref_sample_) {  // do not compute chi^2 test for reference sample
            size_t ndf;
            const auto chi2 = gr.second.chi2test(plot.second.at(ref_sample_), ndf);
            chi2_info = cepgen::utils::format(", $\\chi^{2}$/ndf = %g/%zu", chi2, ndf);
            chi2_tests[plot.first][gr.first] = std::make_pair(chi2, ndf);
          }
          gr.second.setTitle(std::string(gr.first + chi2_info));
          if (gr.first == ref_sample_)  // the first object is used as a denominator for the ratio plots
            coll.insert(coll.begin(), &gr.second);
          else
            coll.emplace_back(&gr.second);
        }
        plt->draw(coll, path_tmpl_ + plot.first, top_label_, m_draw_modes_[plot.first]);
      }
      writeManifest(chi2_tests);
    }

  private:
    /// Write a JSON summary of this comparison (samples, cross sections, plots, and chi^2 tests) along with the plots,
    /// e.g. to be used by the CepGen website for the publication of all validation plots
    void writeManifest(
        const std::map<std::string, std::map<std::string, std::pair<double, size_t> > >& chi2_tests) const {
#ifdef CEPGEN_VALIDATION_MANIFEST
      namespace json = boost::json;
      const auto number = [](double value) -> json::value {  // JSON has no representation for non-finite numbers
        return std::isfinite(value) ? json::value(value) : json::value(nullptr);
      };
      const auto file_base = path_tmpl_.substr(path_tmpl_.find_last_of('/') + 1);  // relative to the plots directory
      json::array samples;
      for (const auto& sample : samples_) {
        json::object sample_info{{ "name", sample }};
        if (const auto it = cross_sections_.find(sample); it != cross_sections_.end()) {
          sample_info["xsec"] = number(it->second);
          sample_info["xsecUncertainty"] = number(it->second.uncertainty());
        }
        samples.emplace_back(std::move(sample_info));
      }
      json::array plots;
      for (const auto& [name, tmpl] : m_hist1d_tmpl_) {
        json::object tests;
        if (const auto it = chi2_tests.find(name); it != chi2_tests.end())
          for (const auto& [sample, test] : it->second)
            tests[sample] = json::object{{"chi2", number(test.first)}, { "ndf", test.second }};
        plots.emplace_back(json::object{{"name", name},
                                        {"label", tmpl.xAxis().label()},
                                        {"png", file_base + name + ".png"},
                                        {"pdf", file_base + name + ".pdf"},
                                        { "chi2",
                                          std::move(tests) }});
      }
      const json::object manifest{{"title", top_label_},
                                  {"prefix", file_base},
                                  {"numEvents", num_events_},
                                  {"reference", ref_sample_},
                                  {"samples", std::move(samples)},
                                  { "plots",
                                    std::move(plots) }};
      std::ofstream(path_tmpl_ + "manifest.json") << json::serialize(manifest) << "\n";
      CG_INFO("Comparator") << "Comparison summary written in \"" << path_tmpl_ << "manifest.json\".";
#else
      (void)chi2_tests;
      CG_INFO("Comparator") << "Boost.JSON not found: no comparison summary written.";
#endif
    }

    std::map<std::string, utils::Hist1D> m_hist1d_tmpl_;
    std::map<std::string, std::map<std::string, utils::Hist1D> > m_hist1ds_;
    std::map<std::string, utils::Drawer::Mode> m_draw_modes_;
    std::vector<std::string> samples_;
    Generator& gen_;
    const std::string top_label_, path_tmpl_;
    const int num_events_;
    const int num_threads_;
    const bool chi2_tests_;  ///< Compute the chi^2 tests with respect to the reference sample?
    utils::ProgressBar bar_;

    bool initialised_{false};
    std::string ref_sample_, this_sample_;
    std::map<std::string, Value> cross_sections_;
    double weight_{0.};
  };
}  // namespace cepgen::validation

#endif
