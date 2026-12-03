/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2025  Laurent Forthomme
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

#include <fstream>
#include <sciplot/sciplot.hpp>
#include <variant>

#include "CepGen/Core/Exception.h"
#include "CepGen/Modules/DrawerFactory.h"
#include "CepGen/Utils/Drawer.h"
#include "CepGen/Utils/Graph.h"
#include "CepGen/Utils/Histogram.h"
#include "CepGen/Utils/Piper.h"
#include "CepGen/Utils/String.h"
#include "CepGen/Version.h"

using namespace std::string_literals;

/// Collection of Sciplot utilities
namespace cepgen::sciplot {
  /// Sciplot drawable objects drawing utility
  class Drawer final : public utils::Drawer {
  public:
    /// Class constructor
    explicit Drawer(const ParametersList& params)
        : utils::Drawer(params),
          palette_name_(steer<std::string>("paletteName")),
          font_name_(steer<std::string>("fontName")),
          width_(steer<int>("width")),
          height_(steer<int>("height")),
          font_size_(steer<int>("fontSize")),
          line_width_(steer<int>("lineWidth")) {}

    static ParametersDescription description() {
      auto desc = utils::Drawer::description();
      desc.setDescription("Sciplot drawing utility");
      desc.add("paletteName", "set1"s);
      desc.add("fontName", "Palatino"s);
      desc.add("width", 360).setDescription("plot width, in points (1cm>~28pt)");
      desc.add("height", 200).setDescription("plot width, in points (1cm>~28pt)");
      desc.add("fontSize", 12);
      desc.add("lineWidth", 3);
      return desc;
    }

    const Drawer& draw(const utils::Graph1D& graph, const Mode& mode) const override {
      ::sciplot::Plot2D plot;
      build(plot, graph);
      style(plot, mode);
      plotAndSave({plot}, graph.name(), graph.title());
      return *this;
    }
    const Drawer& draw(const utils::Graph2D& graph, const Mode&) const override {
      ::sciplot::Plot3D plot;
      build(plot, graph);
      ::sciplot::Figure fig{{plot}};
      plotAndSave({plot}, graph.name(), graph.title());
      return *this;
    }
    const Drawer& draw(const utils::Hist1D& hist, const Mode& mode) const override {
      ::sciplot::Plot2D plot;
      build(plot, hist);
      style(plot, mode);
      plotAndSave({plot}, hist.name(), hist.title());
      return *this;
    }
    const Drawer& draw(const utils::Hist2D& hist, const Mode& mode) const override {
      ::sciplot::Plot3D plot;
      build(plot, hist);
      style(plot, mode);
      plotAndSave({plot}, hist.name(), hist.title());
      return *this;
    }

    const Drawer& draw(const utils::DrawableColl& coll,
                       const std::string& name,
                       const std::string& title,
                       const Mode& mode) const override {
      ::sciplot::Plot2D plot;
      int graph_line_style = 1, hist_line_style = 1;
      for (const auto& obj : coll) {
        if (obj->isHist1D())
          if (const auto* hist = dynamic_cast<const utils::Hist1D*>(obj); hist)
            build(plot, *hist, hist_line_style++);
        if (obj->isGraph1D())
          if (const auto* graph = dynamic_cast<const utils::Graph1D*>(obj); graph)
            build(plot, *graph, graph_line_style++);
      }
      style(plot, mode);
      if (!(mode & Mode::nostack))
        CG_WARNING("sciplot::Drawer::draw") << "Stacked plots are not yet available for this drawer. By default, all "
                                               "distributions will be drawn unstacked.";
      plotAndSave({plot}, name, title);
      return *this;
    }

  private:
    /// Convert the (small) subset of LaTeX used in CepGen labels into text understood by gnuplot's enhanced mode
    static std::string delatexify(const std::string& tok) {
      return utils::replaceAll(tok,
                               {{"$", ""},         {"\\to", "→"},    {"\\rightarrow", "→"}, {"\\Delta", "Δ"},
                                {"\\Gamma", "Γ"}, {"\\Lambda", "Λ"}, {"\\Omega", "Ω"},     {"\\Phi", "Φ"},
                                {"\\Pi", "Π"},    {"\\Psi", "Ψ"},    {"\\Sigma", "Σ"},     {"\\Theta", "Θ"},
                                {"\\alpha", "α"}, {"\\beta", "β"},   {"\\chi", "χ"},       {"\\delta", "δ"},
                                {"\\epsilon", "ε"}, {"\\eta", "η"},  {"\\gamma", "γ"},     {"\\lambda", "λ"},
                                {"\\mu", "μ"},    {"\\nu", "ν"},     {"\\omega", "ω"},     {"\\phi", "φ"},
                                {"\\pi", "π"},    {"\\psi", "ψ"},    {"\\rho", "ρ"},       {"\\sigma", "σ"},
                                {"\\tau", "τ"},   {"\\theta", "θ"}});
    }
    void plotAndSave(std::vector<::sciplot::PlotVariant> plots,
                     const std::string& name,
                     const std::string& title) const {
      // the figure title is only drawn by Sciplot for multi-plot layouts: set it on each plot instead
      const auto full_title = "CepGen v"s + version::tag + (!title.empty() ? " - "s + delatexify(title) : ""s);
      for (auto& plot : plots)
        std::visit(
            [this, &full_title](auto& plt) {
              plt.gnuplot("set title '" + utils::replaceAll(full_title, "'", "''") + "' font '" + font_name_ + "," +
                          std::to_string(font_size_ - 2) + "'");
            },
            plot);
      ::sciplot::Figure fig{{plots}};
      fig.palette(palette_name_);
      ::sciplot::Canvas canvas{{fig}};
      canvas.size(width_, height_);
      canvas.save(name + ".pdf");
    }
    void style(::sciplot::Plot& plot, const Mode& mode) const {
      plot.xtics().fontName(font_name_).fontSize(font_size_);
      plot.ytics().fontName(font_name_).fontSize(font_size_);
      plot.ztics().fontName(font_name_).fontSize(font_size_);
      if (mode & Mode::logx)
        plot.xtics().logscale(10);
      if (mode & Mode::logy)
        plot.ytics().logscale(10);
      if (mode & Mode::logz)
        plot.ztics().logscale(10);
      if (mode & Mode::grid) {
        auto& grid = plot.grid();
        grid.xtics().dashType(3);
        grid.ytics().dashType(3);
        grid.ztics().dashType(3);
      }
    }
    void build(::sciplot::Plot2D& plot, const utils::Graph1D& graph, int line_style = 1) const {
      plot.fontName(font_name_).fontSize(font_size_);
      plot.xlabel(delatexify(graph.xAxis().label())).fontName(font_name_).fontSize(font_size_);
      plot.ylabel(delatexify(graph.yAxis().label())).fontName(font_name_).fontSize(font_size_);
      if (!graph.empty()) {
        std::vector<double> x_values, y_values;
        for (const auto& [x_value, y_value] : graph.points()) {
          x_values.emplace_back(x_value.value);
          y_values.emplace_back(y_value);
        }
        if (const auto& x_range = graph.xAxis().range(); x_range.valid())
          plot.xrange(x_range.min(), x_range.max());
        if (const auto& y_range = graph.yAxis().range(); y_range.valid())
          plot.yrange(y_range.min(), y_range.max());
        plot.drawCurve(x_values, y_values).label(delatexify(graph.title())).dashType(line_style).lineWidth(line_width_);
      }
    }
    void build(::sciplot::Plot3D& plot, const utils::Graph2D& graph) const {
      plot.fontName(font_name_).fontSize(font_size_);
      plot.xlabel(delatexify(graph.xAxis().label())).fontName(font_name_).fontSize(font_size_);
      plot.ylabel(delatexify(graph.yAxis().label())).fontName(font_name_).fontSize(font_size_);
      plot.zlabel(delatexify(graph.zAxis().label())).fontName(font_name_).fontSize(font_size_);
      plot.border().clear();
      plot.border().bottomLeftFront();
      plot.border().bottomRightFront();
      plot.border().leftVertical();
      if (!graph.empty()) {
        std::vector<double> x_values, y_values, z_values;
        for (const auto& [x_value, yz_values] : graph.points())
          for (const auto& [y_value, z_value] : yz_values) {
            x_values.emplace_back(x_value.value);
            y_values.emplace_back(y_value.value);
            z_values.emplace_back(z_value);
          }
        if (const auto& x_range = graph.xAxis().range(); x_range.valid())
          plot.xrange(x_range.min(), x_range.max());
        if (const auto& y_range = graph.yAxis().range(); y_range.valid())
          plot.yrange(y_range.min(), y_range.max());
        if (const auto& z_range = graph.zAxis().range(); z_range.valid())
          plot.zrange(z_range.min(), z_range.max());
        plot.drawDots(x_values, y_values, z_values).label(delatexify(graph.title())).lineWidth(line_width_);
      }
    }
    void build(::sciplot::Plot2D& plot, const utils::Hist1D& hist, int line_style = 1) const {
      plot.fontName(font_name_).fontSize(font_size_);
      plot.xlabel(delatexify(hist.xAxis().label())).fontName(font_name_).fontSize(font_size_);
      plot.ylabel(delatexify(hist.yAxis().label())).fontName(font_name_).fontSize(font_size_);
      if (!hist.empty()) {
        const auto bins = hist.bins(utils::Histogram::BinMode::both);
        std::vector<double> entries_per_bin, unc_per_bin;
        for (const auto& value : hist.values()) {
          entries_per_bin.emplace_back(value);
          unc_per_bin.emplace_back(value.uncertainty());
        }
        if (const auto& x_range = hist.xAxis().range(); x_range.valid())
          plot.xrange(x_range.min(), x_range.max());
        if (const auto& y_range = hist.yAxis().range(); y_range.valid())
          plot.yrange(y_range.min(), y_range.max());
        // colour-blind-safe (Okabe-Ito) colours; samples also differ by their marker shape
        static const std::vector<std::string> kColours{"#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"};
        // gnuplot point types: open circle, square, up-triangle, diamond and down-triangle
        // (open markers, to keep the error bars and the other samples visible behind them)
        static const std::vector<int> kMarkers{6, 4, 8, 12, 10};
        const auto sample_id = static_cast<size_t>(line_style - 1);
        plot.drawErrorBarsY(bins, entries_per_bin, unc_per_bin)
            .label(delatexify(hist.title()))
            .lineColor(kColours.at(sample_id % kColours.size()))
            .lineWidth(line_width_)
            .pointType(kMarkers.at(sample_id % kMarkers.size()));
        plot.gnuplot("set pointsize 0.5");  // the per-plot point size only accepts integers
      }
    }
    void build(::sciplot::Plot3D& plot, const utils::Hist2D& hist) const {
      plot.fontName(font_name_).fontSize(font_size_);
      plot.xlabel(delatexify(hist.xAxis().label())).fontName(font_name_).fontSize(font_size_);
      plot.ylabel(delatexify(hist.yAxis().label())).fontName(font_name_).fontSize(font_size_);
      plot.zlabel(delatexify(hist.zAxis().label())).fontName(font_name_).fontSize(font_size_);
      plot.border().clear();
      plot.border().bottomLeftFront();
      plot.border().bottomRightFront();
      plot.border().leftVertical();
      if (!hist.empty()) {
        const auto bins_x = hist.binsX(utils::Histogram::BinMode::both),
                   bins_y = hist.binsY(utils::Histogram::BinMode::both);
        std::vector<double> all_bins_x, all_bins_y, entries_per_bin;
        for (size_t ix = 0; ix < hist.nbinsX(); ++ix) {
          const std::vector unitary_bins_x(bins_y.size(), bins_x.at(ix));
          all_bins_x.insert(all_bins_x.end(), unitary_bins_x.begin(), unitary_bins_x.end());
          all_bins_y.insert(all_bins_y.end(), bins_y.begin(), bins_y.end());
          for (size_t iy = 0; iy < hist.nbinsY(); ++iy)
            entries_per_bin.emplace_back(hist.value(ix, iy));
        }
        plot.drawDots(all_bins_x, all_bins_y, entries_per_bin)
            .label(delatexify(hist.title()))
            .lineWidth(line_width_)
            .fillIntensity(0.5)
            .borderShow();
        plot.boxWidthRelative(1.);
      }
    }

    const std::string palette_name_;
    const std::string font_name_;
    const int width_;
    const int height_;
    const int font_size_;
    const int line_width_;
  };
}  // namespace cepgen::sciplot
using SciplotDrawer = cepgen::sciplot::Drawer;
REGISTER_DRAWER("sciplot", SciplotDrawer);
