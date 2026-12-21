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

/// Validation of the TMDlib kt-dependent photon flux against the Budnev (in)elastic kt-dependent fluxes, and
/// against a collinear photon PDF (e.g. LUXqed through LHAPDF), in the collinear limit.
///
/// All quantities are momentum densities, x*f, following the CepGen conventions:
///  - kt-dependent fluxes are x dN/(dx dkt^2) (with d^2kt/pi = dkt^2), the inelastic Budnev one being further
///    differential in the remnant squared mass M_X^2;
///  - collinear fluxes/PDFs are x f(x, mu^2).
/// The collinear limit is defined as
///  - T(x, mu)  = int_{kt2min}^{mu^2} dkt^2 phi_TMD(x, kt^2, mu)
///  - B(x, mu)  = int_{kt2min}^{mu^2} dkt^2 int_{(m_p+m_pi0)^2}^{M_X^2(Q^2 = mu^2/(1-x))} dM_X^2 phi_Budnev,inel
///  - E(x, mu)  = int_{kt2min}^{mu^2} dkt^2 phi_Budnev,el(x, kt^2)
///  - L(x, mu)  = x f_gamma(x, mu^2) from the collinear reference (elastic + inelastic)
/// The photon TMD of the parton branching sets is generated perturbatively (no intrinsic photon), hence it is
/// expected to be close to the inelastic contribution B, while L ~ B + E.

#include <algorithm>
#include <cmath>
#include <fstream>
#include <memory>
#include <numeric>

#include "CepGen/Core/Exception.h"
#include "CepGen/Generator.h"
#include "CepGen/Modules/DrawerFactory.h"
#include "CepGen/Modules/PartonFluxFactory.h"
#include "CepGen/PartonFluxes/CollinearFlux.h"
#include "CepGen/PartonFluxes/KTFlux.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Physics/Utils.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Drawer.h"
#include "CepGen/Utils/Graph.h"
#include "CepGen/Utils/Message.h"
#include "CepGen/Utils/String.h"

using namespace std;
using namespace std::string_literals;
using cepgen::utils::Drawer;

namespace {
  constexpr double kMXmin = 1.0732;  ///< lowest remnant mass, m_p + m_pi0 (GeV)

  /// Trapezoidal integration of a function over [min, max], on a logarithmic grid
  template <typename F>
  double integrateLog(F&& function, double min, double max, size_t num_points) {
    if (!(max > min) || min <= 0. || num_points < 2)
      return 0.;
    const double log_min = std::log(min), step = (std::log(max) - log_min) / (num_points - 1);
    double sum = 0.;
    for (size_t i = 0; i < num_points; ++i) {
      const double value = std::exp(log_min + i * step);
      sum += (i == 0 || i == num_points - 1 ? 0.5 : 1.) * function(value) * value;  // d(value) = value d(ln value)
    }
    return sum * step;
  }

  /// Vertical range for a logarithmic axis: data range, with headroom for the (top-left) legend
  cepgen::Limits logRange(const vector<cepgen::utils::Graph1D>& graphs, double headroom, double max_decades) {
    double min = 0., max = 0.;
    for (const auto& graph : graphs)
      for (const auto& point : graph.points())
        if (const double value = point.second; value > 0.)
          min = (min == 0. ? value : std::min(min, value)), max = std::max(max, value);
    if (max <= 0.)
      return cepgen::Limits{};
    return cepgen::Limits{std::max(0.5 * min, max * std::pow(10., -max_decades)), max * headroom};
  }

  /// Least-squares slope of ln(y) vs ln(x), for positive values only
  double logLogSlope(const vector<double>& xs, const vector<double>& ys) {
    vector<double> lx, ly;
    for (size_t i = 0; i < xs.size(); ++i)
      if (xs.at(i) > 0. && ys.at(i) > 0. && std::isfinite(ys.at(i)))
        lx.emplace_back(std::log(xs.at(i))), ly.emplace_back(std::log(ys.at(i)));
    if (lx.size() < 3)
      return std::nan("");
    const double n = lx.size(), mx = std::accumulate(lx.begin(), lx.end(), 0.) / n,
                 my = std::accumulate(ly.begin(), ly.end(), 0.) / n;
    double sxy = 0., sxx = 0.;
    for (size_t i = 0; i < lx.size(); ++i)
      sxy += (lx.at(i) - mx) * (ly.at(i) - my), sxx += (lx.at(i) - mx) * (lx.at(i) - mx);
    return sxx > 0. ? sxy / sxx : std::nan("");
  }
}  // namespace

int main(int argc, char* argv[]) {
  vector<double> mu_values, x_shapes;
  double mu_shape, kt2min;
  int num_x, num_kt, num_mx;
  string tmd_set, reference_set, plotter, format, filename;
  bool quiet;

  cepgen::ArgumentsParser(argc, argv)
      .addOptionalArgument("mu,m", "evolution scales for the collinear limit (GeV)", &mu_values, vector{10., 30., 100.})
      .addOptionalArgument("mu-shape", "evolution scale for the kt shapes and ratio map (GeV)", &mu_shape, 30.)
      .addOptionalArgument("x-shapes", "x values for the kt shapes", &x_shapes, vector{1.e-3, 1.e-2, 1.e-1})
      .addOptionalArgument("kt2min", "lower kt^2 bound of the integrations (GeV^2)", &kt2min, 1.e-4)
      .addOptionalArgument("num-x", "number of x points", &num_x, 40)
      .addOptionalArgument("num-kt", "number of kt^2 integration/scan points", &num_kt, 150)
      .addOptionalArgument("num-mx", "number of M_X^2 integration points", &num_mx, 80)
      .addOptionalArgument("tmd-set", "TMDlib set (empty: module default)", &tmd_set, ""s)
      .addOptionalArgument("reference,r",
                           "LHAPDF photon set for the collinear reference (empty: none)",
                           &reference_set,
                           "LUXlep-NNPDF31_nlo_as_0118_luxqed"s)
      .addOptionalArgument("quiet,q", "silence the TMDlib output", &quiet, true)
      .addOptionalArgument("plotter,p", "type of plotter to use", &plotter, "root"s)
      .addOptionalArgument("format,f", "output format of the ROOT plots", &format, "pdf"s)
      .addOptionalArgument("filename,o", "output base filename", &filename, "validation/tmd_vs_budnev_"s)
      .parse();

  cepgen::initialise();

  //--- build all fluxes
  if (!cepgen::KTFluxFactory::get().has("tmd")) {
    CG_WARNING("compare_tmd_kt_fluxes") << "TMDlib wrapper ('tmd' kt flux) is not available. Skipping the validation.";
    return 0;
  }
  auto tmd_params = cepgen::ParametersList().set("partonPdgId", (int)cepgen::PDG::photon).set("quiet", quiet);
  if (!tmd_set.empty())
    tmd_params.set("set", tmd_set);
  const auto tmd = cepgen::KTFluxFactory::get().build("tmd", tmd_params);
  const auto budnev_inel = cepgen::KTFluxFactory::get().build("BudnevInelastic");
  const auto budnev_el = cepgen::KTFluxFactory::get().build("BudnevElastic");
  unique_ptr<cepgen::CollinearFlux> reference;
  if (!reference_set.empty()) {
    if (!cepgen::CollinearFluxFactory::get().has("lhapdf"))
      CG_WARNING("compare_tmd_kt_fluxes") << "LHAPDF wrapper not available; no collinear reference will be drawn.";
    else
      try {
        reference = cepgen::CollinearFluxFactory::get().build(
            "lhapdf", cepgen::ParametersList().set("set", reference_set).set("partonPdgId", (int)cepgen::PDG::photon));
      } catch (const cepgen::Exception& exc) {
        CG_WARNING("compare_tmd_kt_fluxes")
            << "Failed to build the collinear reference '" << reference_set << "': " << exc.message();
      }
  }
  const double mp2 = budnev_inel->mass2(), mx2min = kMXmin * kMXmin;

  //--- flux definitions (all x * f)
  // TMD at evolution scale mu (the 'q2' argument of the TMD flux is the squared evolution scale)
  const auto phi_tmd = [&](double x, double kt2, double mu) { return tmd->fluxQ2(x, kt2, mu * mu); };
  // inelastic Budnev, integrated over M_X^2 up to the remnant mass where Q^2 = mu^2/(1-x)
  const auto phi_budnev_inel = [&](double x, double kt2, double mu) {
    const double mx2max = cepgen::utils::kt::mX2(x, kt2, mu * mu / (1. - x), mp2);
    return integrateLog([&](double mx2) { return budnev_inel->fluxMX2(x, kt2, mx2); }, mx2min, mx2max, num_mx);
  };
  const auto phi_budnev_el = [&](double x, double kt2) { return budnev_el->fluxMX2(x, kt2, mp2); };
  // collinear limits
  const auto coll_tmd = [&](double x, double mu) {
    return integrateLog([&](double kt2) { return phi_tmd(x, kt2, mu); }, kt2min, mu * mu, num_kt);
  };
  const auto coll_budnev_inel = [&](double x, double mu) {
    return integrateLog([&](double kt2) { return phi_budnev_inel(x, kt2, mu); }, kt2min, mu * mu, num_kt);
  };
  const auto coll_budnev_el = [&](double x, double mu) {
    return integrateLog([&](double kt2) { return phi_budnev_el(x, kt2); }, kt2min, mu * mu, num_kt);
  };

  {  //--- check the set actually holds a photon density
    bool has_photon = false;
    for (const auto& x : {1.e-3, 1.e-2, 1.e-1})
      for (const auto& kt2 : {1., 10., 100.})
        has_photon |= phi_tmd(x, kt2, 100.) > 0.;
    if (!has_photon) {
      CG_WARNING("compare_tmd_kt_fluxes")
          << "The TMDlib set '" << tmd->parameters().get<string>("set")
          << "' returns no photon density (probed at mu = 100 GeV); it is most likely a "
             "pure QCD set. Use a set with QED evolution, e.g. "
             "'PB-NLO+QED-HERAI+II-set2'.";
      return 1;
    }
  }

  //--- plotting helpers
  auto drawer_params = cepgen::ParametersList();
  if (plotter == "root")
    drawer_params.set("format", format);
  unique_ptr<Drawer> drawer;
  if (cepgen::DrawerFactory::get().has(plotter))
    drawer = cepgen::DrawerFactory::get().build(plotter, drawer_params);
  else
    CG_WARNING("compare_tmd_kt_fluxes") << "Plotter '" << plotter << "' is not available; no plot will be produced.";
  const auto draw = [&](vector<cepgen::utils::Graph1D>& graphs,
                        const string& name,
                        const string& title,
                        const string& x_label,
                        const string& y_label,
                        const Drawer::Mode& mode) {
    if (!drawer)
      return;
    cepgen::utils::DrawableColl coll;
    for (auto& graph : graphs) {
      graph.xAxis().setLabel(x_label);
      graph.yAxis().setLabel(y_label);
      coll.emplace_back(&graph);
    }
    drawer->draw(coll, filename + name, title, mode);
  };
  const Drawer::Mode log_ratio = Drawer::Mode::logx | Drawer::Mode::logy | Drawer::Mode::grid | Drawer::Mode::ratio;

  ofstream out(filename + "summary.txt");
  out << "# TMDlib vs Budnev kt-dependent photon fluxes, collinear limit (all values: x*f)\n"
      << "# kt2 in [" << kt2min << ", mu^2] GeV^2; M_X in [" << kMXmin << ", M_X(Q^2 = mu^2/(1-x))] GeV\n"
      << "# reference: " << (reference ? reference_set : "none"s) << "\n"
      << "# mu\tx\tT(TMD)\tB(Budnev inel)\tE(Budnev el)\tL(reference)\tT/B\tT/L\n";

  //--- 1. collinear limit vs x, for each mu
  const auto x_values = cepgen::Limits{1.e-4, 0.5}.generate(num_x, true);
  vector<cepgen::utils::Graph1D> ratio_vs_x;
  for (const auto& mu : mu_values) {
    const auto mu_label = cepgen::utils::format("$\\mu$ = %g GeV", mu);
    // reference first: it is the denominator of the ratio panel
    cepgen::utils::Graph1D gr_ref("ref", "LHAPDF photon (ref.)"), gr_tmd("tmd", "TMDlib"),
        gr_inel("inel", "Budnev inelastic"), gr_el("el", "Budnev elastic"), gr_sum("sum", "Budnev el. + inel.");
    cepgen::utils::Graph1D gr_ratio(cepgen::utils::format("ratio_mu%g", mu), mu_label);
    vector<double> xs_fit, ratios_fit;
    for (const auto& x : x_values) {
      const double t = coll_tmd(x, mu), b = coll_budnev_inel(x, mu), e = coll_budnev_el(x, mu),
                   l = reference ? reference->fluxQ2(x, mu * mu) : 0.;
      gr_tmd.addPoint(x, t), gr_inel.addPoint(x, b), gr_el.addPoint(x, e), gr_sum.addPoint(x, b + e);
      if (reference)
        gr_ref.addPoint(x, l);
      if (b > 0.)
        gr_ratio.addPoint(x, t / b);
      if (x >= 1.e-3 && x <= 0.1)
        xs_fit.emplace_back(x), ratios_fit.emplace_back(t / (reference && l > 0. ? l : b + e));
      out << mu << "\t" << x << "\t" << t << "\t" << b << "\t" << e << "\t" << l << "\t" << (b > 0. ? t / b : 0.)
          << "\t" << (l > 0. ? t / l : 0.) << "\n";
    }
    ratio_vs_x.emplace_back(gr_ratio);
    vector<cepgen::utils::Graph1D> graphs;
    if (reference)
      graphs.emplace_back(gr_ref);
    else
      graphs.emplace_back(gr_sum);
    graphs.emplace_back(gr_tmd), graphs.emplace_back(gr_inel), graphs.emplace_back(gr_el);
    if (reference)
      graphs.emplace_back(gr_sum);
    graphs.front().yAxis().setRange(logRange(graphs, 30., 6.));
    draw(graphs,
         cepgen::utils::format("collinear_mu%g", mu),
         "Collinear limit ($k_{T}^{2} < \\mu^{2}$), " + mu_label,
         "$x$",
         cepgen::utils::format("$x f_{\\gamma}(x, \\mu^{2} = %g GeV^{2})$", mu * mu),
         log_ratio);

    //--- normalisation diagnostic: a constant ratio of pi^(+/-1), or a power-law of slope -/+1 in x, points to a
    //    d^2kt vs dkt^2, or x f vs f convention mismatch
    const double slope = logLogSlope(xs_fit, ratios_fit);
    double mean_ratio = 0.;
    for (const auto& ratio : ratios_fit)
      mean_ratio += ratio / ratios_fit.size();
    CG_LOG << "mu = " << mu << " GeV: TMD/" << (reference ? reference_set : "(Budnev el.+inel.)"s)
           << " in 1e-3 < x < 0.1: mean ratio = " << mean_ratio << ", d ln(ratio)/d ln(x) = " << slope << ".\n\t"
           << "Hints: ratio ~ 1/pi or pi -> d^2kt vs dkt^2 normalisation; slope ~ -1 or +1 -> extra/missing x factor.";
  }

  //--- 2. mu dependence of the TMD/Budnev inelastic ratio
  draw(ratio_vs_x,
       "ratio_vs_x",
       "TMDlib / Budnev inelastic, collinear limit",
       "$x$",
       "$T(x, \\mu) / B(x, \\mu)$",
       Drawer::Mode::logx | Drawer::Mode::grid);

  //--- 3. kt shapes at fixed x, for mu = mu_shape
  const auto kt2_values = cepgen::Limits{kt2min, mu_shape * mu_shape}.generate(num_kt, true);
  for (const auto& x : x_shapes) {
    // all curves share the same kt^2 points, as required by the ratio panel; the elastic flux is shown in the
    // collinear plots only, as its ratio to the inelastic flux spans too many orders of magnitude
    cepgen::utils::Graph1D gr_inel("inel", "Budnev inelastic ($M_{X}$-integrated)"), gr_tmd("tmd", "TMDlib");
    for (const auto& kt2 : kt2_values)
      gr_inel.addPoint(kt2, phi_budnev_inel(x, kt2, mu_shape)), gr_tmd.addPoint(kt2, phi_tmd(x, kt2, mu_shape));
    vector<cepgen::utils::Graph1D> graphs{gr_inel, gr_tmd};
    graphs.front().yAxis().setRange(logRange(graphs, 30., 8.));
    draw(graphs,
         cepgen::utils::format("ktshape_x%g_mu%g", x, mu_shape),
         cepgen::utils::format("x = %g, $\\mu$ = %g GeV", x, mu_shape),
         "$k_{T}^{2}$ (GeV$^{2}$)",
         "$x \\varphi(x, k_{T}^{2})$ (GeV$^{-2}$)",
         log_ratio);
  }

  //--- 4. ratio map in the (x, kt^2) plane, for mu = mu_shape
  cepgen::utils::Graph2D map(filename + cepgen::utils::format("ratio_map_mu%g", mu_shape),
                             cepgen::utils::format("log_{10}(TMDlib / Budnev inel.), $\\mu$ = %g GeV", mu_shape));
  for (const auto& x : cepgen::Limits{1.e-4, 0.5}.generate(num_x / 2, true))
    for (const auto& kt2 : cepgen::Limits{kt2min, mu_shape * mu_shape}.generate(num_x / 2, true))
      if (const double t = phi_tmd(x, kt2, mu_shape), b = phi_budnev_inel(x, kt2, mu_shape); t > 0. && b > 0.)
        map.addPoint(std::log10(x), std::log10(kt2), std::log10(t / b));
  map.xAxis().setLabel("log_{10}(x)");
  map.yAxis().setLabel("log_{10}($k_{T}^{2}$/GeV$^{2}$)");
  map.zAxis().setLabel("log_{10}(TMDlib/Budnev inel.)");
  if (drawer)
    try {
      drawer->draw(map, Drawer::Mode::col);
    } catch (const cepgen::Exception& exc) {
      CG_WARNING("compare_tmd_kt_fluxes") << "Failed to draw the ratio map with '" << plotter << "': " << exc.message();
    }

  CG_LOG << "Summary table written in \"" << filename << "summary.txt\".";
  return 0;
}
