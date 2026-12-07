/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2022-2026  Laurent Forthomme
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

#include "CepGen/Core/ParametersList.h"
#include "CepGen/Generator.h"
#include "CepGen/HelicityAmplitudes/HelicityAmplitudes.h"
#include "CepGen/Integration/FunctionIntegrand.h"
#include "CepGen/Integration/Integrator.h"
#include "CepGen/Modules/DrawerFactory.h"
#include "CepGen/Modules/IntegratorFactory.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/ArgumentsParser.h"
#include "CepGen/Utils/Drawer.h"
#include "CepGen/Utils/Graph.h"
#include "CepGen/Utils/Message.h"
#include "CepGen/Utils/String.h"

using namespace std::complex_literals;
using namespace std::string_literals;

int main(int argc, char* argv[]) {
  cepgen::initialise();

  std::string integr_name, plotter;
  bool logy, draw_grid;
  int num_points;
  std::vector<std::string> models;
  std::vector<double> shats;
  cepgen::ArgumentsParser(argc, argv)
      .addOptionalArgument("integrator,i", "type of integrator used", &integr_name, "Vegas")
      .addOptionalArgument("logy,l", "logarithmic y-axis", &logy, false)
      .addOptionalArgument("draw-grid,g", "draw the x/y grid", &draw_grid, false)
      .addOptionalArgument("plotter,p", "type of plotter to user", &plotter, "")
      .addOptionalArgument("num-points,n", "number of points to compute", &num_points, 20)
      .addOptionalArgument("models,m",
                           "amplitudes models to plot",
                           &models,
                           cepgen::amplitudes::HelicityAmplitudesFactory::get().modules())
      .addOptionalArgument("shat,s", "two-photon c.m.s.", &shats, std::vector{400., 2400.})
      .parse();

  auto integrator = cepgen::IntegratorFactory::get().build(integr_name);

  const std::vector<short> lambdas = {-1, 0, 1};
  auto dsig_dcosth = [&integrator, &lambdas](
                         const cepgen::amplitudes::HelicityAmplitudes& ampl, double shat, double costh) -> double {
    const auto mw = cepgen::PDG::get().mass(cepgen::PDG::W), mw2 = mw * mw;
    const auto kin = cepgen::amplitudes::Kinematics::fromSCosTheta(shat, costh, mw2, mw2);
    auto dsig = [&ampl, &kin, &lambdas](double theta1, double phi1, double theta2, double phi2) -> double {
      auto l = [](short lam, double theta, double phi) -> std::complex<double> {
        auto dp = [](double theta) -> double { return 0.5 * (1. + cos(theta)) * M_SQRT2; };
        auto d0 = [](double theta) -> double { return sin(theta); };
        auto dm = [](double theta) -> double { return 0.5 * (1. - cos(theta)) * M_SQRT2; };
        if (lam < 0)
          return dp(theta) * exp(std::complex<double>(0., -phi));
        if (lam > 0)
          return dm(theta) * exp(std::complex<double>(0., +phi));
        return -std::complex<double>(d0(theta), 0.);
      };
      auto lbar = [&l](short lam, double theta, double phi) -> std::complex<double> {
        return std::conj(l(lam, theta, phi));
      };

      auto p = [&kin, &ampl](short lam3, short lam4, short lam3p, short lam4p) -> std::complex<double> {
        std::complex<double> p{0., 0.};
        for (const auto& lam1 : std::vector<short>{-1, 1})
          for (const auto& lam2 : std::vector<short>{-1, 1}) {
            CG_DEBUG("dsig_dcosth") << kin << "?"
                                    << ampl.amplitude(kin, cepgen::amplitudes::HelicityState{lam1, lam2, lam3, lam4})
                                    << "?"
                                    << std::conj(ampl.amplitude(
                                           kin, cepgen::amplitudes::HelicityState{lam1, lam2, lam3p, lam4p}));
            p += ampl.amplitude(kin, cepgen::amplitudes::HelicityState{lam1, lam2, lam3, lam4}) *
                 std::conj(ampl.amplitude(kin, cepgen::amplitudes::HelicityState{lam1, lam2, lam3p, lam4p}));
          }
        return p;
      };

      auto d = [&l](short lam, short lamp, double theta, double phi) -> std::complex<double> {
        return l(lam, theta, phi) * std::conj(l(lamp, theta, phi));
      };
      auto dbar = [&lbar](short lam, short lamp, double theta, double phi) -> std::complex<double> {
        return lbar(lam, theta, phi) * std::conj(lbar(lamp, theta, phi));
      };

      double dsig{0.};
      // indices contraction
      for (const auto& lam3p : lambdas)
        for (const auto& lam4p : lambdas)
          for (const auto& lam3 : lambdas)
            for (const auto& lam4 : lambdas) {
              CG_DEBUG("dsig_dcosth") << p(lam3, lam4, lam3p, lam4p) << ":" << d(lam3, lam3p, theta1, phi1) << ":"
                                      << dbar(lam4, lam4p, theta2, phi2);
              dsig += std::norm(p(lam3, lam4, lam3p, lam4p) * d(lam3, lam3p, theta1, phi1) *
                                dbar(lam4, lam4p, theta2, phi2));
            }
      CG_DEBUG("dsig_dcosth") << theta1 << ", " << phi1 << ", " << theta2 << ", " << phi2 << ", " << dsig;
      return dsig;
    };

    cepgen::FunctionIntegrand integrand(4, [&dsig](const std::vector<double>& params) {
      double theta1 = acos(params[0] * 2. - 1.), theta2 = acos(params[2] * 2. - 1.);
      double phi1 = params[1] * 2. * M_PI, phi2 = params[3] * 2. * M_PI;
      return dsig(theta1, phi1, theta2, phi2);
    });
    return 3. * kin.beta * std::pow(2., -13) * std::pow(M_1_PI, -3) / shat * integrator->integrate(integrand);
  };

  std::vector<std::vector<cepgen::utils::Graph1D> > all_graphs;
  for (const auto& shat : shats) {
    auto& graphs_per_shat = all_graphs.emplace_back();
    for (const auto& mode : models) {
      // then fill the plot
      auto ampl = cepgen::amplitudes::HelicityAmplitudesFactory::get().build(mode);
      CG_LOG << "Computing " << ampl->parameters() << ".";
      auto& gr_cth = graphs_per_shat.emplace_back("sm_cth_" + std::to_string(shat), ampl->description().description());
      gr_cth.xAxis().setLabel("cos#theta");
      gr_cth.yAxis().setLabel("d#sigma/dcos#theta (pb)");
      for (const auto x : cepgen::Limits{-1., 1.}.generate(num_points)) {
        CG_LOG << x;
        gr_cth.addPoint(x, dsig_dcosth(*ampl, shat, x));
      }
    }
  }
  if (!plotter.empty()) {
    auto plt = cepgen::DrawerFactory::get().build(plotter);
    cepgen::utils::Drawer::Mode dm;
    if (logy)
      dm |= cepgen::utils::Drawer::Mode::logy;
    if (draw_grid)
      dm |= cepgen::utils::Drawer::Mode::grid;

    size_t i = 0;
    for (const auto& graphs_per_shat : all_graphs) {
      cepgen::utils::DrawableColl dr;
      for (const auto& gr : graphs_per_shat)
        dr.push_back(&gr);
      (void)plt->draw(
          dr, cepgen::utils::format("cth_%ggev", shats.at(i)), cepgen::utils::format("%g GeV", shats.at(i)), dm);
      ++i;
    }
  }

  return 0;
}
