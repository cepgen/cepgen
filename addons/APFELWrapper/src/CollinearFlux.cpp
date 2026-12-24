/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2023-2026  Laurent Forthomme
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

#include <APFEL/APFEL.h>
#include <CepGen/Core/Exception.h>
#include <CepGen/Modules/PartonFluxFactory.h>
#include <CepGen/PartonFluxes/CollinearFlux.h>
#include <CepGen/Physics/PDG.h>

#include <cmath>

using namespace std::string_literals;

namespace cepgen::apfel {
  /// Generic partonic level perturbative structure functions built from an external PDFs grid
  class CollinearFlux final : public cepgen::CollinearFlux {
  public:
    /// Build a calculator from its Parameters object
    explicit CollinearFlux(const ParametersList& params)
        : cepgen::CollinearFlux(params),
          parton_pdgid_(steer<pdgid_t>("partonPdgId")),
          q_range_(steer<Limits>("qrange")),
          factorisation_scale_(steer<double>("factorisationScale")) {
      if (!q_range_.contains(factorisation_scale_))
        throw CG_FATAL("apfel:CollinearFlux") << "Factorisation scale (" << factorisation_scale_
                                              << " GeV) is outside the evolution range: " << q_range_ << " GeV.";
      APFEL::SetTheory(steer<std::string>("theory"));
      APFEL::SetPerturbativeOrder(steer<int>("perturbativeOrder"));
      const auto pdfset = steer<std::string>("set");
      if (!pdfset.empty())
        APFEL::SetPDFSet(pdfset);
      APFEL::SetMaxFlavourPDFs(steer<int>("maxFlavourPDFs"));
      APFEL::SetFastEvolution(steer<bool>("fastEvolution"));
      APFEL::InitializeAPFEL();
      APFEL::EvolveAPFEL(q_range_.min(), q_range_.max());
      APFEL::CachePDFsAPFEL(q_range_.min());
      x_min_ = APFEL::xGrid(0);  // APFEL aborts the whole process if evaluated below this value
      CG_INFO("apfel:CollinearFlux") << "Partonic collinear parton flux evaluator successfully built.\n"
                                     << " * APFEL version: " << APFEL::GetVersion() << "\n"
                                     << " * Parton PDG identifier: " << parton_pdgid_
                                     << ", max flavours: " << APFEL::GetMaxFlavourPDFs() << "\n"
                                     << " * Q range: " << q_range_ << " (" << Limits{APFEL::GetMuF0(), APFEL::GetMuF()}
                                     << ") GeV, minimum x: " << x_min_ << "\n"
                                     << " * factorisation scale: " << factorisation_scale_ << " GeV\n"
                                     << " * perturbative order: " << APFEL::GetPerturbativeOrder() << ".";
    }

    static ParametersDescription description() {
      auto desc = cepgen::CollinearFlux::description();
      desc.setDescription("APFEL coll.flux");
      desc.add("set", ""s).setDescription("LHAPDF set to use at the initial scale");
      desc.addAs<pdgid_t>("partonPdgId", PDG::photon).setDescription("parton PDG identifier");
      desc.add("qrange", Limits{1., 100.})
          .setDescription("virtuality range (in GeV) for the PDFs/alphaQCD/alphaQED evolutions");
      desc.add("factorisationScale", 91.1876).setDescription("factorisation scale the PDF is evaluated at (in GeV)");
      desc.add("maxFlavourPDFs", 7)
          .setDescription("maximum number of flavours that the evolution of alphaQCD and alphaQED can reach");
      desc.add("theory", "QUniD"s)
          .allow("QCD", "QCD-only evolution (null photon density)")
          .allow("QUniD", "coupled QCD+QED evolution")
          .setDescription("evolution theory");
      desc.add("perturbativeOrder", 2).setDescription("evolution perturbative order");
      desc.add("fastEvolution", false).setDescription("toggle the fast evolution");
      return desc;
    }

    spdgid_t partonPdgId() const override { return parton_pdgid_; }
    bool fragmenting() const override { return true; }
    double mass2() const override { return mp2_; }
    bool singleThreaded() const override { return true; }  ///< APFEL Fortran core
    double factorisationScale() const override { return factorisation_scale_; }

    double fluxQ2(double x, double q2) const override {
      if (!x_range_.contains(x, true) || x <= x_min_)
        return 0.;
      const auto q = std::sqrt(q2);
      if (!q_range_.contains(q))
        return 0.;
      // gluon has index 0 in APFEL
      return APFEL::xPDFxQ(parton_pdgid_ == static_cast<spdgid_t>(PDG::gluon) ? 0 : parton_pdgid_, x, q);
    }

  private:
    const spdgid_t parton_pdgid_;
    const Limits q_range_;
    const double factorisation_scale_;
    double x_min_{0.};
  };
}  // namespace cepgen::apfel
using CollinearFluxAPFEL = cepgen::apfel::CollinearFlux;
REGISTER_COLLINEAR_FLUX("apfel", CollinearFluxAPFEL);
