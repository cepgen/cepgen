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

#include <CepGen/Core/Exception.h>
#include <CepGen/Modules/PartonFluxFactory.h>
#include <CepGen/PartonFluxes/KTFlux.h>
#include <CepGen/Physics/PDG.h>
#include <CepGen/Utils/Math.h>

#include <cmath>

#include "CepGenTMDlib/Interface.h"

using namespace cepgen;

class TMDFlux final : public KTFlux {
public:
  explicit TMDFlux(const ParametersList& params)
      : KTFlux(params),
        parton_pdgid_(steer<int>("partonPdgId")),
        factorisation_scale2_(std::pow(steer<double>("factorisationScale"), 2)),
        tmd_(parameters()) {}

  static ParametersDescription description() {
    auto desc = KTFlux::description();
    desc.setDescription("TMDlib kt-dependent flux");
    desc += tmdlib::Interface::description();
    desc.add("factorisationScale", 91.1876)
        .setDescription("factorisation (evolution) scale the TMD is evaluated at (in GeV)");
    desc.addAs<int, pdgid_t>("partonPdgId", PDG::photon)
        .setDescription("parton PDG id (1/2: valence d/u, 4: charm, 5: bottom, 21: gluon, 22: photon)")
        .allow(PDG::down)
        .allow(PDG::up)
        .allow(4)
        .allow(5)
        .allow(PDG::gluon)
        .allow(PDG::photon);
    return desc;
  }

  bool fragmenting() const override { return true; }
  bool mxIntegrated() const override { return true; }    ///< TMDs integrated over remnant states
  bool singleThreaded() const override { return true; }  ///< TMDlib state, process-wide stdout/stderr redirection
  double mass2() const override { return mp2_; }
  spdgid_t partonPdgId() const override { return parton_pdgid_; }

  /// TMD at the steered factorisation scale (as used by the kT-factorised processes)
  double fluxMX2(double x, double kt2, double /*mx2*/) const override { return fluxQ2(x, kt2, factorisation_scale2_); }
  /// TMD at an explicit squared evolution scale
  double fluxQ2(double x, double kt2, double q2) const override {
    if (!x_range_.contains(x, true) || !utils::positive(kt2) || !utils::positive(q2))
      return 0.;
    // output ordering of the TMDlib "uval, dval, sea, charm, bottom, gluon, photon" TMDpdf overload
    double uval{0.}, dval{0.}, sea{0.}, charm{0.}, bottom{0.}, gluon{0.}, photon{0.};
    tmd_.call([&] {
      tmd_.tmd().TMDpdf(x,
                        0.,  // xbar
                        std::sqrt(kt2),
                        std::sqrt(q2),  // evolution scale mu
                        uval,
                        dval,
                        sea,
                        charm,
                        bottom,
                        gluon,
                        photon);
    });
    switch (parton_pdgid_) {
      case PDG::down:
        return dval;
      case PDG::up:
        return uval;
      case 4:
        return charm;
      case 5:
        return bottom;
      case PDG::gluon:
        return gluon;
      case PDG::photon:
        return photon;
      default:
        throw CG_FATAL("TMDFlux:fluxQ2") << "Parton id=" << parton_pdgid_ << " is not handled by this TMD evaluator.";
    }
  }

private:
  const int parton_pdgid_;
  const double factorisation_scale2_;
  const tmdlib::Interface tmd_;
};
REGISTER_KT_FLUX("tmd", 50, TMDFlux);
