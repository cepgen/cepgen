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

#include <tmdlib/TMDlib.h>

#include <cmath>

#include "CepGen/Core/Exception.h"
#include "CepGen/Modules/PartonFluxFactory.h"
#include "CepGen/PartonFluxes/KTFlux.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/Math.h"
#include "CepGen/Utils/StreamCollector.h"

using namespace cepgen;
using namespace std::string_literals;

class TMDFlux final : public KTFlux {
public:
  explicit TMDFlux(const ParametersList& params)
      : KTFlux(params), parton_pdgid_(steer<int>("partonPdgId")), quiet_(steer<bool>("quiet")) {
    switch (parton_pdgid_) {  // fail early on unsupported partons
      case PDG::down:
      case PDG::up:
      case 4:  // charm
      case 5:  // bottom
      case PDG::gluon:
      case PDG::photon:
        break;
      default:
        throw CG_FATAL("TMDFlux") << "Parton id=" << parton_pdgid_ << " is not handled by this TMD evaluator.";
    }
    const auto set = steer<std::string>("set");
    if (set.empty())
      throw CG_FATAL("TMDFlux") << "Failed to retrieve a set name.";
    tmd_.setVerbosity(steer<int>("verbosity"));
    const auto init = [this, &set] {
      if (const auto replica = steer<int>("replica"); replica >= 0)
        tmd_.TMDinit(set, replica);
      else
        tmd_.TMDinit(set);
    };
    if (quiet_) {
      std::string buf;
      utils::StreamCollector sc(buf);
      init();
    } else
      init();
  }

  static ParametersDescription description() {
    auto desc = KTFlux::description();
    desc.setDescription("TMDlib kt-dependent flux");
    desc.add("set", "PB-NLO+QED-HERAI+II-set2"s).setDescription("dataset name");
    desc.add("verbosity", 99).setDescription("TMDlib evaluator verbosity");
    desc.add("replica", -1).setDescription("dataset replica");
    desc.add("quiet", true)
        .setDescription("silence the TMDlib output (redirects the process-wide stdout/stderr at each call)");
    desc.addAs<int, pdgid_t>("partonPdgId", PDG::photon)
        .setDescription("parton PDG id (1/2: valence d/u, 4: charm, 5: bottom, 21: gluon, 22: photon)");
    return desc;
  }

  bool fragmenting() const override { return true; }
  bool mxIntegrated() const override { return true; }    ///< TMDs integrated over remnant states
  bool singleThreaded() const override { return true; }  ///< TMDlib holds internal state
  double mass2() const override { return mp2_; }
  spdgid_t partonPdgId() const override { return parton_pdgid_; }

  double fluxQ2(double x, double kt2, double q2) const override {
    if (!x_range_.contains(x, true) || !utils::positive(kt2) || !utils::positive(q2))
      return 0.;
    // output ordering of the TMDlib "uval, dval, sea, charm, bottom, gluon, photon" TMDpdf overload
    double uval{0.}, dval{0.}, sea{0.}, charm{0.}, bottom{0.}, gluon{0.}, photon{0.};
    const auto evaluate = [&] {
      tmd_.TMDpdf(x,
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
    };
    if (quiet_) {
      std::string buf;
      utils::StreamCollector sc(buf);
      evaluate();
    } else
      evaluate();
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
        return 0.;  // unreachable: parton id validated at construction
    }
  }

private:
  mutable TMDlib::TMD tmd_;
  const int parton_pdgid_;
  const bool quiet_;
};
REGISTER_KT_FLUX("tmd", 50, TMDFlux);
