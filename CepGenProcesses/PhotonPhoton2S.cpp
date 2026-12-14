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

#include <cmath>

#include "CepGen/Core/Exception.h"
#include "CepGen/Event/Event.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Process/FactorisedProcess.h"
#include "CepGen/Utils/Math.h"
#include "CepGen/Utils/RandomGenerator.h"

using namespace cepgen;
using namespace std::string_literals;

/// Two-photon production of a single neutral (pseudo)scalar resonance, \f$\gamma\gamma\rightarrow S\f$
class PhotonPhoton2S final : public proc::FactorisedProcess {
public:
  explicit PhotonPhoton2S(const ParametersList& params)
      : FactorisedProcess(params, {static_cast<spdgid_t>(params.get<ParticleProperties>("resonance").pdgid)}),
        method_(steerAs<int, Mode>("method")),
        cp_odd_(steer<bool>("cpOdd")),
        running_width_(steer<bool>("runningPartialWidth")) {}

  proc::ProcessPtr clone() const override { return std::make_unique<PhotonPhoton2S>(parameters()); }

  static ParametersDescription description() {
    auto desc = FactorisedProcess::description();
    desc.setDescription("γγ → S (single neutral (pseudo)scalar, e.g. Higgs boson)");
    desc.addAs<int, pdgid_t>("resonance", PDG::higgs)
        .setDescription("neutral spin-0 resonance produced (must be defined in the PDG library)");
    desc.add("partialWidth", 9.28e-6)
        .setDescription(
            "partial width Γ(S → γγ), in GeV (default: SM Higgs, LHCHXSWG YR4 at mH=125.09 GeV); "
            "if negative, computed from 'branchingRatio' and the PDG total width");
    desc.add("branchingRatio", 2.27e-3).setDescription("BR(S → γγ), used only if 'partialWidth' is negative");
    desc.add("cpOdd", false).setDescription("CP-odd (pseudoscalar) coupling to the photons?");
    desc.add("runningPartialWidth", true)
        .setDescription("scale the γγ partial width as (m/M)^3 away from the pole (effective dimension-5 coupling)?");
    desc.addAs<int, Mode>("method", Mode::offShell)
        .setDescription("Matrix element computation method")
        .allow(0, "on-shell (unpolarised photons)")
        .allow(1, "off-shell (photons polarised along their kT; falls back to on-shell for collinear photons)");
    return desc;
  }

private:
  void prepareFactorisedPhaseSpace() override {
    const auto& res = PDG::get()(central().at(0));
    if (res.integerCharge() != 0)
      throw CG_FATAL("PhotonPhoton2S:prepare") << "The resonance must be neutral: " << res << ".";
    if (res.hasSpin() && res.spin != 0.)
      throw CG_FATAL("PhotonPhoton2S:prepare") << "The resonance must be a spin-0 particle: " << res << ".";
    if (mass_ = res.mass; mass_ <= 0.)
      throw CG_FATAL("PhotonPhoton2S:prepare") << "The resonance must be massive: " << res << ".";
    if (partons() != std::vector{static_cast<spdgid_t>(PDG::photon), static_cast<spdgid_t>(PDG::photon)})
      throw CG_FATAL("PhotonPhoton2S:prepare")
          << "Only photon-photon fusion is supported (incoming partons: " << partons() << ").";
    if (gamma_gg_ = steer<double>("partialWidth"); gamma_gg_ < 0.) {
      if (res.width <= 0.)
        throw CG_FATAL("PhotonPhoton2S:prepare")
            << "No partial width given, and the resonance total width is not defined: " << res << ".";
      gamma_gg_ = steer<double>("branchingRatio") * res.width;
    }
    if (gamma_gg_ <= 0.)
      throw CG_FATAL("PhotonPhoton2S:prepare") << "Invalid γγ partial width: " << gamma_gg_ << " GeV.";
    polarised_ = method_ == Mode::offShell && partonsKtFactorised();
    if (method_ == Mode::offShell && !polarised_)
      CG_INFO("PhotonPhoton2S:prepare") << "Collinear incoming photons: using the unpolarised (on-shell) matrix "
                                        << "element.";
    CG_INFO("PhotonPhoton2S:prepare") << "γγ → " << res.name << " (m=" << mass_ << " GeV, "
                                      << (cp_odd_ ? "CP-odd" : "CP-even") << " coupling), Γ(γγ)=" << gamma_gg_ * 1.e6
                                      << " keV, " << (polarised_ ? "kT-polarised" : "unpolarised") << " photons.";
  }

  double computeFactorisedMatrixElement() override {
    const auto s_hat = shat();
    if (!utils::positive(s_hat))
      return 0.;
    // pi |M|^2 / s-hat, with |M|^2 = 8 pi Gamma_gg(m) m^2 / M averaged over the photon polarisations, and
    // Gamma_gg(m) = Gamma_gg (m/M)^3 if running, Gamma_gg otherwise
    const auto me = 8. * M_PI * M_PI * gamma_gg_ * (running_width_ ? s_hat / (mass_ * mass_ * mass_) : mass_ / s_hat);
    if (!polarised_)
      return me;
    // photons linearly polarised along their transverse momenta: (e1.e2)^2 (CP-even) or (e1 x e2)^2 (CP-odd),
    // normalised to unpolarised average 1/2
    if (const auto q1t = q1().pt(), q2t = q2().pt(); q1t > 0. && q2t > 0.) {
      const auto cos_dphi = (q1().px() * q2().px() + q1().py() * q2().py()) / (q1t * q2t);
      const auto cos2_dphi = std::min(1., cos_dphi * cos_dphi);
      return 2. * me * (cp_odd_ ? 1. - cos2_dphi : cos2_dphi);
    }
    return me;
  }

  enum class Mode { onShell = 0, offShell = 1 };
  const Mode method_;
  const bool cp_odd_;
  const bool running_width_;
  bool polarised_{false};
  double mass_{0.};      ///< Nominal resonance mass, in GeV
  double gamma_gg_{0.};  ///< Partial width to two photons, in GeV
};
REGISTER_PROCESS("pptos", PhotonPhoton2S);
