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
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/Physics/Constants.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Process/FactorisedProcess.h"
#include "CepGen/Utils/RandomGenerator.h"

using namespace cepgen;

/// Two-photon production of para-true muonium, gamma gamma -> (mu+mu-)[n 1S0], J^PC = 0^-+
class PhotonPhoton2TrueMuonium final : public cepgen::proc::FactorisedProcess {
public:
  explicit PhotonPhoton2TrueMuonium(const ParametersList& params)
      : FactorisedProcess(params, spdgids_t{static_cast<spdgid_t>(params.get<ParticleProperties>("state").pdgid)}),
        n_(steer<int>("n")),
        off_shell_(steer<bool>("offShell")) {}

  proc::ProcessPtr clone() const override { return std::make_unique<PhotonPhoton2TrueMuonium>(parameters()); }

  static ParametersDescription description() {
    auto desc = FactorisedProcess::description();
    desc.setDescription("γγ → (μ⁺μ⁻)[n1S0] (para-true muonium)");
    desc.addAs<int, pdgid_t>("state", 99033001)
        .setDescription("bound state id, as in MadGraph sm_onia (must be defined in the PDG library)");
    desc.add("n", 1).setDescription("principal quantum number");
    desc.add("offShell", true).setDescription("photon polarisation and virtuality dependence (kT fluxes only)");
    return desc;
  }

private:
  void prepareFactorisedPhaseSpace() override {
    if (n_ < 1)
      throw CG_FATAL("PhotonPhoton2TrueMuonium") << "Invalid principal quantum number: " << n_ << ".";
    if (partons() != spdgids_t{PDG::photon, PDG::photon})
      throw CG_FATAL("PhotonPhoton2TrueMuonium") << "Only photon-photon fusion is supported, got " << partons() << ".";
    const auto m_mu = PDG::get().mass(PDG::muon);
    const auto m_muonium = PDG::get().mass(central().at(0));
    if (std::fabs(m_muonium / (2. * m_mu) - 1.) > kRelMassTolerance)
      throw CG_FATAL("PhotonPhoton2TrueMuonium")
          << "Bound state mass (" << m_muonium << " GeV) is not compatible with 2*m(mu) = " << 2. * m_mu << " GeV.";
    m2_muonium_ = m_muonium * m_muonium;
    // leading-order width from |psi_n(0)|^2 = (alpha m_mu / 2)^3 / (pi n^3)
    const auto width = 0.5 * std::pow(constants::ALPHA_EM, 5) * m_mu / std::pow(n_, 3);
    // narrow resonance: sigma = 8 pi^2 (2J+1) Gamma/M delta(s-M^2) with J=0 ("2to1" mapper provides 1/mT^2)
    norm_ = 8. * M_PI * M_PI * width / m_muonium;
    kt_polarisation_ = off_shell_ && partonsKtFactorised();
    CG_INFO("PhotonPhoton2TrueMuonium") << "M = " << m_muonium << " GeV, width(gamma gamma) = " << width * 1.e9
                                        << " eV.";
  }
  double computeFactorisedMatrixElement() override {
    if (!kt_polarisation_)
      return norm_;
    const auto q1t2 = q1().pt2(), q2t2 = q2().pt2();
    if (q1t2 <= 0. || q2t2 <= 0.)
      return 0.;
    const auto cross = q1().px() * q2().py() - q1().py() * q2().px();
    const auto form_factor = m2_muonium_ / (m2_muonium_ + q1t2 + q2t2);  // non-relativistic bound state, Q^2 ~ qT^2
    return norm_ * 2. * cross * cross / (q1t2 * q2t2)                    // 0^-+: 2 sin^2(phi1-phi2), averages to 1
           * form_factor * form_factor * (1. + pc(0).pt2() / m2_muonium_);
  }

  static constexpr double kRelMassTolerance = 1.e-2;

  const int n_;
  const bool off_shell_;

  double m2_muonium_{0.};
  double norm_{0.};
  bool kt_polarisation_{false};
};
REGISTER_PROCESS("pptotm", PhotonPhoton2TrueMuonium);
