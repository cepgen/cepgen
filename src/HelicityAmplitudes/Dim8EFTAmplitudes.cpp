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

#include <array>
#include <cmath>

#include "CepGen/Core/Exception.h"
#include "CepGen/HelicityAmplitudes/FormFactor.h"
#include "CepGen/HelicityAmplitudes/HelicityAmplitudes.h"
#include "CepGen/Physics/Momentum.h"
#include "CepGen/Utils/Algebra.h"

using namespace cepgen;
using namespace cepgen::amplitudes;
using namespace std::complex_literals;

/// \f$\gamma\gamma\to\gamma Z\f$ through the dimension-8 operators
/// \f$\mathcal{L}=\zeta F^{\mu\nu}F_{\mu\nu}F^{\rho\sigma}Z_{\rho\sigma}+\tilde\zeta F^{\mu\nu}\tilde F_{\mu\nu}F^{\rho\sigma}\tilde Z_{\rho\sigma}\f$
/// \cite Baldenegro:2017aqt
/// \note The first outgoing particle is the (massless) photon, the second is the Z boson.
class Dim8AAAZModel final : public HelicityAmplitudes {
public:
  explicit Dim8AAAZModel(const ParametersList& params)
      : HelicityAmplitudes(params),
        zeta_(steer<double>("zeta")),
        zeta_tilde_(steer<double>("zetaTilde")),
        form_factor_(FormFactor::build(steer<ParametersList>("formFactor"))) {}

  static ParametersDescription description() {
    auto desc = HelicityAmplitudes::description();
    desc.setDescription("dimension-8 AQGC (AAAZ vertex)");
    desc.add("zeta", 0.).setDescription("zeta anomalous coupling, in GeV^-4 (F F F Z operator)");
    desc.add("zetaTilde", 0.).setDescription("zeta-tilde anomalous coupling, in GeV^-4 (F F~ F Z~ operator)");
    desc.add("formFactor", FormFactor::description().setName("none"))
        .setDescription("two-parton squared mass form factor of the anomalous couplings");
    return desc;
  }
  bool hasAAAZ() const override { return true; }

  std::complex<double> amplitude(const Kinematics& kin, const HelicityState& hel) const override {
    if (hel[0] == 0 || hel[1] == 0)  // on-shell incoming photons are transverse
      return 0.;
    const auto ex = Momentum::fromPxPyPzE(1., 0., 0., 0.), ey = Momentum::fromPxPyPzE(0., 1., 0., 0.);
    return evaluate(kin, circular(ex, ey, hel[0]), circular(ex, -ey, hel[1]), hel[2], hel[3]);
  }
  std::complex<double> amplitudeLinearPolarisations(const Kinematics& kin,
                                                    short lam3,
                                                    short lam4,
                                                    const std::complex<double>& e1,
                                                    const std::complex<double>& e2) const override {
    // photons linearly polarised along the transverse directions given by the unit numbers e1, e2
    return evaluate(kin,
                    ComplexVector<4>{0., e1.real(), -e1.imag(), 0.},
                    ComplexVector<4>{0., e2.real(), -e2.imag(), 0.},
                    lam3,
                    lam4);
  }

private:
  /// Amplitude for explicit polarisation vectors of the two incoming photons
  std::complex<double> evaluate(const Kinematics& kin,
                                const ComplexVector<4>& eps_pho1,
                                const ComplexVector<4>& eps_pho2,
                                short lam3,
                                short lam4) const {
    if (lam3 == 0 || (lam4 == 0 && kin.mX22() == 0.))  // no longitudinal state for massless photon
      return 0.;
    const auto m3 = std::sqrt(kin.mX12()), m4 = std::sqrt(kin.mX22());
    const auto sqrt_shat = std::sqrt(kin.shat), k = 0.5 * sqrt_shat, p = k * kin.beta;
    const auto n = Momentum::fromPxPyPzE(kin.sin_theta, 0., kin.cos_theta, 0.),
               theta_dir = Momentum::fromPxPyPzE(kin.cos_theta, 0., -kin.sin_theta, 0.),
               ey = Momentum::fromPxPyPzE(0., 1., 0., 0.);
    // build the kinematics of the system: start with incoming photons (in CM)
    const auto k1 = Momentum::fromPxPyPzE(0., 0., k, k), k2 = Momentum::fromPxPyPzE(0., 0., -k, k);
    // proceed with the central system kinematics
    const auto e3 = std::hypot(p, m3), e4 = std::hypot(p, m4);
    const auto k3 = (n * p).setEnergy(e3), k4 = (n * (-p)).setEnergy(e4);
    // a bit of magic with the tensor indices...
    const auto eps3 = circular(theta_dir, ey, lam3).conjugate();
    const auto norm_lam4 = (-e4 / m4) * n;
    const auto eps4 = (lam4 == 0) ? ComplexVector<4>{p / m4, norm_lam4.px(), norm_lam4.py(), norm_lam4.pz()}
                                  : circular(theta_dir, Momentum::fromPxPyPzE(0., -1., 0., 0.), lam4).conjugate();
    const auto f_gamma = std::array{fieldStrength(k1, eps_pho1), fieldStrength(k2, eps_pho2), fieldStrength(k3, eps3)};
    const auto f_gamma_dual = std::array{f_gamma.at(0).dual(), f_gamma.at(1).dual(), f_gamma.at(2).dual()};
    const auto f_z = fieldStrength(k4, eps4), f_z_dual = f_z.dual();
    std::complex<double> ampl = 0.;  // sum over all assignments of the three photons to the operators field slots
    for (const auto& [a, b, c] : kPhotonPermutations)
      ampl += zeta_ /* */ * f_gamma.at(a).contract(f_gamma /**/.at(b)) * f_gamma.at(c).contract(f_z /**/) +
              zeta_tilde_ * f_gamma.at(a).contract(f_gamma_dual.at(b)) * f_gamma.at(c).contract(f_z_dual);
    return (*form_factor_)(kin.shat) * ampl;
  }

  static constexpr std::array<std::array<size_t, 3>, 6> kPhotonPermutations = {
      {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}}};

  const double zeta_;
  const double zeta_tilde_;
  const std::unique_ptr<FormFactor> form_factor_;
};
REGISTER_HELICITY_AMPLITUDES("dim8EFTaz", Dim8AAAZModel);
