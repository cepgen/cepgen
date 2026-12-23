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

#include <algorithm>
#include <cmath>
#include <complex>

#include "CepGen/Core/Exception.h"
#include "CepGen/HelicityAmplitudes/HelicityAmplitudes.h"
#include "CepGen/Physics/Constants.h"
#include "CepGen/Physics/PDG.h"

using namespace cepgen;
using namespace cepgen::amplitudes;

/// One-loop scalar integrals with massless external legs, and a single mass running in the loop.
/// All functions take Mandelstam invariant(s), positive when time-like, and a complex squared mass \f$m^2-i\epsilon\f$.
/// \note Translated from SuperChic 5.7.3 (https://superchic.hepforge.org, GPLv3) by L.A. Harland-Lang et al., files
///  src/LbyL/{B0F2M,C01_gen,D0404M,xspenz}.f, themselves adapted from CalcHEP and H. Kuijf's Spence function.
namespace {
  /// \f$1-z\f$, preserving a positive null imaginary part (unlike the real-complex operator) to stay on the same side of
  /// the logarithms and square roots branch cuts
  inline std::complex<double> oneMinus(const std::complex<double>& z) { return std::complex<double>{1., 0.} - z; }

  /// Series expansion of the Spence function, in powers of \f$-\log(1-z)\f$
  std::complex<double> spenceSeries(const std::complex<double>& z) {
    const auto l = -std::log(oneMinus(z)), l2 = l * l;
    std::complex<double> sum = 43867. / 798;
    sum = sum * l2 / 342. - 3617. / 510;
    sum = sum * l2 / 272. + 7. / 6;
    sum = sum * l2 / 210. - 691. / 2730;
    sum = sum * l2 / 156. + 5. / 66;
    sum = sum * l2 / 110. - 1. / 30;
    sum = sum * l2 / 72. + 1. / 42;
    sum = sum * l2 / 42. - 1. / 30;
    sum = sum * l2 / 20. + 1. / 6;
    return l2 * l * sum / 6. - 0.25 * l2 + l;
  }

  /// Complex Spence function (dilogarithm)
  std::complex<double> spence(const std::complex<double>& z) {
    const auto one_minus_z = oneMinus(z);
    if (const auto distance = std::abs(one_minus_z); distance < 1.e-13)
      return constants::ZETA2;
    else if (distance < 0.5)
      return constants::ZETA2 - std::log(one_minus_z) * std::log(z) - spenceSeries(one_minus_z);
    if (std::abs(z) > 1.) {
      const auto log_mz = std::log(-z);
      return -constants::ZETA2 - 0.5 * log_mz * log_mz - spenceSeries(1. / z);
    }
    return spenceSeries(z);
  }

  /// Finite part of the two-point function
  std::complex<double> scalarB0(double q2, const std::complex<double>& m2) {
    const auto ratio = 4. * m2 / q2, beta = std::sqrt(oneMinus(ratio));
    const auto betap1 = beta + 1.;
    return -beta * std::log(betap1 * betap1 / -ratio);
  }

  /// Three-point function, for two massless external legs
  std::complex<double> scalarC0(double q2, const std::complex<double>& m2) {
    const auto x = 0.5 * (1. + std::sqrt(oneMinus(4. * m2 / q2)));
    return -(spence(1. / x) + spence(q2 / m2 * x)) / q2;
  }

  /// Four-point function, for four massless external legs
  std::complex<double> scalarD0(double q2, double p2, const std::complex<double>& m2) {
    const auto a1 = std::sqrt(oneMinus(4. * m2 / q2)), a2 = std::sqrt(oneMinus(4. * m2 / p2));
    const auto a3 = std::sqrt(1. - 4. * m2.real() * (q2 + p2) / q2 / p2);  // always real for physical invariants
    const auto l3 = 4. * m2 * (q2 + p2) / q2 / p2 / (1. + a3);
    const auto a2a3 = 4. * m2 / q2 / (a2 + a3), a1a3 = 4. * m2 / p2 / (a1 + a3);
    const auto channel = [&a3, &l3](const std::complex<double>& a, const std::complex<double>& aa3) {
      const auto ratio = aa3 / (1. + a3), log_ratio = std::log(ratio);
      return spence((1. + a3) / (a + a3)) - spence(l3 / aa3) - spence(-ratio) - 0.5 * log_ratio * log_ratio -
             constants::ZETA2 - spence(-l3 / (a + a3));
    };
    auto sum = channel(a1, a1a3) + channel(a2, a2a3);
    if (-a1.imag() >= 0.)
      sum += std::complex<double>{0., 2. * M_PI} * std::log(1. + 1. / a3);
    const auto d0 = -2. / q2 / p2 / a3 * sum;
    if (q2 * p2 >= 0. || 4. * m2.real() >= q2)  // no absorptive part
      return d0.real();
    return d0;
  }
}  // namespace

/// \f$\gamma\gamma\to\gamma\gamma\f$ in the standard model, at one loop (charged fermions and W boson loops).
class LightByLightAmplitudes final : public HelicityAmplitudes {
public:
  explicit LightByLightAmplitudes(const ParametersList& params)
      : HelicityAmplitudes(params),
        low_energy_threshold_(steer<double>("lowEnergyThreshold")),
        min_angle_(steer<double>("minAngle")),
        min_beam_region_(steer<double>("minBeamRegion")) {
    for (const auto& id : steer<std::vector<int> >("fermions")) {
      const auto& prop = PDG::get()(id);
      if (!prop.fermion() || prop.integerCharge() == 0 || prop.mass <= 0.)
        throw CG_FATAL("LightByLightAmplitudes")
            << "Only massive, charged fermions may be used in the loop. Received: " << prop << ".";
      loops_.emplace_back(Loop{prop.mass * prop.mass,
                               std::pow(prop.integerCharge() / 3., 4) * std::max(prop.colours, 1),
                               0.5,
                               0.,
                               11. / 360});
    }
    if (steer<bool>("wLoop"))
      loops_.emplace_back(Loop{std::pow(PDG::get().mass(PDG::W), 2), -1.5, 4. / 3, 2. / 3, -7. / 30});
    if (loops_.empty())
      throw CG_FATAL("LightByLightAmplitudes") << "At least one particle must be enabled in the loop.";
  }

  static ParametersDescription description() {
    auto desc = HelicityAmplitudes::description();
    desc.setDescription("Standard model light-by-light (γγ → γγ)");
    desc.add("fermions", std::vector{11, 13, 15, 1, 2, 3, 4, 5, 6}).setDescription("PDG ids of fermions in the loop");
    desc.add("wLoop", true).setDescription("also account for the W boson loop?");
    desc.add("lowEnergyThreshold", 1.e-2)
        .setDescription("shat (in units of m^2) under which low-energy behaviour is turned in");
    desc.add("minAngle", 1.e-7).setDescription("minimal 1-|cos(theta)| value probed");
    desc.add("minBeamRegion", 5.e-4).setDescription("that (in units of s) below which helicity is conserved");
    return desc;
  }

  bool hasAAAA() const override { return true; }

  std::complex<double> amplitude(const Kinematics& kin, const HelicityState& hel) const override {
    if (std::any_of(hel.begin(), hel.end(), [](short lambda) { return std::abs(lambda) != 1; }))
      return 0.;  // no longitudinal photon
    evaluate(kin);
    // parity, time reversal, and Bose symmetries: only five independent combinations
    const bool same_in = hel[0] == hel[1], same_out = hel[2] == hel[3];
    if (same_in != same_out)
      return cache_.single_flip;
    if (same_in)
      return hel[0] == hel[2] ? cache_.pppp : cache_.ppmm;
    return hel[0] == hel[2] ? cache_.pmpm : cache_.pmmp;
  }

private:
  /// Properties of one particle species running in the loop
  struct Loop {
    double mass2;       ///< squared mass [GeV^2]
    double weight;      ///< \f$N_cQ^4\f$ for fermions, or relative weight to fermions
    double c, d;        ///< spin-dependent coefficients of the scalar integrals
    double low_energy;  ///< coefficient of \f$\hat s^2/m^4\f$ in \f${\cal M}_{++++}\f$ for \f$\hat s\ll m^2\f$
  };
  /// Independent helicity amplitudes, for one kinematics
  struct Amplitudes {
    double s_hat{-1.}, cos_theta{0.};
    std::complex<double> pppp, single_flip, ppmm, pmpm, pmmp;
  };

  /// \f${\cal M}_{++++}(s;t,u)\f$ for one loop, also used for its crossed channels
  static std::complex<double> nonFlip(const Loop& loop,
                                      double s,
                                      double t,
                                      double u,
                                      const std::complex<double>& b_t,
                                      const std::complex<double>& b_u,
                                      const std::complex<double>& c_t,
                                      const std::complex<double>& c_u,
                                      const std::complex<double>& d_sum,
                                      const std::complex<double>& d_tu) {
    const auto rm = loop.mass2 / s, tu = t * u / (s * s);
    return -1. + (u - t) / s * (b_u - b_t) + (4. * rm + 2. * (tu - loop.c)) * (u * c_u + t * c_t) -
           s * s * (2. * rm * (rm - loop.c) + loop.d) * d_sum - t * u * (4. * rm + tu - loop.c) * d_tu;
  }
  /// (Re-)compute all amplitudes if the kinematics changed since last call
  void evaluate(const Kinematics& kin) const {
    if (kin.shat == cache_.s_hat && kin.cos_theta == cache_.cos_theta)
      return;
    cache_ = Amplitudes{};
    cache_.s_hat = kin.shat;
    cache_.cos_theta = kin.cos_theta;
    // stay away from the exactly forward/backward region, where large numerical cancellations occur
    const auto cos_theta = std::clamp(kin.cos_theta, -1. + min_angle_, 1. - min_angle_);
    const auto s = kin.shat;
    const auto t = -0.5 * s * (1. - cos_theta);
    const auto u = -0.5 * s * (1. + cos_theta);
    for (const auto& loop : loops_) {
      const auto m2 = loop.mass2;
      if (s < low_energy_threshold_ * m2) {  // Euler-Heisenberg limit (avoid large cancellations)
        const auto norm = loop.weight / (m2 * m2);
        cache_.pppp += norm * loop.low_energy * s * s;
        cache_.pmpm += norm * loop.low_energy * u * u;
        cache_.pmmp += norm * loop.low_energy * t * t;
        cache_.ppmm -= norm * (s * s + t * t + u * u) / 120.;
        continue;
      }
      const std::complex<double> cm2(m2, -kEpsilon);  // m^2-i*eps
      const auto b_s = scalarB0(s, cm2), b_t = scalarB0(t, cm2), b_u = scalarB0(u, cm2);
      const auto c_s = scalarC0(s, cm2), c_t = scalarC0(t, cm2), c_u = scalarC0(u, cm2);
      const auto d_st = scalarD0(s, t, cm2), d_su = scalarD0(s, u, cm2), d_tu = scalarD0(u, t, cm2);
      const auto d_sum = d_st + d_su + d_tu;
      cache_.pppp += loop.weight * nonFlip(loop, s, t, u, b_t, b_u, c_t, c_u, d_sum, d_tu);
      cache_.pmpm += loop.weight * nonFlip(loop, u, t, s, b_t, b_s, c_t, c_s, d_sum, d_st);  // s <-> u crossing
      cache_.pmmp += loop.weight * nonFlip(loop, t, s, u, b_s, b_u, c_s, c_u, d_sum, d_su);  // s <-> t crossing
      cache_.ppmm += loop.weight * (1. - 2. * m2 * m2 * d_sum);
      cache_.single_flip +=
          loop.weight *
          (1. - m2 * (s * s + t * t + u * u) * (c_s / (t * u) + c_t / (s * u) + c_u / (s * t)) -
           m2 * ((2. * m2 + s * t / u) * d_st + (2. * m2 + s * u / t) * d_su + (2. * m2 + t * u / s) * d_tu));
    }
    // |J_z|=2 -> -2 transitions are suppressed as (1-|cos(theta)|)^2, and only numerical noise is left close to the beam
    if (-t < min_beam_region_ * s)
      cache_.pmmp = 0.;
    if (-u < min_beam_region_ * s)
      cache_.pmpm = 0.;
    const auto prefactor = 8. * constants::ALPHA_EM * constants::ALPHA_EM;
    for (auto* amp : {&cache_.pppp, &cache_.single_flip, &cache_.ppmm, &cache_.pmpm, &cache_.pmmp})
      *amp *= prefactor;
  }

  static constexpr double kEpsilon = 1.e-30;

  const double low_energy_threshold_;  ///< \f$\hat s/m^2\f$ below which the low-energy limit is used
  const double min_angle_;             ///< minimal \f$1-|\cos\theta|\f$ value probed
  const double min_beam_region_;       ///< \f$|\hat t|/\hat s\f$ below which helicity is conserved

  std::vector<Loop> loops_;
  mutable Amplitudes cache_;  ///< latest kinematics evaluated (one amplitudes object is built for each process clone)
};
REGISTER_HELICITY_AMPLITUDES("lightByLight", LightByLightAmplitudes);
