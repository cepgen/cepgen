/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2019-2026  Laurent Forthomme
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
#include "CepGen/Modules/CouplingFactory.h"
#include "CepGen/Physics/Constants.h"
#include "CepGen/Physics/Coupling.h"
#include "CepGen/Physics/PDG.h"

using namespace cepgen;

/// Running of \f$\alpha_S\f$ at N\f$^{\[0-3\]}\f$LO in \f$\overline{\rm MS}\f$ scheme, with variable Nf
///
/// \note C++ port of stand-alone Fortran code extracted by G. Watt (with permission) from A. Vogt's QCD-PEGASUS
///   package (hep-ph/0408244). The full state is computed once, at construction, hence the evaluation is thread-safe.
class AlphaSPEGASUS final : public Coupling {
public:
  explicit AlphaSPEGASUS(const ParametersList& params)
      : Coupling(params),
        order_(steer<int>("iord")),
        fr2_(steer<double>("fr2")),
        mu_(steer<double>("mur")),
        alphas_mu_(steer<double>("asmur")),
        mc2_(std::pow(PDG::get().mass(4), 2)),
        mb2_(std::pow(PDG::get().mass(5), 2)),
        mt2_(std::pow(PDG::get().mass(6), 2)) {
    if (order_ < 0 || order_ > 3)
      throw CG_ERROR("AlphaSPEGASUS") << "Evolution order should be between 0 (LO) and 3 (N3LO), got " << order_ << ".";
    if (!(fr2_ > 0. && fr2_ <= 4.001))
      throw CG_ERROR("AlphaSPEGASUS") << "Invalid (muF/muR)^2 ratio for a variable flavour number evolution: " << fr2_
                                      << ". Should be positive, and lower than 4.";
    if (!(mu_ > 0.))
      throw CG_ERROR("AlphaSPEGASUS") << "Invalid reference renormalisation scale: " << mu_ << " GeV.";
    if (mc2_ > mb2_ || mb2_ > mt2_)
      throw CG_ERROR("AlphaSPEGASUS") << "Invalid heavy quarks mass hierarchy: charm: " << std::sqrt(mc2_)
                                      << ", bottom: " << std::sqrt(mb2_) << ", top: " << std::sqrt(mt2_) << " GeV.";
    initialise();
    CG_INFO("AlphaSPEGASUS:init") << "PEGASUS alpha(S) evolution algorithm initialised with parameters:\n\t"
                                  << "order: " << order_ << ", fr2: " << fr2_ << ", " << "mur: " << mu_
                                  << ", asmur: " << alphas_mu_ << "\n\t"
                                  << "quark masses (GeV): charm: " << std::sqrt(mc2_) << ", bottom: " << std::sqrt(mb2_)
                                  << ", top: " << std::sqrt(mt2_) << ".";
  }

  static ParametersDescription description() {
    auto desc = Coupling::description();
    desc.setDescription("PEGASUS alpha(S) evolution algorithm");
    desc.add("iord", 2).setDescription("Evolution order (0: LO, 1: NLO, 2: NNLO, 3: N3LO)");
    desc.add("fr2", 1.).setDescription("squared ratio of the factorisation to the renormalisation scale");
    desc.add("mur", 1.).setDescription("reference renormalisation scale (in GeV)");
    desc.add("asmur", 0.49128).setDescription("alpha(S) value at the reference renormalisation scale");
    return desc;
  }

  double operator()(double q) const override { return evaluate(thresholds_, q); }

private:
  /// Starting point of an evolution at fixed number of flavours
  struct Threshold {
    double muf2{0.};  ///< squared factorisation scale (in GeV^2)
    double as{0.};    ///< \f$a_S=\alpha_S/(4\pi)\f$ value at this scale
  };
  using Thresholds = std::array<Threshold, 4>;  ///< Starting points for 3, 4, 5, and 6 active flavours

  static constexpr int MIN_NF = 3;
  static constexpr int NUM_STEPS = 20;                         ///< Runge-Kutta integration steps multiplicity
  static constexpr double MIN_ALPHAS = 0.02, MAX_ALPHAS = 2.;  ///< Validity range at the input scale

  /// Compute the couplings at all flavour thresholds
  void initialise() {
    if (mu_ * mu_ * fr2_ <= mc2_) {  // the reference scale may directly be used as the evolution input
      if (!(alphas_mu_ >= MIN_ALPHAS && alphas_mu_ <= MAX_ALPHAS))
        throw CG_ERROR("AlphaSPEGASUS") << "Reference alpha(S) value out of range: " << alphas_mu_ << ".";
      thresholds_ = computeThresholds(mu_ * mu_ * fr2_, alphas_mu_);
      return;
    }
    // otherwise, search for the coupling at muF = 1 GeV yielding the reference value once evolved to the input scale
    if (mc2_ < 1.)
      throw CG_ERROR("AlphaSPEGASUS") << "Charm quark mass should be larger than 1 GeV, got " << std::sqrt(mc2_) << ".";
    const auto difference = [this](double alphas) { return evaluate(computeThresholds(1., alphas), mu_) - alphas_mu_; };
    double low = MIN_ALPHAS, high = MAX_ALPHAS;
    const auto diff_low = difference(low), diff_high = difference(high);
    if (!(diff_low <= 0. && diff_high >= 0.))
      throw CG_ERROR("AlphaSPEGASUS") << "Reference value alpha(S)(" << mu_ << " GeV) = " << alphas_mu_
                                      << " cannot be reached. Allowed range: [" << diff_low + alphas_mu_ << ", "
                                      << diff_high + alphas_mu_ << "].";
    while (true) {  // bisection down to the numerical precision
      const auto middle = 0.5 * (low + high);
      if (middle <= low || middle >= high)
        break;
      (difference(middle) < 0. ? low : high) = middle;
    }
    thresholds_ = computeThresholds(1., high);
  }

  /// Evolve the coupling from an initial (3-flavour) scale to the charm, bottom, and top quark thresholds
  Thresholds computeThresholds(double muf2, double alphas) const {
    Thresholds out;
    out[0] = {muf2, alphas / (4. * M_PI)};
    const std::array<double, 3> masses2{mc2_, mb2_, mt2_};
    for (size_t i = 0; i < masses2.size(); ++i) {
      const auto nf = MIN_NF + static_cast<int>(i);
      out[i + 1] = {masses2[i], matchFlavours(evolve(out[i], masses2[i], nf), nf)};
    }
    return out;
  }

  double evaluate(const Thresholds& thresholds, double mur) const {
    const auto muf2 = mur * mur * fr2_;
    size_t i = thresholds.size() - 1;
    while (i > 0 && !(muf2 > thresholds[i].muf2))  // at exactly the threshold, the lower number of flavours is used
      --i;
    return 4. * M_PI * evolve(thresholds[i], muf2, MIN_NF + static_cast<int>(i));
  }

  /// Integrate the evolution equation at a fixed number of massless flavours
  double evolve(const Threshold& from, double muf2, int nf) const {
    const auto log_ratio = std::log(muf2 / from.muf2);
    const auto& [beta0, beta1, beta2, beta3] = beta_[nf - MIN_NF];
    if (order_ == 0)
      return from.as / (1. + beta0 * from.as * log_ratio);
    const auto step = log_ratio / NUM_STEPS;
    const auto delta = [step, b0 = beta0, b1 = beta1, b2 = beta2, b3 = beta3](double as) {
      return -step * as * as * (b0 + as * (b1 + as * (b2 + as * b3)));
    };
    auto as = from.as;
    for (int i = 0; i < NUM_STEPS; ++i) {
      const auto k0 = delta(as), k1 = delta(as + 0.5 * k0), k2 = delta(as + 0.5 * k1), k3 = delta(as + k2);
      as += (k0 + 2. * k1 + 2. * k2 + k3) / 6.;
    }
    return as;
  }

  /// Threshold matching for a \f$n_f\to n_f+1\f$ transition, inverted from Chetyrkin, Kniehl and Steinhauser,
  /// Phys. Rev. Lett. 79 (1997) 2184
  double matchFlavours(double as, int nf) const {
    const auto c30 = 80507. / 432. * constants::ZETA3 + 58933. / 1944. +
                     128. / 3. * constants::ZETA2 * (1. + std::log(2.) / 3.) -
                     nf * 64. / 9. * (constants::ZETA2 + 2479. / 3456.),
               c31 = (8941. - 409. * nf) / 27.;
    const std::array<std::array<double, 4>, 3> coefficients{
        {{0., 2. / 3., 0., 0.}, {14. / 3., 38. / 3., 4. / 9., 0.}, {c30, c31, 511. / 9., 8. / 27.}}};
    const auto log_rh = -std::log(fr2_);  // ln(muR^2/m_H^2)
    auto out = as, as_power = as;
    for (int i = 0; i < order_; ++i) {
      as_power *= as;
      double log_power = 1.;
      for (int j = 0; j <= i + 1; ++j) {
        out += as_power * coefficients[i][j] * log_power;
        log_power *= log_rh;
      }
    }
    return out;
  }

  /// QCD beta function coefficients for a given number of flavours (null beyond the evolution order)
  static std::array<double, 4> betaCoefficients(int nf, int order) {
    std::array<double, 4> out{11. - 2. / 3. * nf,
                              102. - 38. / 3. * nf,
                              1428.50 - 279.611 * nf + 6.01852 * nf * nf,
                              29243.0 - 6946.30 * nf + 405.089 * nf * nf + 1.49931 * nf * nf * nf};
    for (int i = order + 1; i < 4; ++i)
      out[i] = 0.;
    return out;
  }

  const int order_;
  const double fr2_;
  const double mu_;
  const double alphas_mu_;
  const double mc2_, mb2_, mt2_;
  const std::array<std::array<double, 4>, 4> beta_{{betaCoefficients(3, order_),
                                                    betaCoefficients(4, order_),
                                                    betaCoefficients(5, order_),
                                                    betaCoefficients(6, order_)}};
  Thresholds thresholds_;
};
REGISTER_ALPHAS_MODULE("pegasus", AlphaSPEGASUS);
