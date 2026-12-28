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

#include "CepGen/Core/Exception.h"
#include "CepGen/Utils/ResonanceModel.h"

namespace cepgen {
  ResonanceModel::ResonanceModel(const ParametersList& params) : NamedModule(params), mass_(steer<double>("mass")) {
    if (mass_ <= 0.)
      throw CG_ERROR("ResonanceModel") << "The resonance mass must be positive (got " << mass_ << " GeV).";
  }

  ParametersDescription ResonanceModel::description() {
    auto desc = ParametersDescription();
    desc.setDescription("Generic resonance modelling");
    desc.add("mass", -1.).setDescription("nominal mass, in GeV (if negative, set by the consumer of this model)");
    return desc;
  }

  void ResonanceModel::initialise(const Limits& window, size_t num_bins) {
    if (!window.valid() || num_bins < 16)
      throw CG_ERROR("ResonanceModel:initialise") << "Invalid sampling window " << window << " or table size.";
    window_ = window;
    dm_ = window_.range() / num_bins;
    cdf_.assign(num_bins + 1, 0.);
    for (size_t i = 0; i < num_bins; ++i) {  // Simpson integral over each cell
      const auto lo = window_.min() + i * dm_;
      cdf_[i + 1] = cdf_[i] + dm_ / 6. * (pdf(lo) + 4. * pdf(lo + 0.5 * dm_) + pdf(lo + dm_));
    }
    fraction_ = cdf_.back();
    if (fraction_ <= 0.)
      throw CG_ERROR("ResonanceModel:initialise") << "The lineshape has no support in the window " << window_ << ".";
    for (auto& c : cdf_)
      c /= fraction_;
    cdf_.back() = 1.;
  }

  std::pair<double, double> ResonanceModel::sample(double u) const {
    if (cdf_.empty())
      throw CG_FATAL("ResonanceModel:sample") << "The model was not initialised over a mass window.";
    u = std::clamp(u, 0., 1.);
    const auto it = std::upper_bound(cdf_.begin(), cdf_.end(), u);
    const size_t i = std::min<size_t>(std::max<ptrdiff_t>(it - cdf_.begin() - 1, 0), cdf_.size() - 2);
    if (const auto dcdf = cdf_[i + 1] - cdf_[i]; dcdf > 0.) {
      const auto m = window_.min() + (i + (u - cdf_[i]) / dcdf) * dm_;
      return {m, pdf(m) * dm_ / dcdf};
    }
    return {window_.min() + (i + 0.5) * dm_, 0.};
  }

  /// Relativistic Breit-Wigner with constant width, defined in s=m^2 and expressed as a density in m
  ///   rho(s) = (1/pi) M Gamma / [(s-M^2)^2 + M^2 Gamma^2],   p(m) = 2 m rho(m^2)
  class BreitWignerModel final : public ResonanceModel {
  public:
    explicit BreitWignerModel(const ParametersList& params) : ResonanceModel(params), width_(steer<double>("width")) {
      if (width_ <= 0.)
        throw CG_ERROR("BreitWignerModel") << "The width must be positive (got " << width_ << " GeV).";
    }
    static ParametersDescription description() {
      auto desc = ResonanceModel::description();
      desc.setDescription("Relativistic Breit-Wigner, constant width");
      desc.add("width", -1.).setDescription("total width, in GeV (if negative, set by the consumer of this model)");
      return desc;
    }
    double pdf(double m) const override {
      const auto mg = mass_ * width_, d = m * m - mass_ * mass_;
      return prefactor_ * m * mg / (d * d + mg * mg);
    }
    double scale() const override { return width_; }

  private:
    static constexpr double prefactor_ = 2. / M_PI;
    const double width_;
  };

  /// Gaussian of mean M and width sigma
  class GaussianModel final : public ResonanceModel {
  public:
    explicit GaussianModel(const ParametersList& params) : ResonanceModel(params), sigma_(steer<double>("sigma")) {
      if (sigma_ <= 0.)
        throw CG_ERROR("GaussianModel") << "sigma must be positive.";
    }
    static ParametersDescription description() {
      auto desc = ResonanceModel::description();
      desc.setDescription("Gaussian resonance");
      desc.add("sigma", 10.).setDescription("core width, in GeV");
      return desc;
    }
    double pdf(double m) const override {
      const auto x = (m - mass_) / sigma_;
      return prefactor_ * std::exp(-0.5 * x * x) / sigma_;
    }
    double scale() const override { return sigma_; }

  private:
    static constexpr double prefactor_ = 0.5 * M_2_SQRTPI * M_SQRT1_2;  // 1/sqrt(2*pi)
    const double sigma_;
  };

  /// Double-sided Crystal Ball: Gaussian core flanked by power-law tails (x=(m-mu)/sigma)
  ///   core:       exp(-x^2/2)                       for -alphaL < x < alphaR
  ///   low tail:   AL (BL - x)^-nL,  AL=(nL/alphaL)^nL exp(-alphaL^2/2),  BL=nL/alphaL-alphaL    for x <= -alphaL
  ///   high tail:  AR (BR + x)^-nR,  (same with R)                                               for x >=  alphaR
  /// The classic Crystal Ball (radiative tail on the low side only) is alphaR=+inf.
  class CrystalBallModel : public ResonanceModel {
  public:
    explicit CrystalBallModel(const ParametersList& params)
        : ResonanceModel(params),
          sigma_(steer<double>("sigma")),
          alpha_l_(steer<double>("alpha")),
          n_l_(steer<double>("n")) {
      if (sigma_ <= 0. || alpha_l_ <= 0.)
        throw CG_ERROR("CrystalBallModel") << "sigma and alpha must be positive.";
      if (n_l_ <= 1.)
        throw CG_ERROR("CrystalBallModel") << "tail exponent n must be > 1 for a normalisable pdf.";
      a_l_ = std::pow(n_l_ / alpha_l_, n_l_) * std::exp(-0.5 * alpha_l_ * alpha_l_);
      b_l_ = n_l_ / alpha_l_ - alpha_l_;
      const auto tail_l = n_l_ / (alpha_l_ * (n_l_ - 1.)) * std::exp(-0.5 * alpha_l_ * alpha_l_);
      // Gaussian core from -alpha to +infinity (no high-side tail)
      const auto core = std::sqrt(M_PI / 2.) * (std::erf(alpha_l_ / M_SQRT2) + 1.);
      norm_ = 1. / (sigma_ * (tail_l + core));
    }
    static ParametersDescription description() {
      auto desc = ResonanceModel::description();
      desc.setDescription("Gaussian core + low-side power-law tail");
      desc.add("sigma", 10.).setDescription("core width, in GeV");
      desc.add("alpha", 1.5).setDescription("low-side tail transition point, in units of sigma");
      desc.add("n", 3.).setDescription("low-side tail exponent (> 1)");
      return desc;
    }
    double pdf(double m) const override {
      const auto x = (m - mass_) / sigma_;
      if (x < -alpha_l_)
        return norm_ * a_l_ * std::pow(b_l_ - x, -n_l_);
      return norm_ * std::exp(-0.5 * x * x);
    }
    double scale() const override { return sigma_; }

  protected:
    const double sigma_;
    const double alpha_l_;
    const double n_l_;
    double a_l_{0.};
    double b_l_{0.};
    double norm_{1.};
  };

  /// Double-sided Crystal Ball: Gaussian core flanked by power-law tails (x=(m-mu)/sigma)
  ///   core:       exp(-x^2/2)                       for -alphaL < x < alphaR
  ///   low tail:   AL (BL - x)^-nL,  AL=(nL/alphaL)^nL exp(-alphaL^2/2),  BL=nL/alphaL-alphaL    for x <= -alphaL
  ///   high tail:  AR (BR + x)^-nR,  (same with R)                                               for x >=  alphaR
  class DoubleCrystalBallModel final : public CrystalBallModel {
  public:
    explicit DoubleCrystalBallModel(const ParametersList& params)
        : CrystalBallModel(params), alpha_r_(steer<double>("alphaR")), n_r_(steer<double>("nR")) {
      if (alpha_r_ <= 0.)
        throw CG_ERROR("DoubleCrystalBallModel") << "alpha_r must be positive.";
      if (n_r_ <= 1.)
        throw CG_ERROR("DoubleCrystalBallModel") << "tail exponent n_r must be > 1 for a normalisable pdf.";
      a_r_ = std::pow(n_r_ / alpha_r_, n_r_) * std::exp(-0.5 * alpha_r_ * alpha_r_);
      b_r_ = n_r_ / alpha_r_ - alpha_r_;
      const auto tail_l = n_l_ / (alpha_l_ * (n_l_ - 1.)) * std::exp(-0.5 * alpha_l_ * alpha_l_),
                 tail_r = n_r_ / (alpha_r_ * (n_r_ - 1.)) * std::exp(-0.5 * alpha_r_ * alpha_r_);
      const auto core = std::sqrt(M_PI / 2.) * (std::erf(alpha_l_ / M_SQRT2) + std::erf(alpha_r_ / M_SQRT2));
      norm_ = 1. / (sigma_ * (tail_l + core + tail_r));
    }
    static ParametersDescription description() {
      auto desc = CrystalBallModel::description();
      desc.setDescription("Crystal ball with high-side tail");
      desc.add("alphaR", 1.5).setDescription("high-side tail transition point, in units of sigma");
      desc.add("nR", 3.).setDescription("high-side tail exponent (> 1)");
      return desc;
    }
    double pdf(double m) const override {
      const auto x = (m - mass_) / sigma_;
      if (x < -alpha_l_)
        return norm_ * a_l_ * std::pow(b_l_ - x, -n_l_);
      if (x > alpha_r_)
        return norm_ * a_r_ * std::pow(b_r_ + x, -n_r_);
      return norm_ * std::exp(-0.5 * x * x);
    }

  private:
    const double alpha_r_;
    const double n_r_;
    double a_r_{0.};
    double b_r_{0.};
  };
}  // namespace cepgen
REGISTER_RESONANCE_MODEL("breitWigner", BreitWignerModel);
REGISTER_RESONANCE_MODEL("gaussian", GaussianModel);
REGISTER_RESONANCE_MODEL("crystalBall", CrystalBallModel);
REGISTER_RESONANCE_MODEL("doubleCrystalBall", DoubleCrystalBallModel);
