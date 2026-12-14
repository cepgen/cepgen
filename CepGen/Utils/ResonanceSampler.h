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

#ifndef CepGen_Utils_ResonanceSampler_h
#define CepGen_Utils_ResonanceSampler_h

#include "CepGen/Utils/Limits.h"

namespace cepgen {
  class ResonanceModel;
}  // namespace cepgen

namespace cepgen::utils {
  /// Inverse-CDF sampler for any lineshape over a finite mass window
  ///
  /// With u uniform in [0,1], sample(u) returns the mass m=Q(u) (piecewise-linear inverse CDF of the tabulated pdf)
  /// and the weight w = p(m)/q(m), with q the density actually sampled. The weight is unbiased by construction:
  ///   int_0^1 du w(u) F(m(u)) = int_window dm p(m) F(m)
  /// and equals fraction() up to table granularity, i.e. nearly constant, so the sampling is efficient.
  class ResonanceSampler {
  public:
    explicit ResonanceSampler(const ResonanceModel& shape, const Limits& m_range, size_t num_bins = 8192);
    /// Integral of the (normalised) lineshape over the sampling window: fraction of the cross section retained
    double fraction() const { return fraction_; }
    /// \return pair (mass, weight)
    std::pair<double, double> sample(double u) const;

  private:
    const ResonanceModel& shape_;
    const Limits m_range_;
    const double dm_;
    std::vector<double> cdf_;
    double fraction_{0.};
  };
}  // namespace cepgen::utils

#endif
