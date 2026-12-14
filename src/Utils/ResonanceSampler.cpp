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

#include "CepGen/Core/Exception.h"
#include "CepGen/Utils/ResonanceModel.h"
#include "CepGen/Utils/ResonanceSampler.h"

using namespace cepgen::utils;

ResonanceSampler::ResonanceSampler(const ResonanceModel& shape, const Limits& m_range, size_t num_bins)
    : shape_(shape), m_range_(m_range), dm_(m_range.range() / num_bins), cdf_(num_bins + 1, 0.) {
  if (!m_range.valid() || num_bins < 16)
    throw CG_ERROR("ResonanceSampler") << "Invalid window or table size.";
  for (size_t i = 0; i < num_bins; ++i) {  // Simpson integral over each cell
    const auto lo = m_range_.min() + i * dm_;
    cdf_[i + 1] = cdf_[i] + dm_ / 6. * (shape_.pdf(lo) + 4. * shape_.pdf(lo + 0.5 * dm_) + shape_.pdf(lo + dm_));
  }
  fraction_ = cdf_.back();
  if (fraction_ <= 0.)
    throw CG_ERROR("ResonanceSampler") << "Lineshape has no support in the sampling window.";
  for (auto& c : cdf_)
    c /= fraction_;
  cdf_.back() = 1.;
}

std::pair<double, double> ResonanceSampler::sample(double u) const {
  u = std::min(std::max(u, 0.), 1.);
  const auto it = std::upper_bound(cdf_.begin(), cdf_.end(), u);
  const size_t i = std::min<size_t>(std::max<ptrdiff_t>(it - cdf_.begin() - 1, 0), cdf_.size() - 2);
  const auto dcdf = cdf_[i + 1] - cdf_[i];
  if (!(dcdf > 0.))
    return {m_range_.min() + (i + 0.5) * dm_, 0.};
  const auto m = m_range_.min() + (i + (u - cdf_[i]) / dcdf) * dm_;
  return {m, shape_.pdf(m) * dm_ / dcdf};
}
