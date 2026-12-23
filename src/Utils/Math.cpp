/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2023-2026  Laurent Forthomme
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

#include "CepGen/Physics/Constants.h"
#include "CepGen/Utils/Math.h"

namespace cepgen::utils {
  template <typename T>
  bool positive(const T& val) {
    return val > T{} && std::isfinite(val);
  }
  template bool positive<double>(const double&);
  template bool positive<float>(const float&);
  template bool positive<int>(const int&);

  double fastHypot(double x, double y) {
    x *= x, y *= y;
    return std::sqrt(x + y);
  }

  double fastHypot(double x, double y, double z) {
    x *= x, y *= y, z *= z;
    return std::sqrt(x + y + z);
  }

  double fastSqrtSqDiff(double x, double y, Normalise normalise) {
    if (std::fabs(x) == std::fabs(y))
      return 0.;
    if (const auto square = (x + y) * (x - y); normalise == Normalise::yes && square < 0.)
      return -std::sqrt(-square);
    else
      return std::sqrt(square);
  }

  double fastSqrtSqDiff(double x, double y, double z, Normalise normalise) {
    if (std::fabs(x) == std::fabs(y))
      return 0.;
    z *= z;
    if (const auto square = (x + y) * (x - y) - z; normalise == Normalise::yes && square < 0.)
      return -std::sqrt(-square);
    else
      return std::sqrt(square);
  }

  std::complex<double> oneMinus(const std::complex<double>& z) { return std::complex<double>{1., 0.} - z; }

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
}  // namespace cepgen::utils
