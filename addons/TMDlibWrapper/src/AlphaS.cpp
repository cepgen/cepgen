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

#include <CepGen/Modules/CouplingFactory.h>
#include <CepGen/Physics/Coupling.h>

#include "CepGenTMDlib/Interface.h"

namespace cepgen::tmdlib {
  class AlphaS final : public Coupling {
  public:
    explicit AlphaS(const ParametersList& params) : Coupling(params), tmd_(parameters()) {}

    static ParametersDescription description() {
      auto desc = Coupling::description();
      desc.setDescription("TMDlib alpha(S) evolution algorithm");
      desc += tmdlib::Interface::description();
      return desc;
    }

    double operator()(double q) const override {
      return tmd_.call([this, &q] { return tmd_.tmd().TMDalphas(q); });
    }
    bool singleThreaded() const override { return true; }

  private:
    const tmdlib::Interface tmd_;
  };
}  // namespace cepgen::tmdlib
using TMDAlphaS = cepgen::tmdlib::AlphaS;
REGISTER_ALPHAS_MODULE("tmd", TMDAlphaS);
