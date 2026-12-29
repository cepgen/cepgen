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

#include <LHAPDF/LHAPDF.h>

#include "CepGen/Core/Exception.h"
#include "CepGen/Modules/StructureFunctionsFactory.h"
#include "CepGen/StructureFunctions/Parameterisation.h"

#if defined LHAPDF_MAJOR_VERSION && LHAPDF_MAJOR_VERSION >= 6

#include <memory>
#include <string>

using namespace std::string_literals;

namespace cepgen::strfun {
  /// Interpolator of \f$F_{2,L}\f$ grids published in the LHAPDF6 format
  /// \note "Flavours"=SFs w/ txgrids indexing: (900/901=photon-exch. F2/FL, 908/909=NC F2/FL).
  class LHAPDFGrid final : public Parameterisation {
  public:
    explicit LHAPDFGrid(const ParametersList& params)
        : Parameterisation(params),
          set_name_(steer<std::string>("gridSet")),
          f2_code_(steer<int>("f2Code")),
          fl_code_(steer<int>("flCode")) {
      try {
        grid_.reset(LHAPDF::mkPDF(set_name_, steer<int>("member")));
      } catch (const LHAPDF::Exception& e) {
        throw CG_FATAL("LHAPDFGrid") << "Failed to load the structure functions set '" << set_name_
                                     << "'. Is its parent directory listed in LHAPDF_DATA_PATH?\n\t" << e.what();
      }
      checkContent(f2_code_, "F2");
      if (fl_code_ > 0)
        checkContent(fl_code_, "FL");
      CG_INFO("LHAPDFGrid") << "Structure functions set '" << set_name_ << "' loaded, with F2/FL codes " << f2_code_
                            << "/" << fl_code_ << ".\n\t"
                            << "xBj range: [" << grid_->xMin() << ", " << grid_->xMax() << "], Q² range: ["
                            << grid_->q2Min() << ", " << grid_->q2Max() << "] GeV².";
    }

    static ParametersDescription description() {
      auto desc = Parameterisation::description();
      desc.setDescription("LHAPDF F2/FL grid (perturbative)");
      desc.add("gridSet", "CJ26_mHT-FpNC"s).setDescription("name of the structure functions set");
      desc.add("member", 0).setDescription("set member (0=central value)");
      desc.add("f2Code", 908).setDescription("index of F2 in the set (900=photon exchange, 908=NC)");
      desc.add("flCode", 909).setDescription("index of FL in the set (901=photon exchange, 909=NC, 0=use sigma ratio)");
      return desc;
    }

    void eval() override {
      if (!grid_->inRangeXQ2(args_.xbj, args_.q2)) {
        CG_DEBUG("LHAPDFGrid") << args_ << " is outside the range covered by '" << set_name_ << "'.";
        setF2(0.);
        setFL(0.);
        return;
      }
      setF2(grid_->xfxQ2(f2_code_, args_.xbj, args_.q2));
      if (fl_code_ > 0)
        setFL(grid_->xfxQ2(fl_code_, args_.xbj, args_.q2));
    }

    bool singleThreaded() const override { return true; }  ///< LHAPDF not validated for concurrent use

  private:
    /// Ensure SF is declared/filled: some published sets declare entries left at zero
    void checkContent(int code, const std::string& name) const {
      if (!grid_->hasFlavor(code))
        throw CG_FATAL("LHAPDFGrid:checkContent")
            << "No entry " << code << " for " << name << " in set '" << set_name_ << "'.";
      for (const auto& xbj : {1.e-3, 1.e-2, 0.1, 0.3})
        for (const auto& q2 : {5., 50., 500.})
          if (grid_->inRangeXQ2(xbj, q2) && grid_->xfxQ2(code, xbj, q2) != 0.)
            return;
      throw CG_FATAL("LHAPDFGrid:checkContent")
          << "Entry " << code << " for " << name << " is declared in set '" << set_name_ << "', but is empty.";
    }

    const std::string set_name_;
    const int f2_code_;
    const int fl_code_;

    std::unique_ptr<LHAPDF::PDF> grid_;
  };
}  // namespace cepgen::strfun
using cepgen::strfun::LHAPDFGrid;
REGISTER_STRFUN("lhapdfGrid", 406, LHAPDFGrid);

#endif
