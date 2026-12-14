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

#ifndef CepGen_Process_ResonanceModel_h
#define CepGen_Process_ResonanceModel_h

#include "CepGen/Modules/ModuleFactory.h"
#include "CepGen/Modules/NamedModule.h"

/// Add a generic resonance modelling builder definition
#define REGISTER_RESONANCE_MODEL(name, obj)                                           \
  namespace cepgen {                                                                  \
    struct BUILDER_NAME(obj) {                                                        \
      BUILDER_NAME(obj)() { ResonanceModelFactory::get().registerModule<obj>(name); } \
    };                                                                                \
    static const BUILDER_NAME(obj) gResMod##obj;                                      \
  }                                                                                   \
  static_assert(true, "")

namespace cepgen {
  /// Mass lineshape of a resonance: probability density p(m) in the resonance mass m, normalised to 1 over the real line
  class ResonanceModel : public NamedModule<ResonanceModel> {
  public:
    explicit ResonanceModel(const ParametersList&);

    static ParametersDescription description();

    virtual double pdf(double m) const = 0;  ///< Density in m (GeV^-1)
    virtual double scale() const = 0;        ///< Characteristic half-width (GeV): Gamma, sigma, ...
    double mass() const { return mass_; }    ///< Nominal mass (GeV)

  protected:
    const double mass_;  ///< Nominal mass (GeV)
  };

  /// A resonance modellings factory
  DEFINE_FACTORY(ResonanceModelFactory, ResonanceModel, "Resonance model factory");
}  // namespace cepgen

#endif
