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
#include "CepGen/Utils/Limits.h"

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

    /// Prepare the resonance sampling over a finite mass window
    /// \param[in] window Mass window (GeV) to be sampled
    /// \param[in] num_bins Number of cells of the inverse-CDF table
    void initialise(const Limits& window, size_t num_bins = 8192);

    virtual double pdf(double m) const = 0;  ///< Density in m (GeV^-1)
    virtual double scale() const = 0;        ///< Characteristic half-width (GeV): Gamma, sigma, ...

    double mass() const { return mass_; }          ///< Nominal mass (GeV)
    double fraction() const { return fraction_; }  ///< Fraction of the cross section retained over sampling window

    /// Sample the lineshape in the window, given u uniform in [0,1]
    /// \return pair (mass, weight), in GeV
    std::pair<double, double> sample(double u) const;

  protected:
    const double mass_;  ///< Nominal mass (GeV)

  private:
    Limits window_;            ///< Sampled mass window
    double dm_{0.};            ///< Width of the inverse-CDF table cells
    double fraction_{0.};      ///< Integral of the pdf over the window
    std::vector<double> cdf_;  ///< Normalised cumulative distribution function at the cells edges
  };

  /// A resonance modellings factory
  DEFINE_FACTORY(ResonanceModelFactory, ResonanceModel, "Resonance model factory");
}  // namespace cepgen

#endif
