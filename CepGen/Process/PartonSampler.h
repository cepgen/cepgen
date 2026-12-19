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

#ifndef CepGen_Process_PartonSampler_h
#define CepGen_Process_PartonSampler_h

#include <memory>
#include <string>
#include <vector>

#include "CepGen/Core/SteeredObject.h"
#include "CepGen/PartonFluxes/PartonFlux.h"
#include "CepGen/Physics/Momentum.h"
#include "CepGen/Process/IntegrationVariable.h"

namespace cepgen {
  class Beam;
  class Kinematics;
  class KTFlux;
  class CollinearFlux;
}  // namespace cepgen
namespace cepgen::cuts {
  struct Initial;
}  // namespace cepgen::cuts

namespace cepgen {
  /// Incoming parton kinematics sampler for a single beam
  /// \note A sampler owns the parton flux of one beam, and the integration variables this flux needs
  ///  (e.g. parton transverse momentum and azimuthal angle for kT-factorised fluxes, or parton virtuality for
  ///  virtuality-unintegrated collinear fluxes). It is evaluated in two steps:
  ///  1. partonMomentum() gives the parton 4-momentum seed (transverse part), before the momentum fraction is known;
  ///  2. weight(x, mx2) gives the flux (and its own variables' Jacobian) once x and the remnant mass are known.
  /// \author Laurent Forthomme <laurent.forthomme@cern.ch>
  /// \date Nov 2026
  class PartonSampler : public SteeredObject<PartonSampler> {
  public:
    explicit PartonSampler(const ParametersList&);

    static ParametersDescription description();

    /// Beam side this sampler is attached to
    enum class Side { positive = 0, negative = 1 };

    /// Build the parton flux for one beam (user-steered, or default for this beam type)
    void initialise(const Kinematics&, Side);

    virtual bool ktFactorised() const = 0;  ///< Does the parton carry a primordial kT?
    /// Is the flux weight differential in the remnant squared mass (to be integrated by the consumer process)?
    virtual bool elastic() const { return elastic_beam_; }
    /// List of integration variables required by this sampler (to be registered by the consumer process)
    virtual std::vector<IntegrationVariable> integrationVariables(const cuts::Initial&) = 0;
    virtual Momentum partonMomentum() const = 0;  ///< Parton 4-momentum seed for the current phase space point
    /// Flux weight (including this sampler's own variables Jacobian) once x and the remnant mass are known
    virtual double weight(double x, double mx2) const = 0;
    inline bool singleThreaded() const override { return flux_ && flux_->singleThreaded(); }

    const PartonFlux& flux() const;  ///< Parton flux modelling
    /// Type-casted parton flux modelling
    template <typename T>
    inline const T& flux() const {
      return dynamic_cast<const T&>(flux());
    }

    inline Side side() const { return side_; }  ///< Beam side this sampler is attached to

  protected:
    /// Beam categories used to pick a default parton flux
    enum class BeamCategory { elasticPointLike, elasticHadron, inelasticHadron, elasticHeavyIon };
    static BeamCategory beamCategory(const Beam&);
    /// Default flux parameters for this sampler's flux family, and a given beam
    virtual ParametersDescription defaultFluxParameters(BeamCategory, const Beam&, const Kinematics&) const = 0;
    /// Build (and type-check) a flux object of this sampler's family
    virtual std::unique_ptr<PartonFlux> buildFlux(const ParametersList&) const = 0;
    virtual void fluxInitialised() {}                         ///< Hook called once the flux object is built
    std::string variableName(const std::string& base) const;  ///< Side-dependent variable name/description helpers
    std::string sideLabel() const;

    const bool log_parton_virtuality_;  ///< Generate linearly in log(Q^2) instead of Q^2?
    Side side_{Side::positive};         ///< Beam direction
    bool elastic_beam_{true};           ///< Will the beam remain intact after emission?
    std::unique_ptr<PartonFlux> flux_;  ///< Parton flux associated to this beam
  };

  /// Sampler for kT-factorised (unintegrated) parton fluxes: two variables, parton qT and its azimuthal angle
  class KTPartonSampler final : public PartonSampler {
  public:
    using PartonSampler::PartonSampler;

    bool ktFactorised() const override { return true; }
    bool elastic() const override;  ///< Is the sampler diffractive mass-dependent?
    std::vector<IntegrationVariable> integrationVariables(const cuts::Initial&) override;
    Momentum partonMomentum() const override;
    double weight(double x, double mx2) const override;

    /// Switch off the parton flux for this beam
    /// \note Parton transverse momentum is still sampled (and its polar Jacobian, qT, is still returned as weight)
    inline void setFluxless(bool fluxless = true) { fluxless_ = fluxless; }
    inline bool fluxless() const { return fluxless_; }  ///< Is the parton flux switched off for this beam?

  private:
    ParametersDescription defaultFluxParameters(BeamCategory, const Beam&, const Kinematics&) const override;
    std::unique_ptr<PartonFlux> buildFlux(const ParametersList&) const override;
    void fluxInitialised() override;

    const KTFlux* kt_flux_{nullptr};  ///< Type-casted flux (NOT owning)
    bool fluxless_{false};            ///< Is the flux switched off (only phase space weight kept)?
    double qt_{0.};                   ///< Parton transverse virtuality
    double phi_qt_{0.};               ///< Parton transverse virtuality azimuthal angle
  };

  /// Sampler for collinear parton fluxes: one variable, the parton virtuality
  class CollinearPartonSampler final : public PartonSampler {
  public:
    using PartonSampler::PartonSampler;

    bool ktFactorised() const override { return false; }
    bool elastic() const override;  ///< Is the sampler diffractive mass-dependent?
    std::vector<IntegrationVariable> integrationVariables(const cuts::Initial&) override;
    Momentum partonMomentum() const override;
    double weight(double x, double mx2) const override;

  private:
    ParametersDescription defaultFluxParameters(BeamCategory, const Beam&, const Kinematics&) const override;
    std::unique_ptr<PartonFlux> buildFlux(const ParametersList&) const override;
    void fluxInitialised() override;

    double t_{0.};  ///< Parton virtuality
  };
}  // namespace cepgen

#endif
