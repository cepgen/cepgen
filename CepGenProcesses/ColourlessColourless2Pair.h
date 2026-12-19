/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2018-2026  Laurent Forthomme
 *                2017-2019  Wolfgang Schaefer
 *                2019       Marta Luszczak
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

#ifndef CepGenProcesses_ColourlessColourless2Pair_h
#define CepGenProcesses_ColourlessColourless2Pair_h

#include <vector>

#include "CepGen/HelicityAmplitudes/PolarisationState.h"
#include "CepGen/Process/FactorisedProcess.h"

namespace cepgen {
  class PartonFlux;
}  // namespace cepgen
namespace cepgen::amplitudes {
  class HelicityAmplitudes;
}  // namespace cepgen::amplitudes

namespace cepgen::proc {
  /// Compute the 2-to-4 matrix element for a CE two-colour singlet \f$X\bar X\f$ production process
  class ColourlessColourless2Pair : public FactorisedProcess {
  public:
    /// \param[in] central explicit central system content (e.g. two particles of different masses)
    explicit ColourlessColourless2Pair(const ParametersList& params,
                                       const PolarisationState& polarisations,
                                       const spdgids_t& central);

    static ParametersDescription description();

  protected:
    /// Build the polarisation states steering, also accepting the integer mode used by steering cards
    /// \note Static, as it is evaluated before the base classes are constructed.
    static ParametersList polarisationParameters(const ParametersList& params) {
      if (params.has<int>("polarisationStates"))
        return ParametersList().set<int>("mode", params.get<int>("polarisationStates"));
      return params.get<ParametersList>("polarisationStates");
    }

    void prepareFactorisedPhaseSpace() override;
    double offShellME() const;
    /// Is the partonic centre-of-mass energy above the central pair production threshold?
    bool aboveThreshold(double s_hat) const;
    double helicityME() const;
    /// Helicity amplitudes matrix element for collinear (on-shell, unpolarised) incoming photons
    double unpolarisedHelicityME() const;
    /// Overall factor applied on top of the squared helicity amplitudes (method 2)
    /// \param[in] q1 Virtuality scale of the first photon (trimmed to the allowed range) [GeV]
    /// \param[in] q2 Virtuality scale of the second photon (trimmed to the allowed range) [GeV]
    /// \note Defaults to QED Coupling factor \f$N_c(4\pi\alpha_1Q^2)(4\pi\alpha_2Q^2)\f$ for given photon scales
    ///  as the helicity amplitudes of the QED models are coupling-stripped.
    virtual double helicityPrefactor(double q1, double q2) const;

    /// Parameters for the off-shell matrix element
    struct OffShellParameters : SteeredObject<OffShellParameters> {
      explicit OffShellParameters(const ParametersList&);

      static ParametersDescription description();

      int mat1{0}, mat2{0};
      int term_ll{0}, term_lt{0}, term_tt1{0}, term_tt2{0};
    } osp_;
    virtual double phiMatrixElement(
        double zp, double zm, double q2, const Momentum& vec_pho, const Momentum& vec_qt) const {
      (void)zp;
      (void)zm;
      (void)q2;
      (void)vec_pho;
      (void)vec_qt;
      return 0.;
    }

    PolarisationState polarisation_state_;
    enum class Mode { onShell = 0, offShell = 1, helicity = 2 } method_;
    std::unique_ptr<const amplitudes::HelicityAmplitudes> amplitudes_;  ///< helicity amplitudes (method 2 only)
    double mx12_{0.};                                                   ///< squared mass of the first central particle
    double mx22_{0.};                                                   ///< squared mass of the second central particle
    double qx2_{0.};
    double colour_factor_{1.};
    std::vector<const PartonFlux*> pomeron_fluxes_;  ///< incoming pomeron fluxes (providing the vertex form factors)

    double antiquark_sign_{-1.};  ///< exchanged parton coupling to antiquark, relative to quark (+1 for one pomeron)
    double mat1_weight_{0.5}, mat2_weight_{0.5};  ///< weights of the two (splitting parton) matrix elements

    /// Product of quark-vertex form factors for all incoming pomerons
    /// \param[in] virtuality2 Squared virtuality of the internal quark line [GeV^2]
    double pomeronFF(double virtuality2) const;
    std::function<double(double)> g_part1_{nullptr};
    std::function<double(double)> g_part2_{nullptr};
  };
}  // namespace cepgen::proc
#endif
