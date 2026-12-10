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

#ifndef CepGenProcesses_PPtoFF_h
#define CepGenProcesses_PPtoFF_h

// complete types needed by the (implicit) destructors of the classes derived from the process
#include "CepGen/HelicityAmplitudes/HelicityAmplitudes.h"
#include "CepGen/Utils/RandomGenerator.h"
#include "PPtoPair.h"

namespace cepgen::proc {
  /// Compute the 2-to-4 matrix element for a CE \f$\gamma\gamma\rightarrow f\bar f\f$ process
  /// \note Can be derived to describe a fermion pair with a coupling to the photons different from the QED one: only
  ///  onShellPrefactor() (and, for the method 2, helicityPrefactor()) need to be overridden.
  class PPtoFF : public PPtoPair {
  public:
    explicit PPtoFF(const ParametersList& params);

    ProcessPtr clone() const override;

    static ParametersDescription description();

  protected:
    void prepareFactorisedPhaseSpace() override;
    double computeFactorisedMatrixElement() override;
    double phiMatrixElement(
        double zp, double zm, double q2, const Momentum& vec_pho, const Momentum& vec_qt) const override;

    /// Overall coupling factor of the on-shell matrix element (method 0)
    /// \param[in] s_hat Squared partonic centre-of-mass energy [GeV\f$^2\f$]
    /// \param[in] t_hat First Mandelstam variable [GeV\f$^2\f$]
    /// \note Defaults to the QED coupling factor \f$N_c(4\pi\alpha_1Q^2)(4\pi\alpha_2Q^2)\f$ evaluated at the scale
    ///  \f$q^2=|\hat t|\f$.
    virtual double onShellPrefactor(double s_hat, double t_hat) const;
  };
}  // namespace cepgen::proc

#endif
