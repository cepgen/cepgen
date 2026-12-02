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

#ifndef CepGen_HelicityAmplitudes_Kinematics_h
#define CepGen_HelicityAmplitudes_Kinematics_h

#include <array>
#include <iosfwd>

namespace cepgen::amplitudes {
  /// Helper container to handle all kinematics variables computation once
  class Kinematics {
  public:
    /// Kinematics of a two-to-two process with two outgoing particles of identical (squared) mass
    explicit Kinematics(double mx2, double s_hat, double t_hat, double u_hat);
    /// Kinematics of a two-to-two process with two outgoing particles of different (squared) masses
    /// \param[in] mx12 Squared mass of the first outgoing particle (the one defining the polar angle) [GeV^2]
    /// \param[in] mx22 Squared mass of the second outgoing particle [GeV^2]
    /// \note The polar angle is the one of the first outgoing particle w.r.t. the first incoming particle
    explicit Kinematics(double mx12, double mx22, double s_hat, double t_hat, double u_hat);

    /// Build a kinematics block from its angular and momenta information
    static Kinematics fromSCosTheta(double shat, double cos_theta, double mx2);
    /// Build a kinematics block from its angular and momenta information (two different outgoing masses)
    static Kinematics fromSCosTheta(double shat, double cos_theta, double mx12, double mx22);

    bool operator!=(const Kinematics&) const;
    friend std::ostream& operator<<(std::ostream&, const Kinematics&);

    // base variables
    const double shat{0.}, that{0.}, uhat{0.};

  private:
    void setCosTheta(double cos_theta);  ///< Set the rotation angle (in rad)
    const double mx12_{0.};              ///< Squared mass of the (first) produced boson (in GeV^2)
    const double mx22_{0.};              ///< Squared mass of the second produced boson (in GeV^2)

  public:
    // all derived variables
    const double shat2{0.};
    const double beta2{0.}, beta{0.};
    const double inv_gamma2{0.}, gamma2{0.}, gamma{0.}, inv_gamma{0.};
    double cos_theta{0.}, cos_theta2{0.}, sin_theta2{0.}, sin_theta{0.};
    double invA{0.};
  };

  using HelicityState = std::array<short, 4>;  ///< Two incoming, and two outgoing branches
}  // namespace cepgen::amplitudes

#endif
