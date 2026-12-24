/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2018-2026  Laurent Forthomme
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
#include <functional>

#include "CepGen/Core/Exception.h"
#include "CepGen/Integration/Integrator.h"
#include "CepGen/Modules/IntegratorFactory.h"
#include "CepGen/Modules/PartonFluxFactory.h"
#include "CepGen/PartonFluxes/CollinearFlux.h"
#include "CepGen/PartonFluxes/KTFlux.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/FunctionWrapper.h"
#include "CepGen/Utils/Limits.h"

using namespace cepgen;

class KTIntegratedFlux : public CollinearFlux {
public:
  explicit KTIntegratedFlux(const ParametersList& params)
      : CollinearFlux(params),
        integrator_(IntegratorFactory::get().build(steer<ParametersList>("integrator"))),
        flux_(KTFluxFactory::get().build(steer<ParametersList>("ktFlux"))),
        kt2_range_(steer<Limits>("kt2range")) {
    if (!flux_->ktFactorised())
      throw CG_FATAL("GammaIntegrated") << "Input flux has to be unintegrated.";
    // initialise the functions to integrate
    CG_INFO("KTIntegratedFlux") << "kt flux-integrated collinear flux evaluator initialised.\n\t"
                                << "Integrator: " << integrator_->name() << "\n\t"
                                << "Q^2 integration range: " << kt2_range_ << " GeV^2\n\t"
                                << "Unintegrated flux: " << flux_->name() << ".";
  }

  bool fragmenting() const final { return flux_->fragmenting(); }
  spdgid_t partonPdgId() const final { return flux_->partonPdgId(); }
  double mass2() const final { return flux_->mass2(); }
  bool singleThreaded() const override {
    return CollinearFlux::singleThreaded() || integrator_->singleThreaded() || flux_->singleThreaded();
  }
  void initialise(const Beam& beam) override { flux_->initialise(beam); }

  static ParametersDescription description() {
    auto desc = CollinearFlux::description();
    desc.setDescription("kt-integrated coll.flux");
    desc.add("integrator", IntegratorFactory::get().describeParameters("gsl"))
        .setDescription("Steering parameters for the analytical integrator");
    desc.add("ktFlux", PartonFluxFactory::get().describeParameters("BudnevElastic"))
        .setDescription("Type of unintegrated kT-dependent parton flux");
    desc.add("kt2range", Limits{0., 1.e4})
        .setDescription("kinematic range for the parton transverse virtuality, in GeV^2");
    return desc;
  }

  // for a given remnant mass, the kT integration is equivalent to the virtuality one
  bool q2Integrated() const override { return true; }
  bool mxIntegrated() const override { return !flux_->fragmenting() || flux_->mxIntegrated(); }

  double fluxQ2(double x, double q2) const override {
    if (mxIntegrated())  // no virtuality dependence left
      return fluxMX2(x, mass2());
    return integrate(x, [this, &x, &q2](double kt2) { return flux_->fluxQ2(x, kt2, q2); });
  }

  double fluxQ2MX2(double x, double /*q2*/, double mx2) const override { return fluxMX2(x, mx2); }

  double fluxMX2(double x, double mx2) const override {
    return integrate(x, [this, &x, &mx2](double kt2) { return flux_->fluxMX2(x, kt2, mx2); });
  }

private:
  /// Integrate a kt-dependent flux, x dN/(dx dkt^2), over log(kt^2) to resolve its low-kt peak
  double integrate(double x, const std::function<double(double)>& flux) const {
    if (!x_range_.contains(x, true))
      return 0.;
    return integrator_->integrate(
        [&flux](double log_kt2) {
          const auto kt2 = std::exp(log_kt2);
          return kt2 * flux(kt2);
        },
        kt2_range_.truncate(Limits{1.e-20, 1.e10}).compute(std::log));
  }

  const std::unique_ptr<Integrator> integrator_;
  const std::unique_ptr<KTFlux> flux_;
  const Limits kt2_range_;
};
REGISTER_COLLINEAR_FLUX("KTIntegrated", KTIntegratedFlux);
