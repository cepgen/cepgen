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

#include <algorithm>
#include <cmath>
#include <optional>

#include "CepGen/Core/Exception.h"
#include "CepGen/Core/GeneratorWorker.h"
#include "CepGen/Integration/Integrator.h"
#include "CepGen/Integration/ProcessIntegrand.h"
#include "CepGen/Modules/GeneratorWorkerFactory.h"
#include "CepGen/Modules/RandomGeneratorFactory.h"
#include "CepGen/Process/Process.h"
#include "CepGen/Utils/RandomGenerator.h"
#include "CepGen/Utils/Value.h"

using namespace cepgen;

/// A Markov chain (Metropolis-Hastings) worker producing unit-weight (but correlated) events
/// \cite Kroeninger:2014bwa, \cite LaCagnina:2024wcc
class MarkovChainGeneratorWorker final : public GeneratorWorker {
public:
  explicit MarkovChainGeneratorWorker(const ParametersList& params)
      : GeneratorWorker(params),
        random_generator_(RandomGeneratorFactory::get().build(steer<ParametersList>("randomGenerator"))),
        num_start_points_(steerAs<int, size_t>("numStartPoints")),
        num_tuning_steps_(steerAs<int, size_t>("numTuningSteps")),
        num_burn_in_steps_(steerAs<int, size_t>("numBurnInSteps")),
        thinning_(steerAs<int, size_t>("thinning")),
        global_fraction_(steer<double>("globalFraction")),
        target_acceptance_(steer<double>("targetAcceptance")),
        step_size_(steer<double>("stepSize")) {
    if (num_start_points_ < 1 || thinning_ < 1)
      throw CG_FATAL("MarkovChainGeneratorWorker") << "Invalid number of steps requested for the Markov chain.";
    if (global_fraction_ < 0. || global_fraction_ > 1.)
      throw CG_FATAL("MarkovChainGeneratorWorker") << "Fraction of global moves must be between 0 and 1.";
    if (target_acceptance_ <= 0. || target_acceptance_ >= 1. || step_size_ <= 0.)
      throw CG_FATAL("MarkovChainGeneratorWorker") << "Invalid step size, or target acceptance rate.";
  }

  static ParametersDescription description() {
    auto desc = GeneratorWorker::description();
    desc.setDescription("Markov chain (Metropolis-Hastings) worker");
    desc.add("randomGenerator", RandomGeneratorFactory::get().describeParameters("stl"))
        .setDescription("random number generator engine");
    desc.add("numStartPoints", 10'000)
        .setDescription("number of uniform points among which the initial state is drawn");
    desc.add("numTuningSteps", 10'000).setDescription("number of steps used to tune the size of local moves");
    desc.add("numBurnInSteps", 1'000).setDescription("number of steps discarded before the first event");
    desc.add("thinning", 10).setDescription("number of chain steps between two consecutive events");
    desc.add("globalFraction", 0.5).setDescription("fraction of moves drawn uniformly over the whole phase space");
    desc.add("targetAcceptance", 0.3).setDescription("acceptance rate of local moves to reach while tuning");
    desc.add("stepSize", 0.1).setDescription("initial size of local moves (in units of the hypercube side)");
    return desc;
  }

  std::unique_ptr<GeneratorWorker> fork(size_t stream, const Value& cross_section) const override {
    if (current_.coordinates.empty())
      throw CG_FATAL("MarkovChainGeneratorWorker:fork") << "Chain must be initialised before forking/spawning worker.";
    auto params = parameters();
    params.set("randomGenerator",
               utils::RandomGenerator::streamParameters(steer<ParametersList>("randomGenerator"), stream));
    auto worker = std::make_unique<MarkovChainGeneratorWorker>(params);
    worker->setRunParameters(run_params_, stream);
    worker->setIntegrator(integrator_);
    worker->integrand().buildLocalModules(stream, cross_section);
    worker->step_size_ = step_size_;  // no need to tune the moves again
    worker->startChain();             // ... but each thread handles its own, independent chain
    return worker;
  }

  void initialise() override {
    if (!integrator_)
      throw CG_FATAL("MarkovChainGeneratorWorker:initialise") << "No integrator object handled!";
    tuneStepSize();
    startChain();
  }

  bool next() override {
    if (current_.coordinates.empty())
      throw CG_FATAL("MarkovChainGeneratorWorker:next") << "Markov chain was not initialised.";
    for (size_t i = 0; i < thinning_; ++i)
      step();
    if (!synchronised_ && current_.event) {  // last move was rejected: the process holds the rejected event
      integrand_->process().event() = *current_.event;
      synchronised_ = true;
    }
    return storeEvent();
  }
  bool weighted() const final { return false; }

private:
  static constexpr double MIN_STEP_SIZE = 1.e-5;  ///< Smallest size allowed for local moves
  static constexpr double MAX_STEP_SIZE = 1.;     ///< Largest size allowed for local moves

  /// A state of the chain
  /// \note The event is kept along with its weight instead of being recomputed when needed: processes and event
  ///  modifiers may be stochastic, and a second evaluation of the same coordinates may give another event and weight
  struct State {
    std::vector<double> coordinates;
    double weight{0.};
    std::optional<Event> event;
  };

  /// Fold a coordinate back into [0, 1)
  static double reflect(double x) {
    if (x = std::fmod(std::fabs(x), 2.); x > 1.)
      x = 2. - x;
    return std::min(x, std::nextafter(1., 0.));
  }
  /// Set the point last evaluated as the current state of the chain
  void moveTo(const std::vector<double>& coordinates, double weight) {
    current_.coordinates = coordinates;
    current_.weight = weight;
    if (integrand_->storage() && integrand_->process().hasEvent())
      current_.event = integrand_->process().event();
    synchronised_ = true;
  }
  /// Draw the initial state among uniform points, with a probability proportional to their weight
  void drawInitialState() {
    current_ = State{};
    std::vector<double> coordinates(integrand_->size());
    double sum_weights = 0.;
    for (size_t i = 0; i < num_start_points_; ++i) {
      for (auto& coordinate : coordinates)
        coordinate = random_generator_->uniform();
      synchronised_ = false;
      if (const auto weight = integrator_->eval(*integrand_, coordinates); weight > 0.) {
        sum_weights += weight;
        if (random_generator_->uniform() * sum_weights < weight)
          moveTo(coordinates, weight);
      }
    }
    if (current_.coordinates.empty())
      throw CG_FATAL("MarkovChainGeneratorWorker:drawInitialState")
          << "None of the " << num_start_points_ << " starting points passed the cuts.";
  }
  /// Attempt one move
  /// \param[out] global Was the move a global one?
  /// \return Was the move accepted?
  bool step(bool* global = nullptr) {
    const bool is_global = random_generator_->uniform() < global_fraction_;
    if (global)
      *global = is_global;
    proposal_.resize(current_.coordinates.size());
    for (size_t i = 0; i < proposal_.size(); ++i)
      proposal_[i] = is_global ? random_generator_->uniform()
                               : reflect(current_.coordinates[i] + step_size_ * random_generator_->normal());
    synchronised_ = false;
    const auto weight = integrator_->eval(*integrand_, proposal_);
    if (weight <= 0. || random_generator_->uniform() * current_.weight >= weight)
      return false;
    moveTo(proposal_, weight);
    return true;
  }
  /// Tune the size of local moves; it is then frozen, as adapting it while generating would bias the chain
  void tuneStepSize() {
    integrand_->setStorage(false);
    drawInitialState();
    size_t num_local = 0;
    for (size_t i = 0; i < num_tuning_steps_; ++i) {
      bool global;
      const bool accepted = step(&global);
      if (global)
        continue;
      const auto gain = 1. / std::sqrt(++num_local);
      step_size_ = std::clamp(
          step_size_ * std::exp(gain * ((accepted ? 1. : 0.) - target_acceptance_)), MIN_STEP_SIZE, MAX_STEP_SIZE);
    }
  }
  /// Start a new chain, and forget its initial state
  void startChain() {
    integrand_->setStorage(true);  // from now on events may be stored
    drawInitialState();
    int num_accepted = 0;
    for (size_t i = 0; i < num_burn_in_steps_; ++i)
      num_accepted += step();
    CG_INFO("MarkovChainGeneratorWorker:startChain").log([this, &num_accepted](auto& log) {
      log << "Markov chain ready. Size of local moves: " << step_size_;
      if (num_burn_in_steps_ > 0)
        log << ", acceptance rate: " << 100. * num_accepted / num_burn_in_steps_ << "%";
      log << ".";
    });
  }

  const std::unique_ptr<utils::RandomGenerator> random_generator_;  ///< Random number generator
  const size_t num_start_points_;
  const size_t num_tuning_steps_;
  const size_t num_burn_in_steps_;
  const size_t thinning_;
  const double global_fraction_;
  const double target_acceptance_;

  double step_size_;              ///< Size of local moves
  State current_;                 ///< Current state of the chain
  std::vector<double> proposal_;  ///< Coordinates of the last move attempted
  bool synchronised_{false};      ///< Does the process hold the event of the current state?
};
REGISTER_GENERATOR_WORKER("markovChain", MarkovChainGeneratorWorker);
