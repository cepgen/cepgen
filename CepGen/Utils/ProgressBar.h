/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2019-2026  Laurent Forthomme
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

#ifndef CepGen_Utils_ProgressBar_h
#define CepGen_Utils_ProgressBar_h

#include <memory>
#include <mutex>
#include <string>

namespace cepgen::utils {
  class Timer;
  /// A simple progress indicator
  class ProgressBar {
  public:
    /// Progress bar constructor
    /// \param[in] total Total number of steps before completion
    /// \param[in] period Minimal progress step (in percent) between two refreshes of the bar
    /// \param[in] extra_bar_length Size of the additional (timing) information
    explicit ProgressBar(size_t total, size_t period = 1, size_t extra_bar_length = 40);
    ~ProgressBar();

    void reset();  ///< Reset the progress bar to its initial state
    inline void setTimer(bool timer_enabled = true) { timer_enabled_ = timer_enabled; }  ///< Enable the timer?
    /// Broadcast the current progress to the bar
    /// \param[in] iter Current iteration (1-based, i.e. the number of steps already completed)
    /// \note This method may be called from several threads, with possibly out-of-order iteration numbers.
    void update(size_t iter);

  private:
    const std::unique_ptr<Timer> timer_;  ///< Time tracker
    const size_t total_;                  ///< Total number of iterations expected
    const size_t period_;                 ///< Period at which an iteration is reported
    const size_t bar_length_;             ///< Total number of ticks
    const size_t extra_bar_length_;       ///< Size of the additional info in the progress bar
    const std::string bar_pattern_;       ///< Characters to use for the bar
    const bool enabled_;                  ///< Is the progress bar enabled?

    bool timer_enabled_{false};  ///< Do we also track the time?

    std::mutex mutex_;           ///< Protects the drawing state below
    bool ended_{false};          ///< Has the counting stopped?
    size_t last_iter_{0};        ///< Highest iteration number reported so far
    size_t last_step_{0};        ///< Last progress step (in units of period) drawn
    bool drawn_{false};          ///< Has the bar been drawn at least once since the last reset?
    double last_draw_{0.};       ///< Time (since reset) of the last refresh, in seconds
    double last_rate_time_{0.};  ///< Time (since reset) of the last throughput sample, in seconds
    size_t last_rate_iter_{0};   ///< Iteration number at the last throughput sample
    double rate_{0.};            ///< Smoothed throughput, in iterations per second
  };
}  // namespace cepgen::utils

#endif
