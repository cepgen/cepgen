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

#include <algorithm>
#include <cmath>

#include "CepGen/Utils/Environment.h"
#include "CepGen/Utils/Logger.h"
#include "CepGen/Utils/ProgressBar.h"
#include "CepGen/Utils/String.h"
#include "CepGen/Utils/Timer.h"

using namespace cepgen::utils;

namespace {
  constexpr double kMinRefreshInterval = 0.1;  ///< Minimal time between two redraws (s), to avoid flooding the terminal
  constexpr double kMaxRefreshInterval = 1.;   ///< Maximal time between two redraws (s), to keep the timing info alive
  constexpr double kMinFractionForEta = 0.01;  ///< Minimal fraction completed before an estimate is shown
  constexpr double kMinElapsedForEta = 0.5;    ///< Minimal elapsed time (s) before an estimate is shown
  constexpr double kRateSmoothing = 0.3;       ///< Weight of the latest throughput sample in the moving average
}  // namespace

ProgressBar::ProgressBar(size_t total, size_t period, size_t extra_bar_length)
    : timer_(new Timer),
      total_(total),
      period_(std::max<size_t>(period, 1)),
      bar_length_(std::stoi(env::get("COLUMNS", "60")) - 10),
      extra_bar_length_(extra_bar_length),
      bar_pattern_(bar_length_, '='),
      enabled_(env::get("CG_CI").empty() && Logger::get().isTTY()) {}

ProgressBar::~ProgressBar() = default;

void ProgressBar::reset() {
  std::lock_guard<std::mutex> lock(mutex_);
  timer_->reset();
  ended_ = drawn_ = false;
  last_iter_ = last_step_ = last_rate_iter_ = 0;
  last_draw_ = last_rate_time_ = rate_ = 0.;
}

void ProgressBar::update(size_t iter) {
  if (!enabled_ || total_ == 0)
    return;
  const bool finishing = iter >= total_;
  // the final refresh must never be dropped, while intermediate ones may be skipped if another thread is drawing
  std::unique_lock<std::mutex> lock(mutex_, std::defer_lock);
  if (finishing)
    lock.lock();
  else if (!lock.try_lock())
    return;
  if (ended_)
    return;

  // iterations may be reported slightly out of order when called from several threads
  iter = last_iter_ = std::max(std::min(iter, total_), last_iter_);
  const auto now = timer_->elapsed();
  const auto fraction = static_cast<double>(iter) / total_;

  if (finishing) {  // counter is over
    const std::string message = format("[Finished in %g s]", now);
    fflush(stderr);
    fprintf(stderr,
            "\r%s%.*s%*s\n",
            message.data(),
            0,
            "",
            static_cast<int>(bar_length_ + (timer_enabled_ ? extra_bar_length_ : 0)),
            "");
    fflush(stderr);
    ended_ = true;
    return;
  }

  // decide whether the display needs refreshing: progress advanced by at least one step, or the timing info is stale
  const auto step = static_cast<size_t>(fraction * 100.) / period_;
  const auto dt = now - last_draw_;
  const bool step_changed = !drawn_ || step != last_step_;
  if (drawn_ && !(step_changed && dt >= kMinRefreshInterval) && !(timer_enabled_ && dt >= kMaxRefreshInterval))
    return;

  std::string extra_text;
  if (timer_enabled_) {
    // exponential moving average of the throughput, sampled at each refresh
    if (iter > last_rate_iter_ && now > last_rate_time_) {
      const auto sample = (iter - last_rate_iter_) / (now - last_rate_time_);
      rate_ = rate_ > 0. ? kRateSmoothing * sample + (1. - kRateSmoothing) * rate_ : sample;
      last_rate_iter_ = iter;
      last_rate_time_ = now;
    }
    if (rate_ > 0. && (fraction >= kMinFractionForEta || now >= kMinElapsedForEta)) {
      const auto remaining = (total_ - iter) / rate_;
      extra_text = " " + format("%.2fs/%.2fs (remaining: %.2fs)", now, now + remaining, remaining);
    } else
      extra_text = " " + format("%.2fs/--- (remaining: ---)", now);
    extra_text.resize(extra_bar_length_, ' ');
  }
  const auto left_padding = static_cast<int>(fraction * bar_length_),
             right_padding = static_cast<int>(bar_length_) - left_padding;
  fprintf(stderr,
          "\r%3i%% [%.*s%*s]%s",
          static_cast<int>(fraction * 100.),
          left_padding,
          bar_pattern_.c_str(),
          right_padding,
          "",
          extra_text.c_str());
  fflush(stderr);
  drawn_ = true;
  last_step_ = step;
  last_draw_ = now;
}
