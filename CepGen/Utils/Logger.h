/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2015-2026  Laurent Forthomme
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

#ifndef CepGen_Utils_Logger_h
#define CepGen_Utils_Logger_h

#include <atomic>
#include <regex>
#include <string_view>
#include <vector>

namespace cepgen::utils {
  /// General purpose message logger
  /// \author Laurent Forthomme <laurent.forthomme@cern.ch>
  /// \date 15 Oct 2015
  class Logger {
  public:
    static Logger& get(std::ostream* = nullptr);  ///< Retrieve the running instance of the logger

    /// \brief Add a new rule to display exceptions/messages
    /// \param[in] rule Regex rule to handle
    void addExceptionRule(const std::string& rule);
    /// Collection of logging exceptions
    inline const std::vector<std::regex>& exceptionRules() const { return allowed_exc_; }

    using StreamHandler = std::unique_ptr<std::ostream, std::function<void(std::ostream*)> >;

    /// Logging threshold for the output stream
    enum class Level { nothing = 0, error, warning, information, debug, debugInsideLoop };
    /// Is the module set to be displayed/logged?
    /// \param[in] tmpl Module name to probe
    /// \param[in] lev Upper verbosity level
    /// \note Evaluated for each logging macro call, including in the innermost loops. The common case (level too low,
    ///   and no rule defined) is hence kept inline, and free of any string building.
    inline bool passExceptionRule(std::string_view tmpl, Level lev) const {
      if (level_ >= lev)
        return true;
      if (allowed_exc_.empty())
        return false;
      return matchesExceptionRule(tmpl);
    }
    /// Outcome of the rules matching for a given logging call, stored to only evaluate the regular expressions once
    /// \note Holds (number of rules probed << 1 | matched). Rules can only be added, and are expected to be at
    ///   initialisation: their number is hence enough to spot a result obtained before all of them were defined.
    using CachedMatch = std::atomic<std::size_t>;
    /// Is the module set to be displayed/logged? (version caching the rules matching result)
    /// \param[in] tmpl Module name to probe ; has to be always the same for a given cache
    /// \param[in] lev Upper verbosity level
    /// \param[inout] cache Matching result for this logging call
    inline bool passExceptionRule(std::string_view tmpl, Level lev, CachedMatch& cache) const {
      if (level_ >= lev)
        return true;
      if (allowed_exc_.empty())
        return false;
      if (const auto cached = cache.load(std::memory_order_relaxed); (cached >> 1) == allowed_exc_.size())
        return cached & 1;
      const auto matched = matchesExceptionRule(tmpl);
      cache.store((allowed_exc_.size() << 1) | static_cast<std::size_t>(matched), std::memory_order_relaxed);
      return matched;
    }
    inline Level level() const { return level_; }                  ///< Logging threshold
    inline void setLevel(Level level) { level_ = level; }          ///< Set the logging threshold
    inline bool extended() const { return extended_; }             ///< Also show extended information?
    inline void setExtended(bool ext = true) { extended_ = ext; }  ///< Set the extended information flag
    bool isTTY() const;                                            ///< Is the stream handled a TTY-like stream?

    StreamHandler& output();        ///< Output stream to use for all logging operations
    void setOutput(std::ostream*);  ///< Set the output stream

  private:
    explicit Logger(StreamHandler);                     ///< Initialise a logging object
    bool matchesExceptionRule(std::string_view) const;  ///< Is the module name matching at least one of the rules?

    std::vector<std::regex> allowed_exc_;  ///< List of enabled logging modules
    bool extended_{false};                 ///< Also print extra attributes?
    Level level_{Level::information};      ///< Logging threshold for the output stream
    StreamHandler output_{nullptr};        ///< Output stream to use for all logging operations
  };
}  // namespace cepgen::utils
namespace cepgen {
  std::ostream& operator<<(std::ostream& os, const utils::Logger::Level&);
}

#define CG_LOG_MATCH(str, type) cepgen::utils::Logger::get().passExceptionRule(str, cepgen::utils::Logger::Level::type)
/// Same as CG_LOG_MATCH, with the rules only evaluated once per call site
/// \note The lambda has no capture, for a module name varying from one call to the other to be refused at compilation
#define CG_LOG_MATCH_CACHED(str, type)                                                                     \
  ([]() -> bool {                                                                                          \
    static cepgen::utils::Logger::CachedMatch cache{0};                                                    \
    return cepgen::utils::Logger::get().passExceptionRule(str, cepgen::utils::Logger::Level::type, cache); \
  }())
#define CG_LOG_LEVEL(type) cepgen::utils::Logger::get().setLevel(cepgen::utils::Logger::Level::type)

#endif
