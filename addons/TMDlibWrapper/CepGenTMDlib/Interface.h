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

#ifndef CepGenTMDlib_Interface_h
#define CepGenTMDlib_Interface_h

#include <CepGen/Core/SteeredObject.h>
#include <CepGen/Utils/StreamCollector.h>
#include <tmdlib/TMDlib.h>

#include <string>

namespace cepgen::tmdlib {
  /// Common handler for a TMDlib evaluator, steered by the parameters described in description()
  class Interface : public SteeredObject<Interface> {
  public:
    explicit Interface(const ParametersList&);

    static ParametersDescription description();

    /// Run a TMDlib call, optionally silencing its output
    /// \note Defined in the header, as it is instantiated with the callers' (local) lambda types
    template <typename F>
    auto call(F&& function) const -> decltype(function()) {
      if (!quiet_)
        return function();
      std::string buffer;
      utils::StreamCollector collector(buffer);
      return function();
    }

    TMDlib::TMD& tmd() const;  ///< TMDlib evaluator

  private:
    const bool quiet_;
    mutable TMDlib::TMD tmd_;
  };
}  // namespace cepgen::tmdlib

#endif
