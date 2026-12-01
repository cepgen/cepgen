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

#include <fstream>
#include <string>

#include "CepGen/Core/Exception.h"
#include "CepGen/Physics/MCDFileParser.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Utils/Filesystem.h"
#include "CepGen/Utils/String.h"

using namespace pdg;

namespace {
  /// Spin (in units of hbar) deduced from the PDG Monte Carlo numbering scheme, or -1 if it cannot be determined
  /// \note For (non-exotic) mesons and baryons, the last digit of the identifier is 2J+1.
  double spinFromPdgId(int pdg_id) {
    const auto id = std::abs(pdg_id);
    if ((id >= 1 && id <= 8) || (id >= 11 && id <= 18))  // quarks, leptons and neutrinos
      return 0.5;
    if ((id >= 21 && id <= 24) || (id >= 32 && id <= 34))  // gauge bosons (including Z', Z'' and W')
      return 1.;
    if (id == 25 || (id >= 35 && id <= 37))  // Higgs bosons
      return 0.;
    if (id == 130 || id == 310)  // long- and short-lived neutral kaons
      return 0.;
    if (id > 100 && id < 1000000)
      if (const auto n_j = id % 10; n_j >= 1)
        return (n_j - 1) * 0.5;
    return -1.;
  }
}  // namespace

const std::unordered_map<std::string, short> MCDFileParser::MAP_CHARGE_STR = {
    {"-", -3}, {"--", -6}, {"+", +3}, {"++", +6}, {"0", 0}, {"-1/3", -1}, {"-2/3", -2}, {"+1/3", +1}, {"+2/3", +2}};

void MCDFileParser::parse(const std::string& path) {
  for (const auto& line : cepgen::utils::split(cepgen::utils::readFile(path), '\n')) {
    if (line[0] == '*')  // skip comments
      continue;
    std::vector<int> pdg_ids, charges;
    double mass{0.}, width{0.};
    std::string part_name;
    {  // pdg ids
      std::istringstream ss(line.substr(PDG_BEG, PDG_END));
      std::string buf;
      while (ss >> buf)  // split for each PDG id
        pdg_ids.emplace_back(std::stoi(buf));
    }
    {  // mass + error(s)
      if (const auto mass_substr = cepgen::utils::trim(line.substr(MASS_BEG, MASS_END)); !mass_substr.empty()) {
        double mass_err_low{0.}, mass_err_high{0.};
        std::istringstream oss(mass_substr);
        oss >> mass >> mass_err_low >> mass_err_high;
      }
    }
    {  // width + error(s)
      if (const auto width_substr = cepgen::utils::trim(line.substr(WIDTH_BEG, WIDTH_END)); !width_substr.empty()) {
        double width_err_low{0.}, width_err_high{0.};
        std::istringstream oss(width_substr);
        oss >> width >> width_err_low >> width_err_high;
      }
    }
    {  // name + charge
      std::istringstream oss(line.substr(AUX_BEG));
      std::string part_charge_int;
      oss >> part_name >> part_charge_int;
      std::istringstream oss_ch(part_charge_int);
      std::string charge_int;
      while (std::getline(oss_ch, charge_int, ',')) {  // split by ','
        if (MAP_CHARGE_STR.count(charge_int) == 0)
          throw CG_FATAL("MCDFileParser") << "Failed to retrieve an integer charge "
                                          << "for string \"" << charge_int << "\"!";
        charges.emplace_back(MAP_CHARGE_STR.at(charge_int));
      }
    }
    if (pdg_ids.size() != charges.size())
      throw CG_FATAL("MCDFileParser") << "Error while parsing the MCD file \"" << path << "\".\n\t"
                                      << "Invalid PDG ids / charges vectors sizes: " << pdg_ids.size()
                                      << " != " << charges.size() << ".";
    cepgen::ParticleProperties prop;
    prop.name = part_name;
    prop.human_name = part_name;
    prop.colours = 1;
    prop.mass = mass;
    prop.width = width;
    for (size_t i = 0; i < pdg_ids.size(); ++i) {
      prop.pdgid = static_cast<cepgen::pdgid_t>(pdg_ids.at(i));
      prop.spin = spinFromPdgId(pdg_ids.at(i));
      if (const auto ch = charges.at(i); ch != 0)
        prop.charges = {ch, -ch};
      switch (pdg_ids.at(i)) {
        case 1:  // start with quarks
        case 2:
        case 3:
        case 4:
        case 5:
        case 6:
          prop.colours = 3;
          break;
        case 21:  // then gluons
          prop.colours = 9;
          break;
        default:  // and finally the rest
          break;
      }
      cepgen::PDG::get().define(prop);
    }
  }
  CG_DEBUG("MCDFileParser") << cepgen::utils::s("particle", cepgen::PDG::get().size()) << " defined from \"" << path
                            << "\". ";
}
