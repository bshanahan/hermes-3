#pragma once
#ifndef REFLECTION_TABLE_H
#define REFLECTION_TABLE_H

#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

/// Reflection of ions or neutrals at a wall, averaged over the particles that
/// reach it, read from a table made by tools/trim_reflection_table.py from a
/// file of the EIRENE TRIM database (for example D on C).
///
/// For a species of temperature T [eV] the table gives
///   R_N   the fraction of the incident particles that come back as fast neutrals
///   R_E   the energy they carry, per incident particle, divided by T
/// as functions of T, of the sheath potential drop over T (S; zero for
/// neutrals) and of the flow speed along the wall over sqrt(2 T / m) (M).
/// The mean energy of an incident particle is (2 + S + M^2) T.
///
/// Values between the entries are linear in log T, S and M; outside the
/// table the nearest entry is used.
class ReflectionTable {
public:
  ReflectionTable() = default;

  explicit ReflectionTable(const std::string& path) {
    std::ifstream file(path);
    if (!file) {
      throw BoutException("Reflection table '{}' cannot be opened", path);
    }
    std::string line;
    // Comment lines start with '#'
    while (file.peek() == '#') {
      std::getline(file, line);
    }
    std::size_t nt = 0, ns = 0, nm = 0;
    file >> nt >> ns >> nm;
    if (!file or nt < 2 or ns < 1 or nm < 1) {
      throw BoutException("Reflection table '{}': bad header", path);
    }
    logT.resize(nt);
    S.resize(ns);
    M.resize(nm);
    for (auto& v : logT) {
      file >> v;
      v = std::log(v);
    }
    for (auto& v : S) {
      file >> v;
    }
    for (auto& v : M) {
      file >> v;
    }
    rn.resize(nt * ns * nm);
    re.resize(nt * ns * nm);
    for (auto& v : rn) {
      file >> v;
    }
    for (auto& v : re) {
      file >> v;
    }
    if (!file) {
      throw BoutException("Reflection table '{}': fewer values than the header says",
                          path);
    }
    loaded = true;
  }

  bool empty() const { return !loaded; }

  /// R_N and R_E (see above) for temperature T [eV], sheath drop S T and flow M
  void lookup(BoutReal T_eV, BoutReal sheath, BoutReal mach, BoutReal& r_n,
              BoutReal& r_e) const {
    std::size_t i = 0, j = 0, k = 0;
    const BoutReal u = place(logT, std::log(std::max(T_eV, 1e-30)), i);
    const BoutReal v = place(S, sheath, j);
    const BoutReal w = place(M, mach, k);
    r_n = blend(rn, i, j, k, u, v, w);
    r_e = blend(re, i, j, k, u, v, w);
  }

private:
  bool loaded{false};
  std::vector<BoutReal> logT, S, M;
  std::vector<BoutReal> rn, re; ///< [T][S][M], M fastest

  /// Lower index and weight of the upper entry for x on an increasing axis
  static BoutReal place(const std::vector<BoutReal>& axis, BoutReal x, std::size_t& i) {
    if (axis.size() < 2 or x <= axis.front()) {
      i = 0;
      return 0.0;
    }
    if (x >= axis.back()) {
      i = axis.size() - 2;
      return 1.0;
    }
    i = static_cast<std::size_t>(std::upper_bound(axis.begin(), axis.end(), x)
                                 - axis.begin())
        - 1;
    return (x - axis[i]) / (axis[i + 1] - axis[i]);
  }

  BoutReal at(const std::vector<BoutReal>& t, std::size_t i, std::size_t j,
              std::size_t k) const {
    return t[(i * S.size() + std::min(j, S.size() - 1)) * M.size()
             + std::min(k, M.size() - 1)];
  }

  BoutReal blend(const std::vector<BoutReal>& t, std::size_t i, std::size_t j,
                 std::size_t k, BoutReal u, BoutReal v, BoutReal w) const {
    BoutReal result = 0.0;
    for (std::size_t a = 0; a < 2; a++) {
      for (std::size_t b = 0; b < 2; b++) {
        for (std::size_t c = 0; c < 2; c++) {
          const BoutReal weight =
              (a == 1 ? u : 1 - u) * (b == 1 ? v : 1 - v) * (c == 1 ? w : 1 - w);
          if (weight != 0.0) {
            result += weight * at(t, i + a, j + b, k + c);
          }
        }
      }
    }
    return result;
  }
};

#endif // REFLECTION_TABLE_H
