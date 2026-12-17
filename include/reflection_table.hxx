#pragma once
#ifndef REFLECTION_TABLE_H
#define REFLECTION_TABLE_H

#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <string>
#include <vector>

/// Fast reflection of ions or neutrals at a wall, averaged over the
/// particles that reach it.
///
/// The table is made by scripts/trim_reflection_table.py from a
/// surface-reflection file of the TRIM database used by EIRENE (for
/// example D on C). For incident particles of temperature T [eV] it gives
///
///   fraction  R_N, the fraction of the incident particles that come back
///             as fast neutrals
///   energy    R_E, the energy those carry, per incident particle,
///             divided by T
///
/// as functions of T, of the sheath potential drop times the charge,
/// divided by T (S; zero for neutrals and for ions that reach the wall
/// across the magnetic field) and of the flow speed along the wall
/// divided by sqrt(2 T / m) (M). The incident particles are those of a
/// Maxwellian with the flow M along the wall that move towards the wall;
/// the sheath adds S T to the energy of their motion along the normal.
/// Their mean energy is (2 + S + M^2) T. This is the average of the
/// advanced fluid neutral (AFN) model of SOLPS-ITER (Horsten et al.,
/// Nucl. Fusion 57 (2017) 116043).
///
/// Between entries the values are linear in log T, S and M. Outside the
/// table the nearest entry is used.
///
/// File format: lines starting with '#' are comments; then the numbers
/// of entries nT nS nM; the T values [eV], the S values, the M values
/// (each increasing); nT * nS * nM values of R_N and then of R_E, with
/// M varying fastest and T slowest.
class ReflectionTable {
public:
  /// What comes back per incident particle
  struct Reflection {
    BoutReal fraction; ///< Fraction of the incident particles reflected fast
    BoutReal energy;   ///< Energy of those per incident particle, divided by T
  };

  ReflectionTable() = default;

  explicit ReflectionTable(const std::string& path) : path(path) {
    std::ifstream file(path);
    if (!file) {
      throw BoutException("Reflection table '{}' cannot be opened", path);
    }
    // Skip comment lines and blank lines
    while (file >> std::ws and file.peek() == '#') {
      std::string line;
      std::getline(file, line);
    }
    long nt = 0, ns = 0, nm = 0;
    file >> nt >> ns >> nm;
    if (!file or nt < 2 or ns < 1 or nm < 1) {
      throw BoutException("Reflection table '{}': the first line must give the number "
                          "of temperatures (at least 2), sheath drops and Mach numbers",
                          path);
    }
    logT = readAxis(file, nt, "temperature");
    S = readAxis(file, ns, "sheath drop");
    M = readAxis(file, nm, "Mach number");
    if (logT.front() <= 0.0) {
      throw BoutException("Reflection table '{}': temperatures must be positive", path);
    }
    for (auto& v : logT) {
      v = std::log(v);
    }
    const std::size_t n = logT.size() * S.size() * M.size();
    rn = readValues(file, n, "R_N");
    re = readValues(file, n, "R_E");
    for (std::size_t k = 0; k < n; k++) {
      if (not(rn[k] >= 0.0 and rn[k] <= 1.0)) {
        throw BoutException("Reflection table '{}': R_N must be between 0 and 1 ({})",
                            path, rn[k]);
      }
      if (not(re[k] >= 0.0)) {
        throw BoutException("Reflection table '{}': R_E must not be negative ({})", path,
                            re[k]);
      }
    }
    double extra = 0.0;
    if (file >> extra) {
      throw BoutException("Reflection table '{}': more values than the first line says",
                          path);
    }
  }

  bool empty() const { return rn.empty(); }

  /// File the table was read from
  const std::string& source() const { return path; }

  /// R_N and R_E for temperature T [eV], sheath drop times charge over T
  /// (sheath) and Mach number of the flow along the wall (mach)
  Reflection lookup(BoutReal T_eV, BoutReal sheath, BoutReal mach) const {
    if (empty()) {
      throw BoutException("Reflection table: lookup in an empty table");
    }
    std::size_t i = 0, j = 0, k = 0;
    const BoutReal u = place(logT, std::log(std::max(T_eV, 1e-30)), i);
    const BoutReal v = place(S, sheath, j);
    const BoutReal w = place(M, mach, k);
    return {blend(rn, i, j, k, u, v, w), blend(re, i, j, k, u, v, w)};
  }

private:
  std::string path;
  std::vector<BoutReal> logT, S, M;
  std::vector<BoutReal> rn, re; ///< [T][S][M], M fastest

  std::vector<BoutReal> readAxis(std::ifstream& file, long n, const char* name) const {
    std::vector<BoutReal> axis = readValues(file, static_cast<std::size_t>(n), name);
    for (std::size_t k = 1; k < axis.size(); k++) {
      if (not(axis[k] > axis[k - 1])) {
        throw BoutException("Reflection table '{}': the {} values must increase", path,
                            name);
      }
    }
    return axis;
  }

  std::vector<BoutReal> readValues(std::ifstream& file, std::size_t n,
                                   const char* name) const {
    std::vector<BoutReal> values(n);
    for (auto& v : values) {
      if (!(file >> v) or !std::isfinite(v)) {
        throw BoutException(
            "Reflection table '{}': fewer {} values than the first line says", path,
            name);
      }
    }
    return values;
  }

  /// Lower index and weight of the upper entry for x on an increasing axis.
  /// Outside the axis the weight is 0 or 1, i.e. the nearest entry.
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
