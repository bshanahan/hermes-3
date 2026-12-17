
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/neutral_boundary.hxx"
#include "basis_coordinates.hxx"

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

#include <bout/constants.hxx>

#include <cmath>
#include <fstream>
#include <string>
#include <vector>

// Reuse the "standard" fixture for FakeMesh
using NeutralBoundaryTest = FakeMeshFixture;

namespace {
/// Apply neutral_boundary to a neutral species "d" with uniform
/// (normalised) density and temperature, and return the energy source
Field3D neutralBoundaryEnergySource(Options& options, BoutReal density,
                                    BoutReal temperature) {
  NeutralBoundary component("d", options, nullptr);

  Options state;
  state["species"]["d"]["AA"] = 2.0;
  state["species"]["d"]["density"] = density;
  state["species"]["d"]["temperature"] = temperature;
  state["species"]["d"]["pressure"] = density * temperature;

  component.transform(state);

  return get<Field3D>(state["species"]["d"]["energy_source"]);
}

enum class Wall { target, sol, pfr };

/// Cells next to the given wall
std::vector<Ind3D> wallCells(const Field3D& f, Wall wall) {
  std::vector<Ind3D> cells;
  if (wall == Wall::target) {
    for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
      for (int jz = 0; jz < mesh->LocalNz; jz++) {
        cells.push_back(indexAt(f, r.ind, mesh->ystart, jz));
      }
    }
    for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
      for (int jz = 0; jz < mesh->LocalNz; jz++) {
        cells.push_back(indexAt(f, r.ind, mesh->yend, jz));
      }
    }
  } else {
    const int ix = (wall == Wall::sol) ? mesh->xend : mesh->xstart;
    for (int iy = 0; iy < mesh->LocalNy; iy++) {
      for (int iz = 0; iz < mesh->LocalNz; iz++) {
        cells.push_back(indexAt(f, ix, iy, iz));
      }
    }
  }
  return cells;
}

/// With only thermal reflection (fast reflection fraction 0), incident
/// neutrals carry 2 T per particle to the wall and thermally reflected
/// neutrals carry T_FC back. The energy source therefore vanishes for
/// T_FC = 2 T, is a sink below and a source above. This checks that the
/// value of thermal_refl_temperature is used at the given wall.
void checkThermalReflTemperature(Wall wall) {
  constexpr BoutReal Tnorm = 2.0; // eV
  constexpr BoutReal Nn = 1.0;
  constexpr BoutReal Tn = 1.5; // Normalised, i.e. 3 eV, so T_FC = 2 T is 6 eV

  for (const BoutReal T_FC : {5.0, 6.0, 7.0}) {
    Options options;
    options["units"]["eV"] = Tnorm;
    auto& d = options["d"];
    switch (wall) {
    case Wall::target:
      d["target_fast_refl_fraction"] = 0.0;
      break;
    case Wall::sol:
      d["neutral_boundary_lower_y"] = false;
      d["neutral_boundary_upper_y"] = false;
      d["neutral_boundary_sol"] = true;
      d["sol_fast_refl_fraction"] = 0.0;
      break;
    case Wall::pfr:
      d["neutral_boundary_lower_y"] = false;
      d["neutral_boundary_upper_y"] = false;
      d["neutral_boundary_pfr"] = true;
      d["pfr_fast_refl_fraction"] = 0.0;
      break;
    }
    d["thermal_refl_temperature"] = T_FC;

    const Field3D source = neutralBoundaryEnergySource(options, Nn, Tn);

    const auto cells = wallCells(source, wall);
    ASSERT_FALSE(cells.empty());
    for (const auto& i : cells) {
      if (T_FC < 6.0) {
        EXPECT_LT(source[i], 0.0) << "T_FC = " << T_FC;
      } else if (T_FC > 6.0) {
        EXPECT_GT(source[i], 0.0) << "T_FC = " << T_FC;
      } else {
        EXPECT_NEAR(source[i], 0.0, 1e-12) << "T_FC = " << T_FC;
      }
    }
  }
}

/// Heat flux to a wall with the default reflection parameters (energy
/// reflection factor 0.75, fast reflection fraction 0.8, T_FC = 3 eV)
BoutReal defaultHeatFlux(BoutReal Nn, BoutReal Tn, BoutReal AA, BoutReal Tnorm) {
  const BoutReal v_th = 0.25 * std::sqrt(8 * Tn / (PI * AA));
  const BoutReal T_FC = 3.0 / Tnorm;
  return 2 * Nn * Tn * v_th - (0.75 * 0.8) * 2 * Nn * Tn * v_th
         - (1 - 0.8) * T_FC * Nn * v_th;
}

/// Write a reflection table with two temperatures (1 and 100 eV), one
/// sheath drop and one Mach number, and return its path
std::string writeTable(const std::string& name, BoutReal rn_1eV, BoutReal rn_100eV,
                       BoutReal re_1eV, BoutReal re_100eV) {
  const std::string path =
      ::testing::TempDir() + "hermes_neutral_boundary_" + name + ".dat";
  std::ofstream file(path);
  file << "# test table\n2 1 1\n1 100\n0\n0\n"
       << rn_1eV << " " << rn_100eV << "\n"
       << re_1eV << " " << re_100eV << "\n";
  return path;
}

std::string wallName(Wall wall) {
  switch (wall) {
  case Wall::target:
    return "target";
  case Wall::sol:
    return "sol";
  case Wall::pfr:
    return "pfr";
  }
  return "";
}

/// Options applying neutral_boundary only to the given wall
Options wallOptions(Wall wall, BoutReal Tnorm) {
  Options options;
  options["units"]["eV"] = Tnorm;
  auto& d = options["d"];
  if (wall != Wall::target) {
    d["neutral_boundary_lower_y"] = false;
    d["neutral_boundary_upper_y"] = false;
    d[std::string("neutral_boundary_") + wallName(wall)] = true;
  }
  return options;
}

/// A table with the same values at every temperature gives the same
/// energy source as the constants it stands for: R_N is the fast
/// reflection fraction and R_E = 2 * energy factor * fraction
void checkUniformTable(Wall wall, bool table_for_all_walls) {
  constexpr BoutReal Tnorm = 3.0;
  constexpr BoutReal Nn = 0.7;
  constexpr BoutReal Tn = 1.3;
  constexpr BoutReal fraction = 0.6;
  constexpr BoutReal factor = 0.7;
  const std::string name = wallName(wall);

  Options constants = wallOptions(wall, Tnorm);
  constants["d"][name + "_fast_refl_fraction"] = fraction;
  constants["d"][name + "_energy_refl_factor"] = factor;
  const Field3D source_constants = neutralBoundaryEnergySource(constants, Nn, Tn);

  Options table = wallOptions(wall, Tnorm);
  const std::string path =
      writeTable(name, fraction, fraction, 2 * factor * fraction, 2 * factor * fraction);
  table["d"][table_for_all_walls ? std::string("reflection_table")
                                 : name + "_reflection_table"] = path;
  const Field3D source_table = neutralBoundaryEnergySource(table, Nn, Tn);

  const auto cells = wallCells(source_table, wall);
  ASSERT_FALSE(cells.empty());
  for (const auto& i : cells) {
    EXPECT_LT(source_constants[i], 0.0);
  }
  for (const auto& i : source_table.getRegion("RGN_NOBNDRY")) {
    EXPECT_NEAR(source_table[i], source_constants[i],
                1e-12 * std::abs(source_constants[i]));
  }
}
} // namespace

// Without the option, thermally reflected neutrals have the Franck-Condon
// temperature of 3 eV that was previously hardcoded
TEST_F(NeutralBoundaryTest, DefaultThermalReflTemperature) {
  constexpr BoutReal Tnorm = 5.0; // eV
  constexpr BoutReal Nn = 1.2;
  constexpr BoutReal Tn = 0.4; // Normalised
  constexpr BoutReal AA = 2.0;

  Options options_default;
  options_default["units"]["eV"] = Tnorm;
  const Field3D source_default = neutralBoundaryEnergySource(options_default, Nn, Tn);

  Options options_set;
  options_set["units"]["eV"] = Tnorm;
  options_set["d"]["thermal_refl_temperature"] = 3.0;
  const Field3D source_set = neutralBoundaryEnergySource(options_set, Nn, Tn);

  // Heat flux to the targets with the default reflection parameters
  // (energy reflection factor 0.75, fast reflection fraction 0.8) and
  // T_FC = 3 eV. The fake mesh has a unit metric, so the energy source
  // in the cell next to the target is minus this heat flux.
  const BoutReal v_th = 0.25 * std::sqrt(8 * Tn / (PI * AA));
  const BoutReal T_FC = 3.0 / Tnorm;
  const BoutReal q = 2 * Nn * Tn * v_th - (0.75 * 0.8) * 2 * Nn * Tn * v_th
                     - (1 - 0.8) * T_FC * Nn * v_th;

  const auto cells = wallCells(source_default, Wall::target);
  ASSERT_FALSE(cells.empty());
  for (const auto& i : cells) {
    EXPECT_NEAR(source_default[i], -q, 1e-12 * std::abs(q));
  }

  // Setting the default value explicitly gives the same result everywhere
  for (const auto& i : source_default.getRegion("RGN_ALL")) {
    EXPECT_EQ(source_default[i], source_set[i]);
  }
}

TEST_F(NeutralBoundaryTest, ThermalReflTemperatureTarget) {
  checkThermalReflTemperature(Wall::target);
}

TEST_F(NeutralBoundaryTest, ThermalReflTemperatureSOL) {
  checkThermalReflTemperature(Wall::sol);
}

TEST_F(NeutralBoundaryTest, ThermalReflTemperaturePFR) {
  // The PFR boundary is only applied where Y is not periodic
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  checkThermalReflTemperature(Wall::pfr);
}

TEST_F(NeutralBoundaryTest, UniformTableTarget) {
  checkUniformTable(Wall::target, false);
  checkUniformTable(Wall::target, true);
}

TEST_F(NeutralBoundaryTest, UniformTableSOL) {
  checkUniformTable(Wall::sol, false);
  checkUniformTable(Wall::sol, true);
}

TEST_F(NeutralBoundaryTest, UniformTablePFR) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  checkUniformTable(Wall::pfr, false);
  checkUniformTable(Wall::pfr, true);
}

// The table is read at the temperature of the neutrals at the wall [eV]
TEST_F(NeutralBoundaryTest, TableAtWallTemperature) {
  constexpr BoutReal Tnorm = 2.0; // eV
  constexpr BoutReal Nn = 1.1;
  constexpr BoutReal Tn = 5.0; // Normalised: 10 eV, half way from 1 to 100 eV in log T
  constexpr BoutReal AA = 2.0;

  Options options;
  options["units"]["eV"] = Tnorm;
  options["d"]["target_reflection_table"] = writeTable("temperature", 0.2, 0.6, 0.5, 1.0);
  const Field3D source = neutralBoundaryEnergySource(options, Nn, Tn);

  // R_N = 0.4 and R_E = 0.75 at 10 eV
  const BoutReal v_th = 0.25 * std::sqrt(8 * Tn / (PI * AA));
  const BoutReal T_FC = 3.0 / Tnorm;
  const BoutReal q = (2 - 0.75) * Nn * Tn * v_th - (1 - 0.4) * T_FC * Nn * v_th;

  const auto cells = wallCells(source, Wall::target);
  ASSERT_FALSE(cells.empty());
  for (const auto& i : cells) {
    EXPECT_NEAR(source[i], -q, 1e-12 * std::abs(q));
  }
}

// A wall with a table cannot also have the constants
TEST_F(NeutralBoundaryTest, TableAndConstants) {
  const std::string path = writeTable("conflict", 0.5, 0.5, 0.5, 0.5);
  for (const std::string constant :
       {"target_fast_refl_fraction", "target_energy_refl_factor"}) {
    Options options;
    options["units"]["eV"] = 1.0;
    options["d"]["reflection_table"] = path;
    options["d"][constant] = 0.5;
    EXPECT_THROW(NeutralBoundary("d", options, nullptr), BoutException) << constant;
  }
  // Constants of a wall without a table are allowed
  Options options;
  options["units"]["eV"] = 1.0;
  options["d"]["target_reflection_table"] = path;
  options["d"]["sol_fast_refl_fraction"] = 0.5;
  EXPECT_NO_THROW(NeutralBoundary("d", options, nullptr));
}

// Neutrals reach the targets over the surface area of the target, which
// is 1/b.n times the area normal to B
TEST_F(NeutralBoundaryTest, TargetSurfaceArea) {
  constexpr BoutReal bn = 0.25;
  static_cast<FakeMesh*>(mesh)->setCoordinates(basis_coordinates::tiltedField(mesh, bn));
  constexpr BoutReal Tnorm = 5.0, Nn = 1.2, Tn = 0.4, AA = 2.0;

  Options options;
  options["units"]["eV"] = Tnorm;
  const Field3D source = neutralBoundaryEnergySource(options, Nn, Tn);

  Options projected;
  projected["units"]["eV"] = Tnorm;
  projected["d"]["neutral_boundary_target_surface_area"] = false;
  const Field3D source_projected = neutralBoundaryEnergySource(projected, Nn, Tn);

  // Target surface area 1, area normal to B and cell volume b.n
  const BoutReal q = defaultHeatFlux(Nn, Tn, AA, Tnorm);
  const auto cells = wallCells(source, Wall::target);
  ASSERT_FALSE(cells.empty());
  for (const auto& i : cells) {
    EXPECT_NEAR(source[i], -q / bn, 1e-12 * q / bn);
    EXPECT_NEAR(source_projected[i], -q, 1e-12 * q);
  }
}

// At the SOL and PFR walls the heat flux acts on the exact area of the
// cell face, also on a non-orthogonal grid
TEST_F(NeutralBoundaryTest, WallSurfaceArea) {
  const basis_coordinates::Skewed grid;
  static_cast<FakeMesh*>(mesh)->setCoordinates(grid.coordinates(mesh));
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0; // PFR wall at inner X
  constexpr BoutReal Tnorm = 5.0, Nn = 1.2, Tn = 0.4, AA = 2.0;
  const BoutReal expected =
      -defaultHeatFlux(Nn, Tn, AA, Tnorm) * grid.xSurface() / grid.volume();

  for (const Wall wall : {Wall::sol, Wall::pfr}) {
    Options options = wallOptions(wall, Tnorm);
    const Field3D source = neutralBoundaryEnergySource(options, Nn, Tn);
    const auto cells = wallCells(source, wall);
    ASSERT_FALSE(cells.empty());
    for (const auto& i : cells) {
      EXPECT_NEAR(source[i], expected, 1e-12 * std::abs(expected)) << wallName(wall);
    }
  }
}

// Neutrals absorbed by a pump (recycling) are not reflected: the heat flux
// acts only on the rest. The fraction is read in the guard cells.
TEST_F(NeutralBoundaryTest, PumpedNeutralsNotReflected) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0; // PFR wall at inner X
  constexpr BoutReal Tnorm = 5.0, Nn = 1.2, Tn = 0.4;
  constexpr BoutReal absorbed = 0.3;

  for (const Wall wall : {Wall::target, Wall::sol, Wall::pfr}) {
    Options options = wallOptions(wall, Tnorm);
    const Field3D source = neutralBoundaryEnergySource(options, Nn, Tn);

    // The fraction in the guard cells only
    Field3D fraction{0.0};
    BOUT_FOR(i, fraction.getRegion("RGN_GUARDS")) { fraction[i] = absorbed; }

    NeutralBoundary component("d", options, nullptr);
    Options state;
    state["species"]["d"]["AA"] = 2.0;
    state["species"]["d"]["density"] = Nn;
    state["species"]["d"]["temperature"] = Tn;
    state["species"]["d"]["pressure"] = Nn * Tn;
    state["species"]["d"]["pump_absorbed_fraction"] = fraction;
    component.transform(state);
    const Field3D source_pumped = get<Field3D>(state["species"]["d"]["energy_source"]);

    const auto cells = wallCells(source, wall);
    ASSERT_FALSE(cells.empty());
    for (const auto& i : cells) {
      EXPECT_LT(source[i], 0.0) << wallName(wall);
      EXPECT_NEAR(source_pumped[i], (1 - absorbed) * source[i],
                  1e-12 * std::abs(source[i]))
          << wallName(wall);
    }
  }
}
