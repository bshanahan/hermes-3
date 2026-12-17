
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/recycling.hxx"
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
#include <bout/field_factory.hxx> // For generating functions

#include <cmath>
#include <fstream>
#include <memory>
#include <string>
#include <utility>

// Reuse the "standard" fixture for FakeMesh
using RecyclingTest = FakeMeshFixture;

// Increase velocity, pressure and temperature
// and check that recycled density and energy sources increase
TEST_F(RecyclingTest, RecycleSourceChange) {
  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;

  Options state1;
  Options state2;

  state1["species"]["d+"]["AA"] = 2.0;
  state1["species"]["d+"]["density"] = 1.0;

  state1["species"]["d"]["AA"] = 2.0;
  state1["species"]["d"]["density"] = 1.0;
  state1["species"]["d"]["velocity"] = 1.0;
  state1["species"]["d"]["temperature"] = 1.0;
  state1["species"]["d"]["pressure"] = 1.0;

  state2 = state1.copy();
  state1["species"]["d+"]["velocity"] = 1.0;
  state1["species"]["d+"]["temperature"] = 1.0;
  state1["species"]["d+"]["pressure"] = 1.0;

  state2["species"]["d+"]["velocity"] = 2.0;
  state2["species"]["d+"]["pressure"] = 2.0;
  state2["species"]["d+"]["temperature"] = 2.0;

  Recycling component("test", options, nullptr);
  component.declareAllSpecies({"d+", "d"});
  component.transform(state1);
  component.transform(state2);

  Field3D density_source1 = state1["species"]["d"]["density_source"];
  Field3D density_source2 = state2["species"]["d"]["density_source"];

  Field3D energy_source1 = state1["species"]["d"]["energy_source"];
  Field3D energy_source2 = state2["species"]["d"]["energy_source"];

  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {

      auto i = indexAt(density_source1, r.ind, mesh->yend, jz);

      ASSERT_GT(density_source2[i], density_source1[i]);
      ASSERT_GT(energy_source2[i], energy_source1[i]);
    }
  }
}

// Test that enabling the pump leads to a non-zero pump neutral sink
// on targets
TEST_F(RecyclingTest, TargetPumpSource) {
  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;
  options["d+"]["neutral_pump"] = true;
  options["d+"]["pump_recycle_multiplier"] = 0.5;
  options["d+"]["diagnose"] = true;
  options["d"]["diagnose"] = true;

  Options state;

  state["species"]["d+"]["AA"] = 2.0;
  state["species"]["d+"]["density"] = 1.0;
  state["species"]["d+"]["velocity"] = 1.0;
  state["species"]["d+"]["temperature"] = 1.0;
  state["species"]["d+"]["pressure"] = 1.0;

  state["species"]["d"]["AA"] = 2.0;
  state["species"]["d"]["density"] = 1.0;
  state["species"]["d"]["velocity"] = 1.0;
  state["species"]["d"]["temperature"] = 1.0;
  state["species"]["d"]["pressure"] = 1.0;

  static_cast<FakeMesh*>(mesh)->setGridDataSource(
      new FakeGridDataSource({{"is_pump", 1.0}}));

  Recycling component("test", options, nullptr);
  component.declareAllSpecies({"d+", "d"});
  component.transform(state);

  Options outputs = {
      {"Tnorm", 1.0},
      {"Nnorm", 1.0},
      {"Omega_ci", 1.0},
  };

  component.outputVars(outputs);

  ASSERT_TRUE(outputs.isSet("Sd_pump"));
  ASSERT_TRUE(outputs.isSet("Ed_pump"));

  auto pump_density_source = get<Field3D>(outputs["Sd_pump"]);
  auto pump_energy_source = get<Field3D>(outputs["Ed_pump"]);
  auto is_pump = get<Field3D>(outputs["is_pump"]);

  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {

      auto i = indexAt(pump_density_source, r.ind, mesh->yend, jz);

      ASSERT_LT(pump_density_source[i], 0.0);
      ASSERT_LT(pump_energy_source[i], 0.0);
    }
  }
}

// Test SOL and PFR wall recycling with a neutral pump.
// if is_sol=true, flow is towards SOL wall, else PFR wall.
TEST_F(RecyclingTest, WallPumpRecycling) {
  auto* fake_mesh = static_cast<FakeMesh*>(mesh);
  fake_mesh->setGridDataSource(new FakeGridDataSource({{"is_pump", 1.0}}));
  // No closed field lines, so the inner X edge is a PFR wall
  fake_mesh->ix_separatrix = 0;

  for (const bool is_sol : {true, false}) {
    Options options;
    options["units"]["eV"] = 1.0;
    options["test"]["species"] = "d+";
    options["d+"]["recycle_as"] = "d";
    options["d+"]["sol_recycle"] = is_sol;
    options["d+"]["pfr_recycle"] = !is_sol;
    options["d+"]["neutral_pump"] = true;
    options["d+"]["pump_recycle_multiplier"] = 0.5;
    options["d+"]["diagnose"] = true;

    const BoutReal outflow = is_sol ? 1.0 : -1.0;
    Options state;
    state["species"]["d+"]["density"] = 1.0;
    state["species"]["d+"]["velocity"] = 1.0;
    state["species"]["d+"]["temperature"] = 1.0;
    state["species"]["d+"]["particle_flow_xlow"] = Field3D{outflow};
    state["species"]["d+"]["energy_flow_xlow"] = Field3D{outflow};

    state["species"]["d"]["AA"] = 2.0;
    state["species"]["d"]["density"] = 1.0;
    state["species"]["d"]["temperature"] = 1.0;
    state["species"]["d"]["pressure"] = 1.0;

    Recycling component("test", options, nullptr);
    component.declareAllSpecies({"d+", "d"});
    component.transform(state);

    Options outputs = {
        {"Tnorm", 1.0},
        {"Nnorm", 1.0},
        {"Omega_ci", 1.0},
    };
    component.outputVars(outputs);

    const char* region = is_sol ? "SOL" : "PFR";
    ASSERT_TRUE(outputs.isSet("Sd_wall_recycle")) << region;
    ASSERT_TRUE(outputs.isSet("Ed_wall_recycle")) << region;
    ASSERT_TRUE(outputs.isSet("Sd_pump")) << region;
    ASSERT_TRUE(outputs.isSet("Ed_pump")) << region;

    auto wall_density_source = get<Field3D>(outputs["Sd_wall_recycle"]);
    auto wall_energy_source = get<Field3D>(outputs["Ed_wall_recycle"]);
    auto pump_density_source = get<Field3D>(outputs["Sd_pump"]);
    auto pump_energy_source = get<Field3D>(outputs["Ed_pump"]);

    const int ix = is_sol ? mesh->xend : mesh->xstart;
    for (int iy = 0; iy < mesh->LocalNy; iy++) {
      for (int iz = 0; iz < mesh->LocalNz; iz++) {
        ASSERT_GT(wall_density_source(ix, iy, iz), 0.0) << region;
        ASSERT_GT(wall_energy_source(ix, iy, iz), 0.0) << region;
        ASSERT_LT(pump_density_source(ix, iy, iz), 0.0) << region;
        ASSERT_LT(pump_energy_source(ix, iy, iz), 0.0) << region;
      }
    }
  }
}

namespace {
/// Reflection table, independent of T (1 and 100 eV), linear in S (0, 4)
/// and M (0, 2), so that its interpolation is exact:
///   R_N = 0.1 + 0.05 S + 0.1 M,  R_E = 0.5 + 0.25 S + 0.2 M
std::string writeLinearTable(const std::string& name) {
  const std::string path = ::testing::TempDir() + "hermes_recycling_" + name + ".dat";
  std::ofstream file(path);
  file << "# test table\n2 2 2\n1 100\n0 4\n0 2\n"
       << "0.1 0.3 0.3 0.5\n0.1 0.3 0.3 0.5\n"
       << "0.5 0.9 1.5 1.9\n0.5 0.9 1.5 1.9\n";
  return path;
}

BoutReal linearRN(BoutReal S, BoutReal M) { return 0.1 + 0.05 * S + 0.1 * M; }
BoutReal linearRE(BoutReal S, BoutReal M) { return 0.5 + 0.25 * S + 0.2 * M; }

/// Uniform d+ ions flowing to the upper target and d neutrals, with the
/// sheath potential drop set everywhere
Options ionState(BoutReal ti, BoutReal vi, BoutReal charge, BoutReal drop,
                 bool with_drop = true) {
  Options state;
  state["species"]["d+"]["AA"] = 2.0;
  state["species"]["d+"]["charge"] = charge;
  state["species"]["d+"]["density"] = 1.0;
  state["species"]["d+"]["velocity"] = vi;
  state["species"]["d+"]["temperature"] = ti;
  state["species"]["d+"]["pressure"] = ti;

  state["species"]["d"]["AA"] = 2.0;
  state["species"]["d"]["density"] = 1.0;
  state["species"]["d"]["velocity"] = 0.0;
  state["species"]["d"]["temperature"] = 1.0;
  state["species"]["d"]["pressure"] = 1.0;

  if (with_drop) {
    state["species"]["e"]["sheath_potential_drop"] = Field3D{drop};
  }
  return state;
}
} // namespace

// With a table at the targets, a fraction R_N of the recycled ions comes
// back with energy R_E * T_i each, the rest with the recycling energy
TEST_F(RecyclingTest, TargetReflectionTableUniform) {
  const std::string path = ::testing::TempDir() + "hermes_recycling_uniform.dat";
  {
    std::ofstream file(path);
    file << "2 1 1\n1 100\n0\n0\n0.3 0.3\n1.2 1.2\n";
  }
  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;
  options["d+"]["target_reflection_table"] = path;

  Options state = ionState(2.0, 1.0, 1.0, 0.0);
  Recycling component("test", options, nullptr);
  component.declareAllSpecies({"d+", "d", "e"});
  component.transform(state);

  const Field3D density_source = state["species"]["d"]["density_source"];
  const Field3D energy_source = state["species"]["d"]["energy_source"];

  // Unit metric: flux 1 through area 1 into volume 1; recycling energy 3 eV
  const BoutReal expected = 1.2 * 2.0 + (1 - 0.3) * 3.0;
  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {
      auto i = indexAt(energy_source, r.ind, mesh->yend, jz);
      EXPECT_NEAR(density_source[i], 1.0, 1e-12);
      EXPECT_NEAR(energy_source[i], expected, 1e-12);
    }
  }
}

// The sheath drop times the charge, over T_i, and the part of the
// parallel flow along the target set the incident ions of the table
TEST_F(RecyclingTest, TargetReflectionTableSheathAndFlow) {
  // Field lines at b.n = 1/2 to the target: area normal to B 1, target
  // surface area 2, cell volume 2
  auto coords = std::make_shared<Coordinates>(
      mesh, Field2D{1.0}, Field2D{1.0}, Field2D{1.0}, Field2D{2.0}, Field2D{1.0},
      Field2D{1.0}, Field2D{1.0}, Field2D{1.0}, Field2D{0.0}, Field2D{0.0}, Field2D{0.0},
      Field2D{1.0}, Field2D{4.0}, Field2D{1.0}, Field2D{0.0}, Field2D{0.0}, Field2D{0.0},
      Field2D{0.0}, Field2D{0.0});
  static_cast<FakeMesh*>(mesh)->setCoordinates(coords);

  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;
  options["d+"]["reflection_table"] = writeLinearTable("sheath");

  const BoutReal ti = 1.0, vi = 2.0, charge = 2.0, drop = 0.75;
  Options state = ionState(ti, vi, charge, drop);
  Recycling component("test", options, nullptr);
  component.declareAllSpecies({"d+", "d", "e"});
  component.transform(state);

  const Field3D density_source = state["species"]["d"]["density_source"];
  const Field3D energy_source = state["species"]["d"]["energy_source"];

  const BoutReal S = charge * drop / ti;                                 // 1.5
  const BoutReal M = vi * std::sqrt(1 - 0.25) / std::sqrt(2 * ti / 2.0); // sqrt(3)
  const BoutReal flow_per_volume = 1.0 * vi * 1.0 / 2.0;
  const BoutReal expected =
      flow_per_volume * (linearRE(S, M) * ti + (1 - linearRN(S, M)) * 3.0);
  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {
      auto i = indexAt(energy_source, r.ind, mesh->yend, jz);
      EXPECT_NEAR(density_source[i], flow_per_volume, 1e-12);
      EXPECT_NEAR(energy_source[i], expected, 1e-12);
    }
  }
}

// At the SOL and PFR walls the ions arrive across the field: no sheath,
// and their parallel flow is along the wall
TEST_F(RecyclingTest, WallReflectionTable) {
  auto* fake_mesh = static_cast<FakeMesh*>(mesh);
  // No closed field lines, so the inner X edge is a PFR wall
  fake_mesh->ix_separatrix = 0;

  for (const bool is_sol : {true, false}) {
    Options options;
    options["units"]["eV"] = 1.0;
    options["test"]["species"] = "d+";
    options["d+"]["recycle_as"] = "d";
    options["d+"]["sol_recycle"] = is_sol;
    options["d+"]["pfr_recycle"] = !is_sol;
    options["d+"]["reflection_table"] = writeLinearTable("wall");

    const BoutReal ti = 1.0, vi = 2.0;
    const BoutReal outflow = is_sol ? 1.0 : -1.0;
    Options state = ionState(ti, vi, 1.0, 5.0);
    state["species"]["d+"]["particle_flow_xlow"] = Field3D{outflow};
    state["species"]["d+"]["energy_flow_xlow"] = Field3D{outflow};

    Recycling component("test", options, nullptr);
    component.declareAllSpecies({"d+", "d", "e"});
    component.transform(state);

    const Field3D energy_source = state["species"]["d"]["energy_source"];
    const BoutReal M = vi / std::sqrt(2 * ti / 2.0); // 2
    const BoutReal expected = linearRE(0.0, M) * ti + (1 - linearRN(0.0, M)) * 3.0;

    const char* region = is_sol ? "SOL" : "PFR";
    const int ix = is_sol ? mesh->xend : mesh->xstart;
    for (int iy = mesh->ystart; iy <= mesh->yend; iy++) {
      for (int iz = 0; iz < mesh->LocalNz; iz++) {
        EXPECT_NEAR(energy_source(ix, iy, iz), expected, 1e-12) << region;
      }
    }
  }
}

// A wall with a table cannot also have the fast recycling constants, and
// a table at the targets needs the sheath potential drop
TEST_F(RecyclingTest, ReflectionTableErrors) {
  const std::string path = writeLinearTable("errors");
  for (const std::string constant :
       {"target_fast_recycle_fraction", "target_fast_recycle_energy_factor"}) {
    Options options;
    options["units"]["eV"] = 1.0;
    options["test"]["species"] = "d+";
    options["d+"]["recycle_as"] = "d";
    options["d+"]["target_recycle"] = true;
    options["d+"]["reflection_table"] = path;
    options["d+"][constant] = 0.5;
    EXPECT_THROW(Recycling("test", options, nullptr), BoutException) << constant;
  }

  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;
  options["d+"]["target_reflection_table"] = path;
  Options state = ionState(1.0, 1.0, 1.0, 0.0, false);
  Recycling component("test", options, nullptr);
  component.declareAllSpecies({"d+", "d", "e"});
  EXPECT_THROW(component.transform(state), BoutException);
}

namespace {
/// Ions at rest, so nothing is recycled, and uniform d neutrals at a pump
/// with albedo 1/2. Returns the density and energy sources of d.
std::pair<Field3D, Field3D> pumpSources(Options& options, bool walls) {
  static_cast<FakeMesh*>(mesh)->setGridDataSource(
      new FakeGridDataSource({{"is_pump", 1.0}}));
  options["units"]["eV"] = 1.0;
  options["test"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["neutral_pump"] = true;
  options["d+"]["pump_recycle_multiplier"] = 0.5;

  Options state = ionState(1.0, 0.0, 1.0, 0.0, false);
  if (walls) {
    state["species"]["d+"]["particle_flow_xlow"] = Field3D{0.0};
    state["species"]["d+"]["energy_flow_xlow"] = Field3D{0.0};
  }
  Recycling component("test", options, nullptr);
  component.declareAllSpecies({"d+", "d"});
  component.transform(state);
  return {get<Field3D>(state["species"]["d"]["density_source"]),
          get<Field3D>(state["species"]["d"]["energy_source"])};
}

/// Neutrals (n = T = 1, AA = 2) hitting area da of a pump with albedo 1/2
/// next to a cell of the given volume: particle and energy sinks
std::pair<BoutReal, BoutReal> pumpSinks(BoutReal da, BoutReal volume) {
  const BoutReal v_th = 0.25 * std::sqrt(8 / (PI * 2.0));
  return {v_th * da / volume * 0.5, 2.0 * v_th * da / volume * 0.5};
}
} // namespace

// Pumps at the targets absorb the neutrals that reach the surface area of
// the target, 1/b.n times the area normal to B
TEST_F(RecyclingTest, TargetPumpSurfaceArea) {
  constexpr BoutReal bn = 0.25;
  static_cast<FakeMesh*>(mesh)->setCoordinates(basis_coordinates::tiltedField(mesh, bn));

  for (const bool surface : {true, false}) {
    Options options;
    options["d+"]["target_recycle"] = true;
    if (!surface) {
      options["test"]["pump_target_surface_area"] = false;
    }
    const auto [density_source, energy_source] = pumpSources(options, false);

    // Target surface area 1, area normal to B and cell volume b.n
    const auto [particle_sink, energy_sink] = pumpSinks(surface ? 1.0 : bn, bn);
    for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
      for (int jz = 0; jz < mesh->LocalNz; jz++) {
        auto i = indexAt(density_source, r.ind, mesh->yend, jz);
        EXPECT_NEAR(density_source[i], -particle_sink, 1e-12) << surface;
        EXPECT_NEAR(energy_source[i], -energy_sink, 1e-12) << surface;
      }
    }
  }
}

// Pumps at the SOL and PFR walls absorb the neutrals that reach the exact
// area of the cell face, also on a non-orthogonal grid
TEST_F(RecyclingTest, WallPumpSurfaceArea) {
  const basis_coordinates::Skewed grid;
  static_cast<FakeMesh*>(mesh)->setCoordinates(grid.coordinates(mesh));
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0; // PFR wall at inner X

  const auto [particle_sink, energy_sink] = pumpSinks(grid.xSurface(), grid.volume());
  for (const bool is_sol : {true, false}) {
    Options options;
    options["d+"]["sol_recycle"] = is_sol;
    options["d+"]["pfr_recycle"] = !is_sol;
    const auto [density_source, energy_source] = pumpSources(options, true);

    const char* region = is_sol ? "SOL" : "PFR";
    const int ix = is_sol ? mesh->xend : mesh->xstart;
    for (int iy = mesh->ystart; iy <= mesh->yend; iy++) {
      for (int iz = 0; iz < mesh->LocalNz; iz++) {
        EXPECT_NEAR(density_source(ix, iy, iz), -particle_sink, 1e-12) << region;
        EXPECT_NEAR(energy_source(ix, iy, iz), -energy_sink, 1e-12) << region;
      }
    }
  }
}

// The pumps give neutral_boundary the fraction of the incident neutrals
// they absorb, 1 - albedo, in the guard cell beyond each pumped wall face,
// summed over the channels into the neutral species
TEST_F(RecyclingTest, PumpAbsorbedFraction) {
  auto* fake_mesh = static_cast<FakeMesh*>(mesh);
  fake_mesh->setGridDataSource(new FakeGridDataSource({{"is_pump", 1.0}}));
  fake_mesh->ix_separatrix = 0; // PFR wall at inner X

  for (const bool two_channels : {false, true}) {
    Options options;
    options["units"]["eV"] = 1.0;
    options["test"]["species"] = two_channels ? "d+, d2+" : "d+";
    for (const std::string ion : {"d+", "d2+"}) {
      options[ion]["recycle_as"] = "d";
      options[ion]["target_recycle"] = true;
      options[ion]["sol_recycle"] = true;
      options[ion]["pfr_recycle"] = true;
      options[ion]["neutral_pump"] = true;
      options[ion]["pump_recycle_multiplier"] = 0.75;
    }
    Options state = ionState(1.0, 1.0, 1.0, 0.0, false);
    state["species"]["d2+"] = state["species"]["d+"].copy();
    for (const std::string ion : {"d+", "d2+"}) {
      state["species"][ion]["particle_flow_xlow"] = Field3D{0.0};
      state["species"][ion]["energy_flow_xlow"] = Field3D{0.0};
    }

    Recycling component("test", options, nullptr);
    component.declareAllSpecies({"d+", "d2+", "d"});
    component.transform(state);

    const Field3D fraction = state["species"]["d"]["pump_absorbed_fraction"];
    const BoutReal expected = two_channels ? 0.5 : 0.25;
    Field3D reference{0.0};
    for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
      for (int jz = 0; jz < mesh->LocalNz; jz++) {
        reference[indexAt(reference, r.ind, mesh->ystart - 1, jz)] = expected;
      }
    }
    for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
      for (int jz = 0; jz < mesh->LocalNz; jz++) {
        reference[indexAt(reference, r.ind, mesh->yend + 1, jz)] = expected;
      }
    }
    for (int iy = 0; iy < mesh->LocalNy; iy++) {
      for (int iz = 0; iz < mesh->LocalNz; iz++) {
        reference(mesh->xend + 1, iy, iz) = expected;
        reference(mesh->xstart - 1, iy, iz) = expected;
      }
    }
    BOUT_FOR(i, fraction.getRegion("RGN_ALL")) {
      EXPECT_DOUBLE_EQ(fraction[i], reference[i]) << i.x() << " " << i.y();
    }
  }
}

// Without pumps there is no absorbed fraction
TEST_F(RecyclingTest, NoPumpNoAbsorbedFraction) {
  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;
  Options state = ionState(1.0, 1.0, 1.0, 0.0, false);
  Recycling component("test", options, nullptr);
  component.declareAllSpecies({"d+", "d"});
  component.transform(state);
  EXPECT_FALSE(state["species"]["d"].isSet("pump_absorbed_fraction"));
}
