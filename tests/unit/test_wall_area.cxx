#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/hermes_utils.hxx"
#include "../../include/wall_area.hxx"
#include "basis_coordinates.hxx"

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

using namespace bout::globals;

using WallAreaTest = FakeMeshFixture;

// On a grid with no pair of basis vectors orthogonal, the areas of the
// cell faces are those of the parallelograms spanned by the basis vectors
TEST_F(WallAreaTest, NonOrthogonalMetric) {
  const basis_coordinates::Skewed grid;
  auto coords = grid.coordinates(mesh);
  static_cast<FakeMesh*>(mesh)->setCoordinates(coords);

  const BoutReal y_surface = grid.ySurface();
  const BoutReal x_surface = grid.xSurface();
  const Field3D f{0.0};
  const auto i = indexAt(f, mesh->xend, mesh->yend, 0);
  for (const auto& ig : {i.yp(), i.ym(), i.xp(), i.xm()}) {
    EXPECT_NEAR(wall_area::ySurface(*coords, i, ig), y_surface, 1e-12 * y_surface);
    EXPECT_NEAR(wall_area::yPerpendicular(*coords, i, ig), grid.bn() * y_surface,
                1e-12 * y_surface);
    EXPECT_NEAR(wall_area::xSurface(*coords, i, ig), x_surface, 1e-12 * x_surface);
  }
  EXPECT_NEAR(coords->J()[i] * grid.dx * grid.dy * grid.dz, grid.volume(), 1e-12);
}

// Field lines inclined to the target: the area normal to B is b.n times
// the surface area of the target
TEST_F(WallAreaTest, TiltedField) {
  constexpr BoutReal bn = 0.2;
  auto coords = basis_coordinates::tiltedField(mesh, bn);
  static_cast<FakeMesh*>(mesh)->setCoordinates(coords);

  const Field3D f{0.0};
  const auto i = indexAt(f, mesh->xstart, mesh->yend, 0);
  EXPECT_NEAR(wall_area::ySurface(*coords, i, i.yp()), 1.0, 1e-12);
  EXPECT_NEAR(wall_area::yPerpendicular(*coords, i, i.yp()), bn, 1e-12);
  EXPECT_NEAR(coords->J()[i], bn, 1e-12); // Cell volume
}
