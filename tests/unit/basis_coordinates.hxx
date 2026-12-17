#pragma once
#ifndef BASIS_COORDINATES_H
#define BASIS_COORDINATES_H

#include <bout/coordinates.hxx>
#include <bout/field2d.hxx>
#include <bout/paralleltransform.hxx>

#include <array>
#include <cmath>
#include <cstddef>
#include <memory>

/// Constant, possibly non-orthogonal metrics for unit tests, made from the
/// Cartesian components of the covariant basis vectors e_x, e_y, e_z
namespace basis_coordinates {

using Vec3 = std::array<BoutReal, 3>;

inline BoutReal dot(const Vec3& a, const Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline Vec3 cross(const Vec3& a, const Vec3& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

inline BoutReal norm(const Vec3& a) { return std::sqrt(dot(a, a)); }

/// Coordinates with basis vectors ex, ey, ez and grid spacings dx, dy, dz.
/// The Jacobian is ex . (ey x ez); the contravariant metric is made from
/// the dual basis e^x = (ey x ez) / J etc.
inline std::shared_ptr<Coordinates> make(Mesh* mesh, const Vec3& ex, const Vec3& ey,
                                         const Vec3& ez, BoutReal dx, BoutReal dy,
                                         BoutReal dz) {
  const std::array<Vec3, 3> e{ex, ey, ez};
  const BoutReal J = dot(ex, cross(ey, ez));
  std::array<Vec3, 3> dual{cross(ey, ez), cross(ez, ex), cross(ex, ey)};
  for (auto& v : dual) {
    for (auto& component : v) {
      component /= J;
    }
  }
  auto co = [&](std::size_t i, std::size_t j) { return Field2D{dot(e[i], e[j]), mesh}; };
  auto contra = [&](std::size_t i, std::size_t j) {
    return Field2D{dot(dual[i], dual[j]), mesh};
  };
  auto coords = std::make_shared<Coordinates>(
      mesh, Field2D{dx, mesh}, Field2D{dy, mesh}, Field2D{dz, mesh}, Field2D{J, mesh},
      Field2D{1.0, mesh}, contra(0, 0), contra(1, 1), contra(2, 2), contra(0, 1),
      contra(0, 2), contra(1, 2), co(0, 0), co(1, 1), co(2, 2), co(0, 1), co(0, 2),
      co(1, 2), Field2D{0.0, mesh}, Field2D{0.0, mesh});
  coords->setParallelTransform(std::make_unique<ParallelTransformIdentity>(*mesh));
  return coords;
}

/// Field lines at angle acos(b.n) to the normal of the targets (surfaces
/// of constant y), with unit spacings and unit basis vectors. e_y is along
/// the field. Target surface area 1, area normal to B and cell volume b.n
inline std::shared_ptr<Coordinates> tiltedField(Mesh* mesh, BoutReal bn) {
  const BoutReal sin_angle = std::sqrt(1. - bn * bn);
  return make(mesh, {1, 0, 0}, {0, bn, sin_angle}, {0, 0, 1}, 1, 1, 1);
}

/// A grid on which no pair of basis vectors is orthogonal, with the exact
/// areas of its cell faces and its cell volume
struct Skewed {
  Vec3 ex{1.3, 0.2, -0.1};
  Vec3 ey{0.4, 0.9, 1.7};
  Vec3 ez{-0.3, 0.25, 0.8};
  BoutReal dx{0.3}, dy{0.7}, dz{1.1};

  std::shared_ptr<Coordinates> coordinates(Mesh* mesh) const {
    return make(mesh, ex, ey, ez, dx, dy, dz);
  }
  /// Face of constant y (target), spanned by e_z dz and e_x dx
  BoutReal ySurface() const { return norm(cross(ez, ex)) * dx * dz; }
  /// Cosine of the angle between e_y (along B) and the normal of that face
  BoutReal bn() const {
    const Vec3 n = cross(ez, ex);
    return std::abs(dot(ey, n)) / (norm(ey) * norm(n));
  }
  /// Face of constant x (SOL or PFR wall), spanned by e_y dy and e_z dz
  BoutReal xSurface() const { return norm(cross(ey, ez)) * dy * dz; }
  BoutReal volume() const { return dot(ex, cross(ey, ez)) * dx * dy * dz; }
};

} // namespace basis_coordinates

#endif // BASIS_COORDINATES_H
