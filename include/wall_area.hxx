#pragma once
#ifndef WALL_AREA_H
#define WALL_AREA_H

#include <bout/coordinates.hxx>
#include <bout/region.hxx>

#include <cmath>

/// Areas of boundary cell faces, between the last domain cell \p i and the
/// guard cell \p ig beyond the face. Metric quantities are averaged over the
/// two cells. Normalised units.
namespace wall_area {

/// Surface area of a face of constant y, such as a divertor target:
/// J |grad y| dx dz = J sqrt(g^22) dx dz. Exact on orthogonal and
/// non-orthogonal grids.
inline BoutReal ySurface(const Coordinates& coord, const Ind3D& i, const Ind3D& ig) {
  return 0.25 * (coord.J()[i] + coord.J()[ig])
         * (std::sqrt(coord.g22()[i]) + std::sqrt(coord.g22()[ig])) * 0.5
         * (coord.dx()[i] + coord.dx()[ig]) * 0.5 * (coord.dz()[i] + coord.dz()[ig]);
}

/// Area of a face of constant y, projected normal to the magnetic field:
/// J / sqrt(g_22) dx dz. Flows along the field cross this area. It is the
/// surface area times b.n, small at grazing targets.
inline BoutReal yPerpendicular(const Coordinates& coord, const Ind3D& i,
                               const Ind3D& ig) {
  return (coord.J()[i] + coord.J()[ig])
         / (std::sqrt(coord.g_22()[i]) + std::sqrt(coord.g_22()[ig])) * 0.5
         * (coord.dx()[i] + coord.dx()[ig]) * 0.5 * (coord.dz()[i] + coord.dz()[ig]);
}

/// Surface area of a face of constant x, such as the SOL or PFR wall:
/// J |grad x| dy dz = J sqrt(g^11) dy dz. Exact on orthogonal and
/// non-orthogonal grids.
inline BoutReal xSurface(const Coordinates& coord, const Ind3D& i, const Ind3D& ig) {
  return 0.25 * (coord.J()[i] + coord.J()[ig])
         * (std::sqrt(coord.g11()[i]) + std::sqrt(coord.g11()[ig])) * 0.5
         * (coord.dy()[i] + coord.dy()[ig]) * 0.5 * (coord.dz()[i] + coord.dz()[ig]);
}

} // namespace wall_area

#endif // WALL_AREA_H
