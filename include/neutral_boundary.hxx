#pragma once
#ifndef NEUTRAL_BOUNDARY_H
#define NEUTRAL_BOUNDARY_H

#include "component.hxx"
#include "reflection_table.hxx"

/// Per-species boundary condition for neutral particles at
/// sheath (Y) boundaries.
///
/// Sets boundary conditions:
/// - Free boundary conditions on logarithm
///   of density, temperature and pressure
/// - No-flow boundary conditions on velocity
///   and momentum.
///
/// Adds an energy sink corresponding to a flux of heat to the walls.
///
/// Heat flux into the wall is the incident energy flux of a static
/// Maxwellian, 2 T n v_th, minus the energy of the neutrals that are
/// reflected fast and of those that come back thermally at the
/// Franck-Condon energy, where v_th = (1/4) sqrt(8 T / (pi m)).
/// It acts on the surface area of the wall (see wall_area.hxx), and only
/// on the neutrals that are not absorbed by a pump (see Recycling).
/// The fast fraction and their energy are constants for each kind of
/// wall (target, SOL, PFR), or are read from a table made from TRIM data
/// (see ReflectionTable).
///
struct NeutralBoundary : public NamedComponent<NeutralBoundary> {
  NeutralBoundary(std::string name, Options& options, Solver*);

  void outputVars(Options& state) override;

  static constexpr auto type = "neutral_boundary";

private:
  BoutReal Tnorm; // Temperature normalisation [eV]

  BoutReal target_energy_refl_factor, sol_energy_refl_factor,
      pfr_energy_refl_factor; ///< Fraction of energy retained after reflection
  BoutReal target_fast_refl_fraction, sol_fast_refl_fraction,
      pfr_fast_refl_fraction; ///< Fraction of neutrals undergoing fast reflection

  /// Temperature of thermally reflected (Franck-Condon) neutrals, normalised.
  /// Set in eV by the option `thermal_refl_temperature` (default 3 eV)
  BoutReal thermal_refl_temperature;

  /// Fast reflection from TRIM data, used instead of the fast reflection
  /// fraction and energy factor of a kind of wall if not empty
  ReflectionTable target_table, sol_table, pfr_table;

  /// Heat flux [normalised] that neutrals of density nn and temperature tn
  /// at the wall take out of the domain: the incident energy minus the
  /// energy of the fast and thermally reflected neutrals. v_th is the
  /// one-way particle flux divided by the density.
  BoutReal coolingHeatFlux(BoutReal nn, BoutReal tn, BoutReal v_th,
                           BoutReal fast_refl_fraction, BoutReal energy_refl_factor,
                           const ReflectionTable& table) const;

  Field3D target_energy_source, wall_energy_source; ///< Diagnostic for power loss

  bool diagnose; ///> Save diagnostic variables?

  bool lower_y; ///< Boundary condition at lower y?
  bool upper_y; ///< Boundary condition at upper y?
  bool sol;     ///< Boundary condition at sol?
  bool pfr;     ///< Boundary condition at pfr?

  /// Neutrals reach the targets over the surface area of the target
  /// (true) or over the area normal to the magnetic field (false)
  bool target_surface_area;

  ///
  /// state
  ///  - species
  ///    - <name>
  ///      - density       Free boundary
  ///      - temperature   Free boundary
  ///      - pressure      Free boundary
  ///      - velocity [if set] Zero boundary
  ///      - momentum [if set] Zero boundary
  ///      - energy_source  Adds wall losses
  ///      - pump_absorbed_fraction [if set] Fraction of the incident
  ///                       neutrals absorbed by a pump, in the guard cell
  ///                       beyond each wall face. Read only.
  ///
  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<NeutralBoundary> registercomponentneutralboundary;
}

#endif // NEUTRAL_BOUNDARY_H
