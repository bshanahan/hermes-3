#pragma once
#ifndef RECYCLING_H
#define RECYCLING_H

#include "component.hxx"
#include "reflection_table.hxx"

/// Convert fluxes of species at boundaries
///
/// Since this must be calculated after boundary fluxes (e.g. sheath),
/// it is included as a top-level component
///
struct Recycling : public NamedComponent<Recycling> {

  /// Inputs
  ///
  ///   - <name>
  ///     - species    A comma-separated list of species to recycle
  ///   - <species>
  ///     - recycle_as  The species to recycle into
  ///     - recycle_multiplier   The recycled flux multiplier, between 0 and 1
  ///     - recycle_energy       The energy of the recycled particles [eV]
  ///
  Recycling(std::string name, Options& alloptions, Solver*);

  void outputVars(Options& state) override;

  static constexpr auto type = "recycling";

private:
  struct RecycleChannel {
    std::string from; ///< The species name to recycle
    std::string to;   ///< Species to recycle to

    /// Flux multiplier (recycling fraction).
    /// Combination of recycling fraction and species change e.g h+ -> h2 results in 0.5
    /// multiplier
    BoutReal target_multiplier, sol_multiplier, pfr_multiplier, pump_multiplier;
    BoutReal target_energy, sol_energy,
        pfr_energy; ///< Energy of recycled particle (normalised to Tnorm)
    BoutReal target_fast_recycle_fraction, pfr_fast_recycle_fraction,
        sol_fast_recycle_fraction; ///< Fraction of ions undergoing fast reflection
    BoutReal target_fast_recycle_energy_factor, sol_fast_recycle_energy_factor,
        pfr_fast_recycle_energy_factor; ///< Fraction of energy retained by fast recycled
                                        ///< neutrals

    /// Fast reflection of the ions from TRIM data, used instead of the fast
    /// recycle fraction and energy factor of a kind of wall if not empty
    ReflectionTable target_table{}, sol_table{}, pfr_table{};

    // Recycling particle and energy sources for the different sources of recycling
    // These sources are per-channel and added to the `to` species
    /// Recycling density source for target recycling
    Field3D target_recycle_density_source = 0.0;
    /// Recycling energy source for target recycling
    Field3D target_recycle_energy_source = 0.0;
    /// Recycling density source for pfr + sol recycling
    Field3D wall_recycle_density_source = 0.0;
    /// Recycling energy source for pfr + sol recycling
    Field3D wall_recycle_energy_source = 0.0;
    /// Recycling density source for pump recycling
    Field3D pump_density_source = 0.0;
    /// Recycling energy source for pump recycling
    Field3D pump_energy_source = 0.0;
  };

  std::vector<RecycleChannel> channels; // Recycling channels

  bool target_recycle{false}, sol_recycle{false}, pfr_recycle{false},
      neutral_pump{false}; ///< Flags for enabling recycling in different regions
  bool diagnose;           ///< Save additional post-processing variables?
  /// Pumps at the targets absorb neutrals over the surface area of the
  /// target (true) or over the area normal to the magnetic field (false)
  bool pump_target_surface_area{true};
  bool has_sheath_boundary_simple{
      false}; ///< Whether sheath_boundary_simple component is available

  BoutReal density_floor,
      pressure_floor; ///< minimum values for Nn, Pn to avoid divide by zero

  BoutReal gamma_i; /// Sheath heat transmission coefficient

  BoutReal Tnorm; ///< Temperature normalisation [eV]

  /// Energy per recycled particle [normalised] at a wall whose fast
  /// reflection comes from a table: for ions of temperature ti, with
  /// sheath drop times charge over ti (sheath) and Mach number along the
  /// wall (mach), the fast-reflected fraction R_N comes back with energy
  /// R_E * ti per incident ion and the rest with the recycling energy.
  BoutReal tableRecycleEnergy(const ReflectionTable& table, BoutReal ti, BoutReal sheath,
                              BoutReal mach, BoutReal recycle_energy) const;

  Field3D density_source,
      energy_source;          ///< Recycling particle and energy sources for all locations
  Field3D energy_flow_xlow;   ///< Cell edge fluxes used for calculating
                              ///<
                              ///< fast recycling energy source
  Field3D particle_flow_xlow; ///< Radial wall particle fluxes for recycling calc. No need
                              ///<
                              ///< to get poloidal from here, it's calculated from sheath
                              ///<
                              ///< velocity

  Field2D is_pump; ///< 1 = pump, 0 = no pump. Provided by user in
                   ///<
                   ///< grid file.
  /// Inputs
  ///
  /// - species
  ///   - <from species>
  ///     - density
  ///     - velocity
  ///     - temperature
  ///     - AA, charge  [with a reflection table]
  ///   - e
  ///     - sheath_potential_drop  [with a reflection table at the targets]
  ///   - <to species>
  ///     - AA
  ///     - density      [in the domain]
  ///     - pressure     [in the domain]
  ///     - temperature  [in the domain]
  ///
  /// Outputs
  ///
  /// - species
  ///   - <to species>
  ///     - density_source
  ///     - energy_source
  ///     - pump_absorbed_fraction  [with neutral_pump] Fraction of the
  ///       incident neutrals absorbed by the pumps, in the guard cell beyond
  ///       each wall face, for neutral_boundary
  ///
  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<Recycling> registercomponentrecycling;
}

#endif // RECYCLING_H
