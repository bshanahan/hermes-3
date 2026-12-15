
#include "../include/unstructured.hxx"
#include "../include/recycling.hxx"
#include "../include/hermes_utils.hxx" // For indexAt

#include <bout/constants.hxx>
#include <bout/coordinates.hxx>
#include <bout/mesh.hxx>
#include <bout/utils.hxx> // for trim, strsplit

#include <algorithm>
#include <cmath>

using bout::globals::mesh;

Recycling::Recycling(std::string name, Options& alloptions, Solver*)
    : NamedComponent(name, {readOnly("species:{from}:{from_inputs}"),
                            readOnly("species:{to}:{to_inputs}"),
                            readWrite("species:{to}:{outputs}")}) {

  const Options& units = alloptions["units"];
  const BoutReal Tnorm = units["eV"];

  Options& options = alloptions[name];

  auto species_list = strsplit(options["species"]
                                   .doc("Comma-separated list of species to recycle")
                                   .as<std::string>(),
                               ',');

  std::set<std::string> from_species, to_species;

  // Neutral pump
  // Mark cells as having a pump by setting the Field2D is_pump to 1 in the grid file
  // Works only on SOL and PFR edges, where it locally modifies the recycle multiplier to
  // the pump albedo
  is_pump = 0.0;
  mesh->get(is_pump, std::string("is_pump"));

  // We need sheath heat flux for fast recycling to work. We can't get it because
  // the advection component is in the finally() of evolve_pressure, so we must
  // recalculate it. This is only possible for sheath_boundary_simple where
  // gamma is known.
  if (alloptions.isSection("sheath_boundary_simple")) {
    has_sheath_boundary_simple = true;
    if (alloptions["sheath_boundary_simple"]["gamma_i"].isSet()) {
      gamma_i = alloptions["sheath_boundary_simple"]["gamma_i"];
    } else {
      gamma_i = 3.5; // Default value
    }
  } else {
    has_sheath_boundary_simple = false;
    gamma_i = 0.0;
  }

  for (const auto& species : species_list) {
    std::string from = trim(species, " \t\r()"); // The species name in the list

    if (from.empty()) {
      continue; // Missing
    }

    // Get the options for this species
    Options& from_options = alloptions[from];
    std::string to = from_options["recycle_as"]
                         .doc("Name of the species to recycle into")
                         .as<std::string>();

    from_species.insert(from);
    to_species.insert(to);

    density_floor =
        options["density_floor"].doc("Minimum density floor").withDefault(1e-7);
    pressure_floor = density_floor * (1. / get<BoutReal>(alloptions["units"]["eV"]));

    diagnose = from_options["diagnose"]
                   .doc("Save additional diagnostics?")
                   .withDefault<bool>(false);

    BoutReal target_recycle_multiplier = from_options["target_recycle_multiplier"]
                                             .doc("Multiply the target recycled flux by "
                                                  "this factor. Should be >=0 and <= 1")
                                             .withDefault<BoutReal>(1.0);

    BoutReal sol_recycle_multiplier =
        from_options["sol_recycle_multiplier"]
            .doc("Multiply the sol recycled flux by this factor. Should be >=0 and <= 1")
            .withDefault<BoutReal>(1.0);

    BoutReal pfr_recycle_multiplier =
        from_options["pfr_recycle_multiplier"]
            .doc("Multiply the pfr recycled flux by this factor. Should be >=0 and <= 1")
            .withDefault<BoutReal>(1.0);

    BoutReal pump_recycle_multiplier =
        from_options["pump_recycle_multiplier"]
            .doc("Multiply the pump boundary recycling flux by this factor (like "
                 "albedo). Should be >=0 and <= 1")
            .withDefault<BoutReal>(1.0);

    BoutReal target_recycle_energy =
        from_options["target_recycle_energy"]
            .doc("Fixed energy of the recycled particles at target [eV]")
            .withDefault<BoutReal>(3.0)
        / Tnorm; // Normalise from eV

    BoutReal sol_recycle_energy =
        from_options["sol_recycle_energy"]
            .doc("Fixed energy of the recycled particles at sol [eV]")
            .withDefault<BoutReal>(3.0)
        / Tnorm; // Normalise from eV

    BoutReal pfr_recycle_energy =
        from_options["pfr_recycle_energy"]
            .doc("Fixed energy of the recycled particles at pfr [eV]")
            .withDefault<BoutReal>(3.0)
        / Tnorm; // Normalise from eV

    BoutReal target_fast_recycle_fraction =
        from_options["target_fast_recycle_fraction"]
            .doc("Fraction of ions undergoing fast reflection at target")
            .withDefault<BoutReal>(0);

    BoutReal pfr_fast_recycle_fraction =
        from_options["pfr_fast_recycle_fraction"]
            .doc("Fraction of ions undergoing fast reflection at pfr")
            .withDefault<BoutReal>(0);

    BoutReal sol_fast_recycle_fraction =
        from_options["sol_fast_recycle_fraction"]
            .doc("Fraction of ions undergoing fast reflection at sol")
            .withDefault<BoutReal>(0);
    refuseOnFlatCells(pfr_fast_recycle_fraction > 0.0, "pfr_fast_recycle_fraction");
    refuseOnFlatCells(sol_fast_recycle_fraction > 0.0, "sol_fast_recycle_fraction");

    BoutReal target_fast_recycle_energy_factor =
        from_options["target_fast_recycle_energy_factor"]
            .doc("Fraction of energy retained by fast recycled neutrals at target")
            .withDefault<BoutReal>(0);

    BoutReal sol_fast_recycle_energy_factor =
        from_options["sol_fast_recycle_energy_factor"]
            .doc("Fraction of energy retained by fast recycled neutrals at sol")
            .withDefault<BoutReal>(0);

    BoutReal pfr_fast_recycle_energy_factor =
        from_options["pfr_fast_recycle_energy_factor"]
            .doc("Fraction of energy retained by fast recycled neutrals at pfr")
            .withDefault<BoutReal>(0);

    if ((target_recycle_multiplier < 0.0) or (target_recycle_multiplier > 1.0)
        or (sol_recycle_multiplier < 0.0) or (sol_recycle_multiplier > 1.0)
        or (pfr_recycle_multiplier < 0.0) or (pfr_recycle_multiplier > 1.0)
        or (pump_recycle_multiplier < 0.0) or (pump_recycle_multiplier > 1.0)) {
      throw BoutException("All recycle multipliers must be betweeen 0 and 1");
    }

    // Populate recycling channel vector
    channels.push_back({from, to, target_recycle_multiplier, sol_recycle_multiplier,
                        pfr_recycle_multiplier, pump_recycle_multiplier,
                        target_recycle_energy, sol_recycle_energy, pfr_recycle_energy,
                        target_fast_recycle_fraction, pfr_fast_recycle_fraction,
                        sol_fast_recycle_fraction, target_fast_recycle_energy_factor,
                        sol_fast_recycle_energy_factor, pfr_fast_recycle_energy_factor});
    const std::string table =
        from_options["reflection_table"]
            .doc("Unstructured grids: file with the reflection of this species averaged "
                 "over the ions that reach the wall, made by "
                 "tools/trim_reflection_table.py from a TRIM file of the wall material. "
                 "The reflected fraction returns as fast neutrals with the energy of the "
                 "table, the rest with target_recycle_energy. Empty: no fast reflection")
            .withDefault<std::string>("");
    if (!table.empty()) {
      if (!Unstructured::active()) {
        throw BoutException("{}:reflection_table is only available on unstructured grids",
                            from);
      }
      channels.back().reflection = ReflectionTable(table);
      channels.back().Tnorm = Tnorm;
      setPermissions(readOnly(fmt::format("species:{}:AA", from)));
      setPermissions(readIfSet("species:e:sheath_potential_drop"));
    }
    // FIXME: These are global settings, but are being overwritten by each particular
    // recycling channel

    // Boolean flags for enabling recycling in different regions
    target_recycle = from_options["target_recycle"]
                         .doc("Recycling in the targets?")
                         .withDefault<bool>(false);

    sol_recycle = from_options["sol_recycle"]
                      .doc("Recycling in the SOL edge?")
                      .withDefault<bool>(false);

    pfr_recycle = from_options["pfr_recycle"]
                      .doc("Recycling in the PFR edge?")
                      .withDefault<bool>(false);
    // Flat cells: target_recycle acts on every wall face, with the target settings
    refuseOnFlatCells(sol_recycle, "sol_recycle");
    refuseOnFlatCells(pfr_recycle, "pfr_recycle");

    neutral_pump = from_options["neutral_pump"]
                       .doc("Neutral pump enabled? Note, need location in grid file")
                       .withDefault<bool>(false);
  }

  if (sol_recycle or pfr_recycle) {
    setPermissions(readIfSet("species:{from}:energy_flow_xlow"));
    setPermissions(readIfSet("species:{from}:particle_flow_xlow"));
  }
  // Unstructured grids: ions lost across the field to the wall
  setPermissions(readIfSet("species:{from}:wall_loss_flow"));
  setPermissions(readIfSet("species:{from}:wall_drift_flow"));
  substitutePermissions("to",
                        std::vector<std::string>(to_species.begin(), to_species.end()));
  substitutePermissions(
      "from", std::vector<std::string>(from_species.begin(), from_species.end()));
  substitutePermissions("from_inputs", {"density", "velocity", "temperature"});
  us_wall_normal_launch = false;
  us_pump_momentum_sink = false;
  pump_target_surface_area =
      options["pump_target_surface_area"]
          .doc("Structured grids: do pump cells at the targets absorb neutrals over the "
               "surface area of the target (orthogonal grids), as the wall faces of an "
               "unstructured grid do? The default is the area perpendicular to B.")
          .withDefault<bool>(false);
  if (Unstructured::active()) {
    const auto& us = Unstructured::get();
    us_wall_normal_launch =
        options["wall_normal_launch"]
            .doc("Unstructured grids: give recycled neutrals momentum along the wall "
                 "normal? Only its component along the magnetic field is used")
            .withDefault<bool>(true);
    us_pump_momentum_sink =
        options["pump_momentum_sink"]
            .doc("Unstructured grids: do neutrals absorbed by a pump face take their "
                 "parallel momentum with them? If not, absorption leaves the "
                 "momentum behind and the remaining atoms speed up")
            .withDefault<bool>(false);
    us_pump_face.assign(us.nfaces, false);
    const auto pump_faces = us.wallFacesInBoxes(
        options["pump_boxes"]
            .doc("Unstructured grids: wall faces that pump, as boxes "
                 "'Rmin, Rmax, Zmin, Zmax | ...' in metres")
            .withDefault<std::string>(""));
    BoutReal pump_area = 0.0;
    for (const int f : pump_faces) {
      us_pump_face[f] = true;
      pump_area += TWOPI * us.face_area[f] * SQ(us.length_norm);
    }
    output.write("\trecycling: {} pump faces on this processor, {:.4f} m^2\n",
                 pump_faces.size(), pump_area);
  }
  if (us_pump_momentum_sink) {
    substitutePermissions("to_inputs",
                          {"AA", "density", "pressure", "temperature", "momentum"});
  }
  if (us_wall_normal_launch or us_pump_momentum_sink) {
    substitutePermissions("outputs",
                          {"density_source", "energy_source", "momentum_source"});
  } else {
    substitutePermissions("outputs", {"density_source", "energy_source"});
  }
  if (!us_pump_momentum_sink) {
    substitutePermissions("to_inputs", {"AA", "density", "pressure", "temperature"});
  }
}

void Recycling::transform_impl(GuardedOptions& state) {

  // Get metric tensor components
  Coordinates* coord = mesh->getCoordinates();
  const auto& J = coord->J();
  const auto& dy = coord->dy();
  const auto& dx = coord->dx();
  const auto& dz = coord->dz();
  const auto& g_22 = coord->g_22();
  const auto& g22 = coord->g22();

  for (auto& channel : channels) {
    const GuardedOptions species_from = state["species"][channel.from];

    const Field3D N = get<Field3D>(species_from["density"]);
    const Field3D V = get<Field3D>(species_from["velocity"]);    // Parallel flow velocity
    const Field3D T = get<Field3D>(species_from["temperature"]); // Ion temperature

    GuardedOptions species_to = state["species"][channel.to];
    const Field3D Nn = get<Field3D>(species_to["density"]);
    const Field3D Pn = get<Field3D>(species_to["pressure"]);
    const Field3D Tn = get<Field3D>(species_to["temperature"]);
    const BoutReal AAn = get<BoutReal>(species_to["AA"]);

    // Parallel momentum of the neutrals, for the atoms a pump face absorbs
    const Field3D NVn = us_pump_momentum_sink ? get<Field3D>(species_to["momentum"])
                                              : Field3D{0.0};

    const Field3D Nnlim = floor(Nn, density_floor);
    const Field3D Pnlim = floor(Pn, pressure_floor);
    const Field3D Tnlim = Pnlim / Nnlim;

    // Recycling particle and energy sources will be added to these global sources
    // which are then passed to the density and pressure equations
    density_source = species_to.isSet("density_source")
                         ? getNonFinal<Field3D>(species_to["density_source"])
                         : 0.0;
    energy_source = species_to.isSet("energy_source")
                        ? getNonFinal<Field3D>(species_to["energy_source"])
                        : 0.0;

    channel.pump_density_source = 0.0;
    channel.pump_energy_source = 0.0;
    channel.pump_density_source.allocate();
    channel.pump_energy_source.allocate();

    if (Unstructured::active()) {
      // Flat-cell grid: every wall face recycles the ion flow that reaches it
      // through the sheath. The ghost cell holds the sheath-edge values.
      // Faces inside the pump boxes return only the pump fraction, and also
      // absorb the neutrals that reach them.
      const auto& us = Unstructured::get();
      if (channel.target_fast_recycle_fraction > 0.0) {
        throw BoutException("Fast recycling is not available on unstructured grids");
      }
      density_source.allocate();
      energy_source.allocate();
      Field3D momentum_source = zeroFrom(density_source);
      momentum_source.allocate();
      channel.target_recycle_density_source = 0.0;
      channel.target_recycle_energy_source = 0.0;
      // Mean wall-normal speed of a cosine distribution at the recycling energy
      const BoutReal launch_speed = (2. / 3) * sqrt(2. * channel.target_energy / AAn);
      // Fast reflection from a table: needs the mass of the ions and the potential
      // drop of the sheath at each wall face (sheath_boundary_unstructured)
      const bool reflect = !channel.reflection.empty();
      const BoutReal AAi = reflect ? get<BoutReal>(species_from["AA"]) : 1.0;
      const bool has_drop =
          reflect and state["species"]["e"].isSet("sheath_potential_drop");
      const Field3D sheath_drop =
          has_drop ? get<Field3D>(state["species"]["e"]["sheath_potential_drop"])
                   : Field3D{0.0};
      // Ions lost across the field to the wall (anomalous_diffusion with
      // wall_decay_length): flow through each wall face, held in its ghost cell
      const bool has_wall_loss = species_from.isSet("wall_loss_flow");
      Field3D wall_loss =
          has_wall_loss ? get<Field3D>(species_from["wall_loss_flow"]) : Field3D{0.0};
      // and ions that the E x B drift carries into the wall (drifts_unstructured)
      if (species_from.isSet("wall_drift_flow")) {
        wall_loss = has_wall_loss
                        ? wall_loss + get<Field3D>(species_from["wall_drift_flow"])
                        : get<Field3D>(species_from["wall_drift_flow"]);
      }
      const bool has_any_wall_loss =
          has_wall_loss or species_from.isSet("wall_drift_flow");
      if (target_recycle) {
        for (int f = 0; f < us.nfaces; f++) {
          if (us.face_kind[f] != Unstructured::wall) {
            continue;
          }
          const int c = us.faceL[f];
          const int i = us.ys + c;
          const int g = us.ys + us.faceR[f];
          const bool pump = neutral_pump and us_pump_face[f];
          const BoutReal multiplier =
              pump ? channel.pump_multiplier : channel.target_multiplier;
          // Ion flow out of the domain through this face
          const BoutReal flow =
              std::max(N(0, g, 0) * V(0, g, 0) * us.flux_over_B[f], 0.0)
              + (has_any_wall_loss ? wall_loss(0, g, 0) : 0.0);
          const BoutReal particle_source = multiplier * flow / us.vol[c];
          BoutReal heat_source = particle_source * channel.target_energy;
          // Mean wall-normal speed of the recycled neutrals
          BoutReal speed = launch_speed;
          if (reflect and flow > 0.0) {
            // Ions through the sheath: the sheath adds its potential drop to the
            // motion along the normal; the parallel flow is along the wall except
            // for b.n. Ions that cross the field to the wall (the rest of `flow`)
            // have no sheath drop, and their parallel flow is along the wall.
            const BoutReal bn = us.flux_over_B[f] / us.face_area[f];
            const BoutReal through_sheath =
                std::max(N(0, g, 0) * V(0, g, 0) * us.flux_over_B[f], 0.0);
            const BoutReal share = through_sheath / flow;
            BoutReal r_n = 0.0, r_e = 0.0; // per incident ion: fast fraction, energy
            if (share > 0.0) {
              // sheath-edge values are in the ghost cell
              const BoutReal ti = std::max(T(0, g, 0), 1e-10);
              const BoutReal thermal = sqrt(2. * ti / AAi);
              BoutReal rn = 0.0, re = 0.0;
              channel.reflection.lookup(
                  ti * channel.Tnorm, std::max(sheath_drop(0, g, 0), 0.0) / ti,
                  std::abs(V(0, g, 0)) * sqrt(std::max(1.0 - SQ(bn), 0.0)) / thermal, rn,
                  re);
              r_n += share * rn;
              r_e += share * re * ti;
            }
            if (share < 1.0) {
              const BoutReal ti = std::max(T(0, i, 0), 1e-10);
              BoutReal rn = 0.0, re = 0.0;
              channel.reflection.lookup(ti * channel.Tnorm, 0.0,
                                        std::abs(V(0, i, 0)) / sqrt(2. * ti / AAi), rn,
                                        re);
              r_n += (1.0 - share) * rn;
              r_e += (1.0 - share) * re * ti;
            }
            // What the wall keeps (1 - multiplier) is taken from the thermal part first
            const BoutReal fast = std::min(r_n, multiplier);
            const BoutReal fast_energy = (r_n > 0.0) ? r_e * fast / r_n : 0.0;
            const BoutReal source = flow / us.vol[c];
            heat_source =
                source * (fast_energy + (multiplier - fast) * channel.target_energy);
            if (multiplier > 0.0 and fast > 0.0) {
              const BoutReal fast_speed =
                  (2. / 3) * sqrt(2. * (fast_energy / fast) / AAn);
              speed = (fast * fast_speed + (multiplier - fast) * launch_speed) / multiplier;
            }
          }
          channel.target_recycle_density_source(0, i, 0) += particle_source;
          channel.target_recycle_energy_source(0, i, 0) += heat_source;
          density_source(0, i, 0) += particle_source;
          energy_source(0, i, 0) += heat_source;
          if (us_wall_normal_launch) {
            // b . (normal into the plasma) = -flux / (B * area)
            momentum_source(0, i, 0) -= AAn * particle_source * speed
                                        * us.flux_over_B[f] / us.face_area[f];
          }
          if (pump) {
            // Neutrals reaching the pump: one-way thermal flux on the surface
            const BoutReal nn = Nnlim(0, i, 0);
            const BoutReal tn = Tnlim(0, i, 0);
            const BoutReal v_th = 0.25 * sqrt(8 * tn / (PI * AAn));
            const BoutReal particle_sink =
                v_th * nn * us.face_area[f] / us.vol[c] * (1 - multiplier);
            const BoutReal energy_sink = 2.0 * tn * particle_sink;
            channel.pump_density_source(0, i, 0) -= particle_sink;
            channel.pump_energy_source(0, i, 0) -= energy_sink;
            density_source(0, i, 0) -= particle_sink;
            energy_source(0, i, 0) -= energy_sink;
            if (us_pump_momentum_sink) {
              // The absorbed atoms have the mean velocity of the cell
              momentum_source(0, i, 0) -= NVn(0, i, 0) * particle_sink / nn;
            }
          }
        }
      }
      set<Field3D>(species_to["density_source"], density_source);
      set<Field3D>(species_to["energy_source"], energy_source);
      if (us_wall_normal_launch or us_pump_momentum_sink) {
        add(species_to["momentum_source"], momentum_source);
      }
      continue;
    }

    // Recycling at the divertor target plates
    if (target_recycle) {

      if (!has_sheath_boundary_simple and (channel.target_fast_recycle_fraction > 0.0)) {
        throw BoutException(
            "Currently only sheath_boundary_simple is supported for fast recycling.");
      }

      channel.target_recycle_density_source = 0.0;
      channel.target_recycle_energy_source = 0.0;

      // Lower Y boundary

      for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
        for (int jz = 0; jz < mesh->LocalNz; jz++) {

          auto i = indexAt(Nn, r.ind, mesh->ystart, jz); // Final domain cell
          auto ig = i.ym();                              // First guard cell
          auto is = i.yp();                              // Second to last domain cell

          // Reproduce sheath advected particle flux from evolve_density
          BoutReal flux = -0.5 * (N[i] + N[ig]) * 0.5 * (V[i] + V[ig]);
          flux = std::max(flux, 0.0);

          BoutReal daparsheath = (J[i] + J[ig]) / (sqrt(g_22[i]) + sqrt(g_22[ig])) * 0.5
                                 * (dx[i] + dx[ig]) * 0.5 * (dz[i] + dz[ig]);
          BoutReal volume = J[i] * dx[i] * dy[i] * dz[i];

          // If cell is a pump, overwrite multiplier with pump multiplier
          BoutReal multiplier = channel.target_multiplier;
          if ((is_pump[i] > 0.5) and (neutral_pump)) {
            multiplier = channel.pump_multiplier;
          }

          // Flow of recycled neutrals into domain [s-1]
          BoutReal recycle_particle_flow = multiplier * flux * daparsheath;

          // Reproduce sheath advected energy flux from evolve_pressure
          BoutReal nisheath = (N[i] + N[ig]) * 0.5;
          BoutReal tisheath = (T[i] + T[ig]) * 0.5;
          BoutReal visheath = (V[i] + V[ig]) * 0.5;
          BoutReal sheath_ion_heat_flow =
              std::abs(gamma_i * nisheath * tisheath * visheath * daparsheath / volume);

          // Blend fast (ion energy) and thermal (constant energy) recycling
          // Calculate returning neutral heat flow in [W]
          BoutReal recycle_energy_flow =
              sheath_ion_heat_flow * multiplier
                  * channel.target_fast_recycle_energy_factor
                  * channel.target_fast_recycle_fraction // Fast recycling part
              + recycle_particle_flow * (1 - channel.target_fast_recycle_fraction)
                    * channel.target_energy; // Thermal recycling part

          // Calculate neutral pump neutral sinks due to neutral impingement
          BoutReal pump_neutral_particle_sink = 0.0;
          BoutReal pump_neutral_energy_sink = 0.0;

          // These are additional to particle sinks due to recycling
          if ((is_pump[i] > 0.5) and (neutral_pump)) {

            // Free boundary condition on Nn, Tn
            // Used in this component only
            BoutReal nnguard = SQ(Nn[i]) / Nnlim[is];
            BoutReal tnguard = SQ(Tn[i]) / Tnlim[is];

            // Calculate wall conditions
            BoutReal nnsheath = 0.5 * (Nn[i] + nnguard);
            BoutReal tnsheath = 0.5 * (Tn[i] + tnguard);
            BoutReal v_th =
                0.25 * sqrt(8 * tnsheath / (PI * AAn)); // Stangeby p.69 eqns. 2.21, 2.24

            // Calculate particle and energy fluxes of neutrals hitting the pump
            // Assume thermal velocity greater than perpendicular velocity and use it for
            // flux calc
            // Area the neutrals arrive on: the target surface is B / Bpol = sqrt(g_22 g22)
            // times the area perpendicular to B (orthogonal grids)
            const BoutReal dapump =
                pump_target_surface_area ? daparsheath * sqrt(g_22[i] * g22[i]) : daparsheath;
            BoutReal pump_neutral_particle_flow = v_th * nnsheath * dapump; // [s^-1]
            pump_neutral_particle_sink = pump_neutral_particle_flow / volume
                                         * (1 - multiplier); // Particle sink [s^-1 m^-3]

            BoutReal pump_neutral_energy_flow =
                2.0 * tnsheath * v_th * nnsheath * dapump; // [W]
            pump_neutral_energy_sink =
                pump_neutral_energy_flow / volume * (1 - multiplier); // heatsink [W m^-3]

            // Divide flows by volume to get sources
            // Save to pump diagnostic
            channel.pump_density_source[i] = -pump_neutral_particle_sink;
            channel.pump_energy_source[i] = -pump_neutral_energy_sink;
          }

          // Put recycling sources into diagnostic
          // (pump sink is a separate diagnostic).
          // Put both recycling and neutral sources into state
          channel.target_recycle_density_source[i] +=
              recycle_particle_flow / volume; // [m^-3 s^-1] For diagnostic
          density_source[i] +=
              recycle_particle_flow / volume
              - pump_neutral_particle_sink; // [m^-3 s^-1] For use in solver

          channel.target_recycle_energy_source[i] += recycle_energy_flow / volume;
          energy_source[i] += recycle_energy_flow / volume - pump_neutral_energy_sink;
        }
      }

      // Upper Y boundary

      for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {

        for (int jz = 0; jz < mesh->LocalNz; jz++) {
          // Flux through surface [normalised m^-2 s^-1], should be positive
          auto i = indexAt(Nn, r.ind, mesh->yend, jz); // Final domain cell
          auto ig = i.yp();                            // First guard cell
          auto is = i.ym();                            // Second to last domain cell

          // Reproduce sheath advected particle flux from evolve_density
          BoutReal flux = 0.5 * (N[i] + N[ig]) * 0.5 * (V[i] + V[ig]);
          flux = std::max(flux, 0.0);

          BoutReal daparsheath = (J[i] + J[ig]) / (sqrt(g_22[i]) + sqrt(g_22[ig])) * 0.5
                                 * (dx[i] + dx[ig]) * 0.5 * (dz[i] + dz[ig]);

          BoutReal volume = J[i] * dx[i] * dy[i] * dz[i];

          // If cell is a pump, overwrite multiplier with pump multiplier
          BoutReal multiplier = channel.target_multiplier;
          if ((is_pump[i] > 0.5) and (neutral_pump)) {
            multiplier = channel.pump_multiplier;
          }

          // Flow of recycled neutrals into domain [s-1]
          BoutReal recycle_particle_flow = multiplier * flux * daparsheath;

          // Reproduce sheath advected energy flux from evolve_pressure
          BoutReal nisheath = (N[i] + N[ig]) * 0.5;
          BoutReal tisheath = (T[i] + T[ig]) * 0.5;
          BoutReal visheath = (V[i] + V[ig]) * 0.5;
          BoutReal sheath_ion_heat_flow =
              std::abs(gamma_i * nisheath * tisheath * visheath * daparsheath / volume);

          // Blend fast (ion energy) and thermal (constant energy) recycling
          // Calculate returning neutral heat flow in [W]
          BoutReal recycle_energy_flow =
              sheath_ion_heat_flow * multiplier
                  * channel.target_fast_recycle_energy_factor
                  * channel.target_fast_recycle_fraction // Fast recycling part
              + recycle_particle_flow * (1 - channel.target_fast_recycle_fraction)
                    * channel.target_energy; // Thermal recycling part

          // Calculate neutral pump neutral sinks due to neutral impingement
          BoutReal pump_neutral_particle_sink = 0.0;
          BoutReal pump_neutral_energy_sink = 0.0;

          // These are additional to particle sinks due to recycling
          if ((is_pump[i] > 0.5) and (neutral_pump)) {

            // Free boundary condition on Nn, Tn
            // Used in this component only
            BoutReal nnguard = SQ(Nn[i]) / Nnlim[is];
            BoutReal tnguard = SQ(Tn[i]) / Tnlim[is];

            // Calculate wall conditions
            BoutReal nnsheath = 0.5 * (Nn[i] + nnguard);
            BoutReal tnsheath = 0.5 * (Tn[i] + tnguard);
            BoutReal v_th =
                0.25 * sqrt(8 * tnsheath / (PI * AAn)); // Stangeby p.69 eqns. 2.21, 2.24

            // Calculate particle and energy fluxes of neutrals hitting the pump
            // Assume thermal velocity greater than perpendicular velocity and use it for
            // flux calc
            // Area the neutrals arrive on: the target surface is B / Bpol = sqrt(g_22 g22)
            // times the area perpendicular to B (orthogonal grids)
            const BoutReal dapump =
                pump_target_surface_area ? daparsheath * sqrt(g_22[i] * g22[i]) : daparsheath;
            BoutReal pump_neutral_particle_flow = v_th * nnsheath * dapump; // [s^-1]
            pump_neutral_particle_sink = pump_neutral_particle_flow / volume
                                         * (1 - multiplier); // Particle sink [s^-1 m^-3]

            BoutReal pump_neutral_energy_flow =
                2.0 * tnsheath * v_th * nnsheath * dapump; // [W]
            pump_neutral_energy_sink =
                pump_neutral_energy_flow / volume * (1 - multiplier); // heatsink [W m^-3]

            // Divide flows by volume to get sources
            // Save to pump diagnostic
            channel.pump_density_source[i] = -pump_neutral_particle_sink;
            channel.pump_energy_source[i] = -pump_neutral_energy_sink;
          }

          // Put recycling sources into diagnostic
          // (pump sink is a separate diagnostic).
          // Put both recycling and neutral sources into state
          channel.target_recycle_density_source[i] +=
              recycle_particle_flow / volume; // [m^-3 s^-1] For diagnostic
          density_source[i] +=
              recycle_particle_flow / volume
              - pump_neutral_particle_sink; // [m^-3 s^-1] For use in solver

          channel.target_recycle_energy_source[i] += recycle_energy_flow / volume;
          energy_source[i] += recycle_energy_flow / volume - pump_neutral_energy_sink;
        }
      }
    }

    // Get edge particle and heat for the species being recycled
    if (sol_recycle or pfr_recycle) {

      // Initialise counters of pump recycling fluxes
      channel.wall_recycle_density_source = 0;
      channel.wall_recycle_energy_source = 0;

      if (species_from.isSet("energy_flow_xlow")) {
        energy_flow_xlow = get<Field3D>(species_from["energy_flow_xlow"]);
      } else if ((channel.sol_fast_recycle_fraction > 0)
                 or (channel.pfr_fast_recycle_fraction > 0)) {
        throw BoutException("SOL/PFR fast recycle enabled but no cell edge heat flow "
                            "available, check your wall BC choice");
      };

      if (species_from.isSet("particle_flow_xlow")) {
        particle_flow_xlow = get<Field3D>(species_from["particle_flow_xlow"]);
      } else if ((channel.sol_fast_recycle_fraction > 0)
                 or (channel.pfr_fast_recycle_fraction > 0)) {
        throw BoutException("SOL/PFR fast recycle enabled but no cell edge particle flow "
                            "available, check your wall BC choice");
      };
    }

    // Recycling at the SOL edge (2D/3D only)
    if (sol_recycle) {

      // Flow out of domain is positive in the positive coordinate direction
      Field3D radial_particle_outflow = particle_flow_xlow;
      Field3D radial_energy_outflow = energy_flow_xlow;

      if (mesh->lastX()) { // Only do this for the processor which has the edge region
        for (int iy = 0; iy < mesh->LocalNy; iy++) {
          for (int iz = 0; iz < mesh->LocalNz; iz++) {

            // Volume of cell adjacent to wall which will receive source
            BoutReal volume = J(mesh->xend, iy, iz) * dx(mesh->xend, iy, iz)
                              * dy(mesh->xend, iy, iz) * dz(mesh->xend, iy, iz);

            // If cell is a pump, overwrite multiplier with pump multiplier
            BoutReal multiplier = channel.sol_multiplier;
            if ((is_pump(mesh->xend, iy) == 1.0) and (neutral_pump)) {
              multiplier = channel.pump_multiplier;
            }

            // Flow of recycled species back from the edge due to recycling
            // SOL edge = LHS flow of inner guard cells on the high X side
            // (mesh->xend+1) Recycling source is 0 for each cell where the flow goes
            // into instead of out of the domain
            BoutReal recycle_particle_flow = 0;
            if (radial_particle_outflow(mesh->xend + 1, iy, iz) > 0) {
              recycle_particle_flow =
                  multiplier * radial_particle_outflow(mesh->xend + 1, iy, iz);
            }

            BoutReal ion_energy_flow = radial_energy_outflow(
                mesh->xend + 1, iy, iz); // Ion heat flow to wall in [W]. This is on
                                         // xlow edge so take guard cell

            // Blend fast (ion energy) and thermal (constant energy) recycling
            // Calculate returning neutral heat flow in [W]
            BoutReal recycle_energy_flow =
                ion_energy_flow * channel.sol_multiplier
                    * channel.sol_fast_recycle_energy_factor
                    * channel.sol_fast_recycle_fraction // Fast recycling part
                + recycle_particle_flow * (1 - channel.sol_fast_recycle_fraction)
                      * channel.sol_energy; // Thermal recycling part

            // Calculate neutral pump neutral sinks due to neutral impingement
            BoutReal pump_neutral_particle_sink = 0.0;
            BoutReal pump_neutral_energy_sink = 0.0;

            // These are additional to particle sinks due to recycling
            if ((is_pump(mesh->xend, iy) == 1.0) and (neutral_pump)) {

              auto i = indexAt(Nn, mesh->xend, iy, iz); // Final domain cell
              auto is = i.xm();                         // Second to final domain cell
              auto ig = i.xp();                         // First guard cell

              // Free boundary condition on Nn, Pn, Tn
              // These are NOT communicated back into state and will exist only in this
              // component This will prevent neutrals leaking through cross-field
              // transport from neutral_mixed or other components While enabling us to
              // still calculate radial wall fluxes separately here
              BoutReal nnguard = SQ(Nn[i]) / Nnlim[is];
              BoutReal tnguard = SQ(Tn[i]) / Tnlim[is];

              // Calculate wall conditions
              BoutReal nnsheath = 0.5 * (Nn[i] + nnguard);
              BoutReal tnsheath = 0.5 * (Tn[i] + tnguard);
              BoutReal v_th =
                  0.25
                  * sqrt(8 * tnsheath / (PI * AAn)); // Stangeby p.69 eqns. 2.21, 2.24

              // Convert dy to poloidal length: dl = dy * sqrt(g22) = dy * h_theta
              // Convert dz to toroidal length:  = dz*sqrt(g_33) = dz * R = 2piR
              // Calculate radial wall area in [m^2]
              // Calculate final cell volume [m^3]
              BoutReal dpolsheath =
                  0.5 * (coord->dy()[i] + coord->dy()[ig]) * 1
                  / (0.5 * (sqrt(coord->g22()[i]) + sqrt(coord->g22()[ig])));
              BoutReal dtorsheath = 0.5 * (coord->dz()[i] + coord->dz()[ig]) * 0.5
                                    * (sqrt(coord->g_33()[i]) + sqrt(coord->g_33()[ig]));
              BoutReal dasheath = dpolsheath * dtorsheath; // [m^2]
              BoutReal dv =
                  coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i];

              // Calculate particle and energy fluxes of neutrals hitting the pump
              // Assume thermal velocity greater than perpendicular velocity and use it
              // for flux calc
              BoutReal pump_neutral_particle_flow = v_th * nnsheath * dasheath; // [s^-1]
              pump_neutral_particle_sink =
                  pump_neutral_particle_flow / dv
                  * (1 - multiplier); // Particle sink [s^-1 m^-3]

              // Use gamma=2.0 as per Stangeby p.69, total energy of static Maxwellian
              BoutReal pump_neutral_energy_flow =
                  2.0 * tnsheath * v_th * nnsheath * dasheath; // [W]
              pump_neutral_energy_sink =
                  pump_neutral_energy_flow / dv * (1 - multiplier); // heatsink [W m^-3]

              // Divide flows by volume to get sources
              // Save to pump diagnostic
              channel.pump_density_source(mesh->xend, iy, iz) =
                  -pump_neutral_particle_sink;
              channel.pump_energy_source(mesh->xend, iy, iz) = -pump_neutral_energy_sink;

            } else {
              // Save to wall diagnostic (pump sinks are 0 if not on pump)
              channel.wall_recycle_density_source(mesh->xend, iy, iz) +=
                  recycle_particle_flow / volume;
              channel.wall_recycle_energy_source(mesh->xend, iy, iz) +=
                  recycle_energy_flow / volume;
            }

            // Save to solver
            density_source(mesh->xend, iy, iz) +=
                recycle_particle_flow / volume - pump_neutral_particle_sink;
            energy_source(mesh->xend, iy, iz) +=
                recycle_energy_flow / volume - pump_neutral_energy_sink;
          }
        }
      }
    }

    // Recycling at the PFR edge (2D/3D only)
    if (pfr_recycle) {

      // PFR is flipped compared to edge: x=0 is at the PFR edge. Therefore outflow is
      // in the negative coordinate direction.
      Field3D radial_particle_outflow = particle_flow_xlow * -1;
      Field3D radial_energy_outflow = energy_flow_xlow * -1;

      if (mesh->firstX()) { // Only do this for the processor which has the core region
        if (!mesh->periodicY(mesh->xstart)) { // Only do this for the processor with a
                                              // periodic Y, i.e. the PFR
          for (int iy = 0; iy < mesh->LocalNy; iy++) {
            for (int iz = 0; iz < mesh->LocalNz; iz++) {

              // Volume of cell adjacent to wall which will receive source
              BoutReal volume = J(mesh->xstart, iy, iz) * dx(mesh->xstart, iy, iz)
                                * dy(mesh->xstart, iy, iz) * dz(mesh->xstart, iy, iz);

              // If cell is a pump, overwrite multiplier with pump multiplier
              BoutReal multiplier = channel.pfr_multiplier;
              if ((is_pump(mesh->xstart, iy) == 1.0) and (neutral_pump)) {
                multiplier = channel.pump_multiplier;
              }

              // Flow of recycled species back from the edge due to recycling
              // PFR edge = LHS flow of the first domain cell on the low X side
              // (mesh->xstart) Recycling source is 0 for each cell where the flow goes
              // into instead of out of the domain
              BoutReal recycle_particle_flow = 0;
              if (radial_particle_outflow(mesh->xstart, iy, iz) > 0) {
                recycle_particle_flow =
                    multiplier * radial_particle_outflow(mesh->xstart, iy, iz);
              }

              BoutReal ion_energy_flow = radial_energy_outflow(
                  mesh->xstart, iy, iz); // Ion heat flow to wall in [W]. This is on
                                         // xlow edge so take first domain cell

              // Blend fast (ion energy) and thermal (constant energy) recycling
              // Calculate returning neutral heat flow in [W]
              BoutReal recycle_energy_flow =
                  ion_energy_flow * channel.pfr_multiplier
                      * channel.pfr_fast_recycle_energy_factor
                      * channel.pfr_fast_recycle_fraction // Fast recycling part
                  + recycle_particle_flow * (1 - channel.pfr_fast_recycle_fraction)
                        * channel.pfr_energy; // Thermal recycling part

              // Calculate neutral pump neutral sinks due to neutral impingement
              // These are additional to particle sinks due to recycling
              BoutReal pump_neutral_particle_sink = 0.0;
              BoutReal pump_neutral_energy_sink = 0.0;

              // Add to appropriate diagnostic field depending if pump or not
              if ((is_pump(mesh->xstart, iy) == 1.0) and (neutral_pump)) {

                auto i = indexAt(Nn, mesh->xstart, iy, iz); // Final domain cell
                auto is = i.xp();                           // Second to final domain cell
                auto ig = i.xm();                           // First guard cell

                // Free boundary condition on Nn, Pn, Tn
                // These are NOT communicated back into state and will exist only in
                // this component This will prevent neutrals leaking through cross-field
                // transport from neutral_mixed or other components While enabling us to
                // still calculate radial wall fluxes separately here
                BoutReal nnguard = SQ(Nn[i]) / Nnlim[is];
                BoutReal tnguard = SQ(Tn[i]) / Tnlim[is];

                // Calculate wall conditions
                BoutReal nnsheath = 0.5 * (Nn[i] + nnguard);
                BoutReal tnsheath = 0.5 * (Tn[i] + tnguard);
                BoutReal v_th =
                    0.25
                    * sqrt(8 * tnsheath / (PI * AAn)); // Stangeby p.69 eqns. 2.21, 2.24

                // Convert dy to poloidal length: dl = dy * sqrt(g22) = dy * h_theta
                // Convert dz to toroidal length:  = dz*sqrt(g_33) = dz * R = 2piR
                // Calculate radial wall area in [m^2]
                // Calculate final cell volume [m^3]
                BoutReal dpolsheath =
                    0.5 * (coord->dy()[i] + coord->dy()[ig]) * 1
                    / (0.5 * (sqrt(coord->g22()[i]) + sqrt(coord->g22()[ig])));
                BoutReal dtorsheath =
                    0.5 * (coord->dz()[i] + coord->dz()[ig]) * 0.5
                    * (sqrt(coord->g_33()[i]) + sqrt(coord->g_33()[ig]));
                BoutReal dasheath = dpolsheath * dtorsheath; // [m^2]
                BoutReal dv =
                    coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i];

                // Calculate particle and energy fluxes of neutrals hitting the pump
                // Assume thermal velocity greater than perpendicular velocity and use
                // it for flux calc
                BoutReal pump_neutral_particle_flow =
                    v_th * nnsheath * dasheath; // [s^-1]
                pump_neutral_particle_sink =
                    pump_neutral_particle_flow / dv
                    * (1 - multiplier); // Particle sink [s^-1 m^-3]

                // Use gamma=2.0 as per Stangeby p.69, total energy of static Maxwellian
                BoutReal pump_neutral_energy_flow =
                    2.0 * tnsheath * v_th * nnsheath * dasheath; // [W]
                pump_neutral_energy_sink =
                    pump_neutral_energy_flow / dv * (1 - multiplier); // heatsink [W m^-3]

                // Divide flows by volume to get sources
                // Save to pump diagnostic
                channel.pump_density_source(mesh->xstart, iy, iz) =
                    -pump_neutral_particle_sink;
                channel.pump_energy_source(mesh->xstart, iy, iz) =
                    -pump_neutral_energy_sink;

              } else {
                // Save to wall diagnostic (pump sinks are 0 if not on pump)
                channel.wall_recycle_density_source(mesh->xstart, iy, iz) +=
                    recycle_particle_flow / volume - pump_neutral_particle_sink;
                channel.wall_recycle_energy_source(mesh->xstart, iy, iz) +=
                    recycle_energy_flow / volume - pump_neutral_energy_sink;
              }

              // Save to solver
              density_source(mesh->xstart, iy, iz) +=
                  recycle_particle_flow / volume - pump_neutral_particle_sink;
              energy_source(mesh->xstart, iy, iz) +=
                  recycle_energy_flow / volume - pump_neutral_energy_sink;
            }
          }
        }
      }
    }

    // Put the updated sources back into the state
    set<Field3D>(species_to["density_source"], density_source);
    set<Field3D>(species_to["energy_source"], energy_source);
  }
}

void Recycling::outputVars(Options& state) {

  if (neutral_pump) {
    // Save the pump mask as a time-independent field
    set_with_attrs(state[{std::string("is_pump")}], is_pump,
                   {{"standard_name", "neutral pump location"},
                    {"long_name", std::string("Neutral pump location")},
                    {"source", "recycling"}});
  }

  if (diagnose) {
    // Normalisations
    auto Nnorm = get<BoutReal>(state["Nnorm"]);
    auto Omega_ci = get<BoutReal>(state["Omega_ci"]);
    auto Tnorm = get<BoutReal>(state["Tnorm"]);
    BoutReal Pnorm = SI::qe * Tnorm * Nnorm; // Pressure normalisation

    for (const auto& channel : channels) {

      // Target recycling
      if (target_recycle) {
        set_with_attrs(
            state[{std::string("S") + channel.to + std::string("_target_recycle")}],
            channel.target_recycle_density_source,
            {{"time_dimension", "t"},
             {"units", "m^-3 s^-1"},
             {"conversion", Nnorm * Omega_ci},
             {"standard_name", "particle source"},
             {"long_name",
              std::string("Target recycling particle source of ") + channel.to},
             {"source", "recycling"}});

        set_with_attrs(
            state[{std::string("E") + channel.to + std::string("_target_recycle")}],
            channel.target_recycle_energy_source,
            {{"time_dimension", "t"},
             {"units", "W m^-3"},
             {"conversion", Pnorm * Omega_ci},
             {"standard_name", "energy source"},
             {"long_name",
              std::string("Target recycling energy source of ") + channel.to},
             {"source", "recycling"}});
      }

      // Wall recycling
      if ((sol_recycle) or (pfr_recycle)) {
        set_with_attrs(
            state[{std::string("S") + channel.to + std::string("_wall_recycle")}],
            channel.wall_recycle_density_source,
            {{"time_dimension", "t"},
             {"units", "m^-3 s^-1"},
             {"conversion", Nnorm * Omega_ci},
             {"standard_name", "particle source"},
             {"long_name",
              std::string("Wall recycling particle source of ") + channel.to},
             {"source", "recycling"}});

        set_with_attrs(
            state[{std::string("E") + channel.to + std::string("_wall_recycle")}],
            channel.wall_recycle_energy_source,
            {{"time_dimension", "t"},
             {"units", "W m^-3"},
             {"conversion", Pnorm * Omega_ci},
             {"standard_name", "energy source"},
             {"long_name", std::string("Wall recycling energy source of ") + channel.to},
             {"source", "recycling"}});
      }

      // Neutral pump
      if (neutral_pump) {

        if (channel.pump_density_source.isAllocated()) {
          set_with_attrs(state[{std::string("S") + channel.to + std::string("_pump")}],
                         channel.pump_density_source,
                         {{"time_dimension", "t"},
                          {"units", "m^-3 s^-1"},
                          {"conversion", Nnorm * Omega_ci},
                          {"standard_name", "particle source"},
                          {"long_name", std::string("Pump recycling particle source of ")
                                            + channel.to},
                          {"source", "recycling"}});

          set_with_attrs(state[{std::string("E") + channel.to + std::string("_pump")}],
                         channel.pump_energy_source,
                         {{"time_dimension", "t"},
                          {"units", "W m^-3"},
                          {"conversion", Pnorm * Omega_ci},
                          {"standard_name", "energy source"},
                          {"long_name",
                           std::string("Pump recycling energy source of ") + channel.to},
                          {"source", "recycling"}});
        } else {
          throw BoutException(
              "Error: neutral pump sources unallocated, likely because recycling "
              "on the relevant surface is disabled. Check that all boundaries with a "
              "neutral pump "
              "have recycling enabled!");
        }
      }
    }
  }
}
