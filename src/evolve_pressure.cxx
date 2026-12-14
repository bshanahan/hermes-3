
#include <vector>
#include <cmath>
#include <bout/boutcomm.hxx>
#include "../include/unstructured.hxx"
#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/derivs.hxx>
#include <bout/difops.hxx>
#include <bout/field.hxx>
#include <bout/field3d.hxx>
#include <bout/field_factory.hxx>
#include <bout/fv_ops.hxx>
#include <bout/globals.hxx>
#include <bout/initialprofiles.hxx>
#include <bout/invert_pardiv.hxx>
#include <bout/options.hxx>
#include <bout/output.hxx>
#include <bout/output_bout_types.hxx>
#include <bout/solver.hxx>

#include "../include/component.hxx"
#include "../include/div_ops.hxx"
#include "../include/evolve_pressure.hxx"
#include "../include/guarded_options.hxx"
#include "../include/hermes_build_config.hxx"
#include "../include/hermes_utils.hxx"
#include "../include/permissions.hxx"

#include <string>

using bout::globals::mesh;

EvolvePressure::EvolvePressure(std::string name, Options& alloptions, Solver* solver)
    : NamedComponent(name, {readOnly("species:{name}:{inputs}", Regions::Interior),
                            readWrite("species:{name}:{outputs}")}),
      name(name) {

  auto& options = alloptions[name];

  evolve_log = options["evolve_log"]
                   .doc("Evolve the logarithm of pressure?")
                   .withDefault<bool>(false);

  density_floor = options["density_floor"].doc("Minimum density floor").withDefault(1e-7);

  if (options.isSet("core_temperature")) {
    us_core_temperature =
        options["core_temperature"]
            .doc("Unstructured grids: temperature held at the core boundary [eV]. "
                 "Zero gradient if not set")
            .as<BoutReal>()
        / get<BoutReal>(alloptions["units"]["eV"]);
  }

  low_n_diffuse_perp = options["low_n_diffuse_perp"]
                           .doc("Perpendicular diffusion at low density")
                           .withDefault<bool>(false);

  temperature_floor = options["temperature_floor"]
                          .doc("Low temperature scale for low_T_diffuse_perp")
                          .withDefault<BoutReal>(0.1)
                      / get<BoutReal>(alloptions["units"]["eV"]);

  low_T_diffuse_perp = options["low_T_diffuse_perp"]
                           .doc("Add cross-field diffusion at low temperature?")
                           .withDefault<bool>(false);

  pressure_floor = density_floor * temperature_floor;

  low_p_diffuse_perp = options["low_p_diffuse_perp"]
                           .doc("Perpendicular diffusion at low pressure")
                           .withDefault<bool>(false);

  damp_p_nt = options["damp_p_nt"]
                  .doc("Damp P - N*T? Active when P < 0 or N < density_floor")
                  .withDefault<bool>(false);

  dissipative = options["dissipative"]
                    .doc("Lax flux in the parallel advection in Fci?")
                    .withDefault<bool>(mesh->isFci());

  if (evolve_log) {
    // Evolve logarithm of pressure
    solver->add(logP, std::string("logP") + name);
    // Save the pressure to the restart file
    // so the simulation can be restarted evolving pressure
    // get_restart_datafile()->addOnce(P, std::string("P") + name);

    if (!alloptions["hermes"]["restarting"]) {
      // Set logN from N input options
      initial_profile(std::string("P") + name, P);
      logP = log(P);
    } else {
      // Ignore these settings
      Options::root()[std::string("P") + name].setConditionallyUsed();
    }
  } else {
    // Evolve the pressure in time
    solver->add(P, std::string("P") + name);
  }

  bndry_flux = options["bndry_flux"]
                   .doc("Allow flows through radial boundaries")
                   .withDefault<bool>(true);

  poloidal_flows =
      options["poloidal_flows"].doc("Include poloidal ExB flow").withDefault<bool>(true);

  p_div_v = options["p_div_v"]
                .doc("Use p*Div(v) form? Default, false => v * Grad(p) form")
                .withDefault<bool>(false);

  hyper_z = options["hyper_z"].doc("Hyper-diffusion in Z").withDefault(-1.0);

  hyper_z_T = options["hyper_z_T"]
                  .doc("4th-order dissipation of temperature")
                  .withDefault<BoutReal>(-1.0);

  diagnose = options["diagnose"]
                 .doc("Save additional output diagnostics")
                 .withDefault<bool>(false);

  enable_precon = options["precondition"]
                      .doc("Enable preconditioner? (Note: solver may not use it)")
                      .withDefault<bool>(true);
  if (Unstructured::active()) {
    // The preconditioner inverts along the y index, which is not along the field
    // for flat cells
    enable_precon = false;
  }

  const Options& units = alloptions["units"];
  const BoutReal Nnorm = units["inv_meters_cubed"];
  const BoutReal Tnorm = units["eV"];
  const BoutReal Omega_ci = 1. / units["seconds"].as<BoutReal>();

  auto& p_options = alloptions[std::string("P") + name];
  source_normalisation =
      SI::qe * Nnorm * Tnorm * Omega_ci; // [Pa/s] or [W/m^3] if converted to energy
  time_normalisation = 1. / Omega_ci;    // [s]

  // Try to read the pressure source from the mesh
  // Units of Pascals per second
  source = 0.0;
  mesh->get(source, std::string("P") + name + "_src");
  // Allow the user to override the source
  source = p_options["source"]
               .doc(std::string("Source term in ddt(P") + name
                    + std::string("). Units [Pa/s], note P = 2/3 E"))
               .withDefault(source)
           / (source_normalisation);

  if (Unstructured::active() and options.isSet("core_power")) {
    // Fixed power into the plasma at the core boundary: a uniform heating
    // source in the cells next to it. With no core_temperature set the
    // boundary itself is zero-gradient, so this is the only heat input.
    const auto& us = Unstructured::get();
    const BoutReal power =
        options["core_power"]
            .doc("Unstructured grids: heating power deposited in the cells next to "
                 "the core boundary [W]")
            .as<BoutReal>();
    std::vector<char> heated(us.nlocal, 0);
    BoutReal local_volume = 0.0; // Per radian, normalised
    for (int f = 0; f < us.nfaces; f++) {
      const int c = us.faceL[f];
      if (us.face_kind[f] == Unstructured::core and heated[c] == 0) {
        heated[c] = 1;
        local_volume += us.vol[c];
      }
    }
    BoutReal volume = 0.0;
    MPI_Allreduce(&local_volume, &volume, 1, MPI_DOUBLE, MPI_SUM, BoutComm::get());
    if (volume <= 0.0) {
      throw BoutException("core_power set for {} but the grid has no core boundary", name);
    }
    // [W] -> [W/m^3] -> pressure source [Pa/s], normalised
    const BoutReal p_source = (2. / 3) * power
                              / (TWOPI * volume * std::pow(us.length_norm, 3))
                              / source_normalisation;
    us_core_source = 0.0;
    us_core_source.allocate();
    for (int c = 0; c < us.nlocal; c++) {
      if (heated[c] != 0) {
        us_core_source(0, us.ys + c, 0) = p_source;
      }
    }
    // Energy per unit time and radian, normalised like energy_source * volume
    us_core_heating = 1.5 * p_source * volume;
    us_has_core_power = true;
    us_core_power_total =
        options["core_power_total"]
            .doc("Unstructured grids: is core_power the total power crossing the core "
                 "boundary, as in SOLPS-ITER? Then the heating next to the boundary is "
                 "reduced by the energy that other terms (particle diffusion from a "
                 "fixed core density, drifts) carry in through it")
            .withDefault<bool>(true);
    output.write("\t{}: {:e} W into {:.4f} m^3 next to the core boundary\n", name, power,
                 TWOPI * volume * std::pow(us.length_norm, 3));
  }

  source_time_dependent = p_options["source_time_dependent"]
                              .doc("Use a time-dependent source?")
                              .withDefault<bool>(false);

  // If time dependent, parse the function with respect to time from the input file
  if (source_time_dependent) {
    auto str = p_options["source_prefactor"]
                   .doc("Time-dependent function of multiplier on ddt(P" + name
                        + std::string(") source."))
                   .as<std::string>();
    source_prefactor_function = FieldFactory::get()->parse(str, &p_options);
  }

  if (p_options["source_only_in_core"]
          .doc("Zero the source outside the closed field-line region?")
          .withDefault<bool>(false)) {
    if (Unstructured::active()) {
      // Flat cells: the core is the set of closed flux tubes (periodicY has no meaning)
      const auto& us = Unstructured::get();
      for (int c = 0; c < us.nlocal; c++) {
        if (us.closed[c] == 0) {
          source(0, us.ys + c, 0) = 0.0;
        }
      }
    } else {
    for (int x = mesh->xstart; x <= mesh->xend; x++) {
      if (!mesh->periodicY(x)) {
        // Not periodic, so not in core
        for (int y = mesh->ystart; y <= mesh->yend; y++) {
          for (int z = mesh->zstart; z <= mesh->zend; z++) {
            source(x, y, z) = 0.0;
          }
        }
      }
    }
    }
  }

  neumann_boundary_average_z = p_options["neumann_boundary_average_z"]
                                   .doc("Apply neumann boundary with Z average?")
                                   .withDefault<bool>(false);
  refuseOnFlatCells(neumann_boundary_average_z, "neumann_boundary_average_z");
  refuseOnFlatCells(low_n_diffuse_perp, "low_n_diffuse_perp");
  refuseOnFlatCells(low_T_diffuse_perp, "low_T_diffuse_perp");
  refuseOnFlatCells(low_p_diffuse_perp, "low_p_diffuse_perp");
  refuseOnFlatCells(hyper_z > 0.0, "hyper_z");
  refuseOnFlatCells(hyper_z_T > 0.0, "hyper_z_T");
  // flat cells always use the V * Grad(P) form
  refuseOnFlatCells(p_div_v, "p_div_v");

  numerical_viscous_heating = options["numerical_viscous_heating"]
                                  .doc("Include heating due to numerical viscosity?")
                                  .withDefault<bool>(false);

  if (mesh->isFci() && numerical_viscous_heating) {
    throw BoutException("Div_par_fvv_heating is not correctly implemented for Fci!");
  }

  if (numerical_viscous_heating) {
    fix_momentum_boundary_flux =
        options["fix_momentum_boundary_flux"]
            .doc("Fix Y boundary momentum flux to boundary midpoint value?")
            .withDefault<bool>(false);
  }

  thermal_conduction = options["thermal_conduction"]
                           .doc("Include parallel heat conduction?")
                           .withDefault<bool>(true);

  if (source_time_dependent) {
    setPermissions(readOnly("time"));
  }
  substitutePermissions("name", {name});
  substitutePermissions("inputs", {"density"});
  substitutePermissions("outputs", {"pressure", "temperature"});
}

void EvolvePressure::transform_impl(GuardedOptions& state) {

  if (evolve_log) {
    // Evolving logP, but most calculations use P
    P = exp(logP);
  }

  mesh->communicate(P);

  if (P.isFci()) {
    P.applyParallelBoundary();
  }

  if (neumann_boundary_average_z) {
    // Take Z (usually toroidal) average and apply as X (radial) boundary condition
    if (mesh->firstX()) {
      for (int j = mesh->ystart; j <= mesh->yend; j++) {
        BoutReal Pavg = 0.0; // Average P in Z
        for (int k = 0; k < mesh->LocalNz; k++) {
          Pavg += P(mesh->xstart, j, k);
        }
        Pavg /= mesh->LocalNz;

        // Apply boundary condition
        for (int k = 0; k < mesh->LocalNz; k++) {
          P(mesh->xstart - 1, j, k) = 2. * Pavg - P(mesh->xstart, j, k);
          P(mesh->xstart - 2, j, k) = P(mesh->xstart - 1, j, k);
        }
      }
    }

    if (mesh->lastX()) {
      for (int j = mesh->ystart; j <= mesh->yend; j++) {
        BoutReal Pavg = 0.0; // Average P in Z
        for (int k = 0; k < mesh->LocalNz; k++) {
          Pavg += P(mesh->xend, j, k);
        }
        Pavg /= mesh->LocalNz;

        for (int k = 0; k < mesh->LocalNz; k++) {
          P(mesh->xend + 1, j, k) = 2. * Pavg - P(mesh->xend, j, k);
          P(mesh->xend + 2, j, k) = P(mesh->xend + 1, j, k);
        }
      }
    }
  }

  auto species = state["species"][name];

  // Calculate temperature
  // Not using density boundary condition
  N = getNoBoundary<Field3D>(species["density"]);

  if (Unstructured::active()) {
    // Ghost cells: zero gradient, except a fixed temperature on the core boundary
    const auto& us = Unstructured::get();
    us.setGhosts(P);
    for (int f = 0; f < us.nfaces; f++) {
      if (us.face_kind[f] != Unstructured::core) {
        continue;
      }
      const int g = us.ys + us.faceR[f];
      const int c = us.ys + us.faceL[f];
      if (us_core_temperature) {
        P(0, g, 0) = N(0, g, 0) * (*us_core_temperature);
      } else {
        // Zero-gradient temperature, so that the core boundary conducts no
        // heat. (Copying the pressure gives the ghost a different temperature
        // whenever its density is held fixed, and conduction then carries
        // heat through the boundary: 59 kW of 160 kW in the TCV-X21 case.)
        P(0, g, 0) = N(0, g, 0) * P(0, c, 0) / softFloor(N(0, c, 0), density_floor);
      }
    }
  }
  Field3DParallel Pfloor = floor(P, 0.0);
  T = Pfloor / softFloor(N, density_floor);
  Pfloor = N * T; // Ensure consistency

  set(species["pressure"], Pfloor);
  set(species["temperature"], T);
}

void EvolvePressure::finally(const Options& state) {

  // Get the section containing this species
  const auto& species = state["species"][name];

  // Get updated pressure and temperature with boundary conditions
  P = get<Field3D>(species["pressure"]);
  if (!P.isFci()) {
    P.clearParallelSlices();
  }

  const Field3DParallel Pfloor = floor(P, 0.0); // Restricted to never go below zero

  T = get<Field3D>(species["temperature"]);
  N = get<Field3D>(species["density"]);

  if (species.isSet("charge") and (fabs(get<BoutReal>(species["charge"])) > 1e-5)
      and state.isSection("fields") and state["fields"].isSet("phi")) {
    // Electrostatic potential set and species is charged -> include ExB flow

    const Field3D phi = get<Field3D>(state["fields"]["phi"]);

    ddt(P) = -Div_n_bxGrad_f_B_XPPM(P, phi, bndry_flux, poloidal_flows, true);
  } else {
    ddt(P) = 0.0;
  }

  if (species.isSet("velocity")) {
    const Field3D V = get<Field3D>(species["velocity"]);

    // Typical wave speed used for numerical diffusion
    Field3DParallel fastest_wave;
    if (state.isSet("fastest_wave")) {
      fastest_wave = get<Field3D>(state["fastest_wave"]);
    } else {
      const BoutReal AA = get<BoutReal>(species["AA"]);
      fastest_wave = sqrt(T / AA);
    }

    if (Unstructured::active()) {
      // V * Grad(P) form
      const auto& us = Unstructured::get();
      ddt(P) -= (5. / 3) * us.Div_par_mod(P, V, fastest_wave);
      E_VgradP = V * us.Grad_par(P);
      ddt(P) += (2. / 3) * E_VgradP;
      flow_ylow_advection = 0.0;
    } else if (p_div_v) {
      // Use the P * Div(V) form
      ddt(P) -= FV::Div_par_mod<hermes::Limiter>(P, V, fastest_wave, flow_ylow_advection,
                                                 true, dissipative);

      // Work done. This balances energetically a term in the momentum equation
      E_PdivV = -Pfloor * Div_par(V.asField3DParallel());
      ddt(P) += (2. / 3) * E_PdivV;

    } else {
      // Use V * Grad(P) form
      // Note: A mixed form has been tried (on 1D neon example)
      //       -(4/3)*FV::Div_par(P,V) + (1/3)*(V * Grad_par(P) - P * Div_par(V))
      //       Caused heating of charged species near sheath like p_div_v
      ddt(P) -= (5. / 3)
                * FV::Div_par_mod<hermes::Limiter>(
                    P, V, fastest_wave, flow_ylow_advection, true, dissipative);
      E_VgradP = V * Grad_par(P.asField3DParallel());
      ddt(P) += (2. / 3) * E_VgradP;
    }
    flow_ylow_advection *= 5. / 2; // Energy flow
    flow_ylow = flow_ylow_advection;

    if (state.isSection("fields") and state["fields"].isSet("Apar_flutter")) {
      // Magnetic flutter term
      const Field3D Apar_flutter = get<Field3D>(state["fields"]["Apar_flutter"]);
      ddt(P) -= (5. / 3) * Div_n_g_bxGrad_f_B_XZ(P, V, -Apar_flutter);
      ddt(P) += (2. / 3) * V * bracket(P, Apar_flutter, BRACKET_ARAKAWA);
    }

    if ((numerical_viscous_heating || diagnose) and Unstructured::active()) {
      // Not implemented on unstructured grids
      if (numerical_viscous_heating) {
        throw BoutException("numerical_viscous_heating is not available on unstructured grids");
      }
      Sp_nvh = 0.0;
      flow_ylow_viscous_heating = 0.0;
    } else if (numerical_viscous_heating || diagnose) {
      // Viscous heating coming from numerical viscosity from the Lax flux
      const Field3D Nlim = softFloor(N, density_floor);
      const BoutReal AA = get<BoutReal>(species["AA"]); // Atomic mass
      Sp_nvh = (2. / 3) * AA
               * FV::Div_par_fvv_heating(Nlim, V, fastest_wave, flow_ylow_viscous_heating,
                                         fix_momentum_boundary_flux);
      flow_ylow_viscous_heating *= AA;
      flow_ylow += flow_ylow_viscous_heating;
      if (numerical_viscous_heating) {
        ddt(P) += Sp_nvh;
      }
    }
  } else if (diagnose) {
    flow_ylow = 0;
  }

  if (species.isSet("low_n_coeff")) {
    // Low density parallel diffusion
    const Field3D low_n_coeff = get<Field3D>(species["low_n_coeff"]);
    ddt(P) += FV::Div_par_K_Grad_par(low_n_coeff * T, N)
              + FV::Div_par_K_Grad_par(low_n_coeff, P);
  }

  if (low_n_diffuse_perp) {
    ddt(P) +=
        Div_Perp_Lap_FV_Index(density_floor / softFloor(N, 1e-3 * density_floor), P);
  }

  if (low_T_diffuse_perp) {
    ddt(P) += 1e-4
              * Div_Perp_Lap_FV_Index(
                  floor(Field3D{temperature_floor / softFloor(T, 1e-3 * temperature_floor)
                                - 1.0},
                        0.0),
                  T);
  }

  if (low_p_diffuse_perp) {
    const Field3D Plim = softFloor(P, 1e-3 * pressure_floor);
    ddt(P) += Div_Perp_Lap_FV_Index(pressure_floor / Plim, P);
  }

  if (hyper_z > 0.) {
    ddt(P) -= hyper_z * D4DZ4_Index(P);
  }

  if (hyper_z_T > 0.) {
    ddt(P) -= hyper_z_T * D4DZ4_Index(T);
  }

  //////////////////////
  // Other sources

  if (source_time_dependent) {
    // Evaluate the source_prefactor function at the current time in seconds and scale
    // source with it
    const BoutReal time = get<BoutReal>(state["time"]);
    const BoutReal source_prefactor =
        source_prefactor_function->generate(bout::generator::Context().set(
            "x", 0, "y", 0, "z", 0, "t", time * time_normalisation));
    final_source = source * source_prefactor;
  } else {
    final_source = source;
  }

  if (us_has_core_power) {
    // Heating next to the core boundary. With core_power_total the energy
    // that other terms carry in through the boundary is taken off it, so
    // that the total power crossing the boundary is core_power (SOLPS-ITER).
    if (us_core_power_total) {
      const auto& us = Unstructured::get();
      BoutReal local_out = 0.0; // Out of the plasma through the core faces
      if (species.isSet("core_energy_flow")) {
        const Field3D flow = get<Field3D>(species["core_energy_flow"]);
        for (int f = 0; f < us.nfaces; f++) {
          if (us.face_kind[f] == Unstructured::core) {
            local_out += flow(0, us.ys + us.faceR[f], 0);
          }
        }
      }
      BoutReal out = 0.0;
      MPI_Allreduce(&local_out, &out, 1, MPI_DOUBLE, MPI_SUM, BoutComm::get());
      us_core_factor = std::max(0.0, 1.0 + out / us_core_heating);
    }
    final_source += us_core_factor * us_core_source;
  }

  Sp = final_source;
  if (species.isSet("energy_source")) {
    Sp += (2. / 3) * get<Field3D>(species["energy_source"]); // For diagnostic output
  }
#if CHECKLEVEL >= 1
  if (species.isSet("pressure_source")) {
    throw BoutException(
        "Components must evolve `energy_source` rather then `pressure_source`");
  }
#endif
  ddt(P) += Sp;

  if (damp_p_nt) {
    // Term to force evolved P towards N * T
    // This is active when P < 0 or when N < density_floor
    ddt(P) += N * T - P;
  }

  // Scale time derivatives
  if (state.isSet("scale_timederivs")) {
    ddt(P) *= get<Field3D>(state["scale_timederivs"]);
  }

  if (Unstructured::active()) {
    // Ghost cells are set by boundary conditions, not evolved
    Unstructured::get().zeroGhosts(ddt(P));
  }

  if (evolve_log) {
    ddt(logP) = ddt(P) / P;
  }

#if CHECKLEVEL >= 1
  for (const auto& i : P.getRegion("RGN_NOBNDRY")) {
    if (!std::isfinite(ddt(P)[i])) {
      throw BoutException("ddt(P{}) non-finite at {}. Sp={}\n", name, i, Sp[i]);
    }
  }
#endif

  if (diagnose) {
    // Save flows of energy if they are set

    if (species.isSet("energy_flow_xlow")) {
      flow_xlow = get<Field3D>(species["energy_flow_xlow"]);
    }
    if (species.isSet("energy_flow_ylow")) {
      flow_ylow += get<Field3D>(species["energy_flow_ylow"]);
    }
  }
}

void EvolvePressure::outputVars(Options& state) {
  // Normalisations
  auto Nnorm = get<BoutReal>(state["Nnorm"]);
  auto Tnorm = get<BoutReal>(state["Tnorm"]);
  auto Omega_ci = get<BoutReal>(state["Omega_ci"]);
  auto rho_s0 = get<BoutReal>(state["rho_s0"]);

  BoutReal Pnorm = SI::qe * Tnorm * Nnorm; // Pressure normalisation

  if (evolve_log) {
    state[std::string("P") + name].force(P);
  }

  state[std::string("P") + name].setAttributes({{"time_dimension", "t"},
                                                {"units", "Pa"},
                                                {"conversion", Pnorm},
                                                {"standard_name", "pressure"},
                                                {"long_name", name + " pressure"},
                                                {"species", name},
                                                {"source", "evolve_pressure"}});

  if (diagnose) {
    set_with_attrs(state[std::string("T") + name], T,
                   {{"time_dimension", "t"},
                    {"units", "eV"},
                    {"conversion", Tnorm},
                    {"standard_name", "temperature"},
                    {"long_name", name + " temperature"},
                    {"species", name},
                    {"source", "evolve_pressure"}});

    set_with_attrs(state[std::string("ddt(P") + name + std::string(")")], ddt(P),
                   {{"time_dimension", "t"},
                    {"units", "Pa s^-1"},
                    {"conversion", Pnorm * Omega_ci},
                    {"long_name", std::string("Rate of change of ") + name + " pressure"},
                    {"species", name},
                    {"source", "evolve_pressure"}});

    if (us_has_core_power) {
      set_with_attrs(state[std::string("P") + name + "_core_heating_fraction"],
                     us_core_factor,
                     {{"time_dimension", "t"},
                      {"long_name", name + " core heating as a fraction of core_power "
                                           "(the rest comes in through the boundary)"},
                      {"source", "evolve_pressure"}});
    }
    set_with_attrs(state[std::string("SP") + name], Sp,
                   {{"time_dimension", "t"},
                    {"units", "Pa s^-1"},
                    {"conversion", Pnorm * Omega_ci},
                    {"standard_name", "pressure source"},
                    {"long_name", name + " pressure source"},
                    {"species", name},
                    {"source", "evolve_pressure"}});

    set_with_attrs(state[std::string("P") + name + std::string("_src")], final_source,
                   {{"time_dimension", "t"},
                    {"units", "Pa s^-1"},
                    {"conversion", Pnorm * Omega_ci},
                    {"standard_name", "pressure source"},
                    {"long_name", name + " pressure source"},
                    {"species", name},
                    {"source", "evolve_pressure"}});

    if (p_div_v) {
      if (E_PdivV.isAllocated()) {
        set_with_attrs(state["E" + name + "_PdivV"], E_PdivV,
                       {{"time_dimension", "t"},
                        {"units", "W / m^-3"},
                        {"conversion", Pnorm * Omega_ci},
                        {"standard_name", "energy source"},
                        {"long_name", name + " energy source due to pressure gradient"},
                        {"species", name},
                        {"source", "evolve_pressure"}});
      }
    } else {
      if (E_VgradP.isAllocated()) {
        set_with_attrs(state["E" + name + "_VgradP"], E_VgradP,
                       {{"time_dimension", "t"},
                        {"units", "W / m^-3"},
                        {"conversion", Pnorm * Omega_ci},
                        {"standard_name", "energy source"},
                        {"long_name", name + " energy source due to pressure gradient"},
                        {"species", name},
                        {"source", "evolve_pressure"}});
      }
    }

    if (flow_xlow.isAllocated()) {
      set_with_attrs(
          state[fmt::format("ef{}_tot_xlow", name)], flow_xlow,
          {{"time_dimension", "t"},
           {"units", "W"},
           {"conversion", rho_s0 * SQ(rho_s0) * Pnorm * Omega_ci},
           {"standard_name", "power"},
           {"long_name", name + " power through X cell face. Note: May be incomplete."},
           {"species", name},
           {"source", "evolve_pressure"}});
    }
    if (flow_ylow.isAllocated()) {
      set_with_attrs(
          state[fmt::format("ef{}_tot_ylow", name)], flow_ylow,
          {{"time_dimension", "t"},
           {"units", "W"},
           {"conversion", rho_s0 * SQ(rho_s0) * Pnorm * Omega_ci},
           {"standard_name", "power"},
           {"long_name", name + " power through Y cell face. Note: May be incomplete."},
           {"species", name},
           {"source", "evolve_pressure"}});
    }

    if (flow_ylow_advection.isAllocated()) {
      set_with_attrs(state[fmt::format("ef{}_adv_ylow", name)], flow_ylow_advection,
                     {{"time_dimension", "t"},
                      {"units", "W"},
                      {"conversion", rho_s0 * SQ(rho_s0) * Pnorm * Omega_ci},
                      {"standard_name", "power"},
                      {"long_name", name + " advected energy flow through Y cell face."},
                      {"species", name},
                      {"source", "evolve_pressure"}});
    }

    if (flow_ylow_viscous_heating.isAllocated()) {
      set_with_attrs(
          state[fmt::format("ef{}_visc_heat_ylow", name)], flow_ylow_viscous_heating,
          {{"time_dimension", "t"},
           {"units", "W"},
           {"conversion", rho_s0 * SQ(rho_s0) * Pnorm * Omega_ci},
           {"standard_name", "power"},
           {"long_name",
            name
                + " energy flow due to Lax flux numerical viscosity through Y cell face"},
           {"species", name},
           {"source", "evolve_pressure"}});
    }

    if (numerical_viscous_heating) {
      set_with_attrs(
          state[std::string("E") + name + std::string("_nvh")], Sp_nvh * 3 / .2,
          {{"time_dimension", "t"},
           {"units", "W"},
           {"conversion", Pnorm * Omega_ci},
           {"standard_name", "energy source"},
           {"long_name", name + " energy source from numerical viscous heating"},
           {"species", name},
           {"source", "evolve_pressure"}});
    }
  }
}

void EvolvePressure::precon(const Options& state, BoutReal gamma) {
  // Note: This preconditioner handles the conduction term in the
  // equation. That term is actually calculated elsewhere (e.g.,
  // BraginskiiConduction), so doing the preconditioning here breaks
  // encapsulation to some extent. However, it is not expected that
  // there will be any need to change the preconditioner in the near
  // future and the current preconditioner should work well-enough for
  // any implementation of conduction. Therefore, we are just leaving
  // this as is for now.
  if (!(enable_precon and thermal_conduction)) {
    return; // Disabled
  }

  static std::unique_ptr<InvertParDiv> inv;
  if (!inv) {
    // Initialise parallel inversion class
    inv = InvertParDiv::create();
    inv->setCoefA(1.0);
  }
  const auto& species = state["species"][name];
  const Field3D N = get<Field3D>(species["density"]);

  // Set the coefficient in Div_par( B * Grad_par )
  Field3D coef = -(2. / 3) * gamma * get<Field3D>(species["kappa_par"])
                 / softFloor(N, density_floor);

  if (state.isSet("scale_timederivs")) {
    coef *= get<Field3D>(state["scale_timederivs"]);
  }

  inv->setCoefB(coef);
  Field3D dT = ddt(P);
  dT.applyBoundary("neumann");
  ddt(P) = inv->solve(dT);
}
