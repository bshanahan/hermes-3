#include "../include/unstructured.hxx"
#include "../include/anomalous_diffusion.hxx"

#include "../include/div_ops.hxx"

#include <bout/fv_ops.hxx>
#include <bout/mesh.hxx>
#include <bout/options.hxx>
#include <bout/output_bout_types.hxx>

using bout::globals::mesh;

AnomalousDiffusion::AnomalousDiffusion(std::string name, Options& alloptions, Solver*)
    : NamedComponent(name, {readOnly("species:{name}:density", Regions::Interior),
                            readIfSet("species:{name}:{optional}", Regions::Interior),
                            readWrite("species:{name}:{output}")}) {
  // Normalisations
  const Options& units = alloptions["units"];
  const BoutReal rho_s0 = units["meters"];
  const BoutReal Omega_ci = 1. / units["seconds"].as<BoutReal>();

  const BoutReal diffusion_norm = rho_s0 * rho_s0 * Omega_ci; // m^2/s

  Options& options = alloptions[name];

  // Set in the mesh or options (or both)
  anomalous_D = 0.0;
  include_D = (mesh->get(anomalous_D, std::string("D_") + name) == 0)
              || options.isSet("anomalous_D");
  // Option overrides mesh value
  anomalous_D = options["anomalous_D"]
                    .doc("Anomalous particle diffusion coefficient [m^2/s]")
                    .withDefault(anomalous_D)
                / diffusion_norm;

  anomalous_chi = 0.0;
  include_chi = (mesh->get(anomalous_chi, std::string("chi_") + name) == 0)
                || options.isSet("anomalous_chi");
  anomalous_chi = options["anomalous_chi"]
                      .doc("Anomalous thermal diffusion coefficient [m^2/s]")
                      .withDefault(anomalous_chi)
                  / diffusion_norm;

  anomalous_nu = 0.0;
  include_nu = (mesh->get(anomalous_nu, std::string("nu_") + name) == 0)
               || options.isSet("anomalous_nu");
  anomalous_nu = options["anomalous_nu"]
                     .doc("Anomalous momentum diffusion coefficient [m^2/s]")
                     .withDefault(anomalous_nu)
                 / diffusion_norm;

  // Set anomalous_sheath_flux manually to false so it does not appear in the log files
  // anomalous_sheath_flux has no effect when using Fci
  if (anomalous_D.isFci()) {
    anomalous_sheath_flux = false;
  } else {
    anomalous_sheath_flux = options["anomalous_sheath_flux"]
                                .doc("Allow anomalous diffusion into sheath?")
                                .withDefault<bool>(false);
  }
  // Flat cells: cross-field loss to the wall is set by wall_decay_length
  refuseOnFlatCells(anomalous_sheath_flux, "anomalous_sheath_flux");

  us_radial_only = alloptions[name]["us_radial_only"]
                       .doc("Unstructured grids: diffuse only across flux surfaces, "
                            "leaving out the poloidal part of Grad_perp?")
                       .withDefault<bool>(false);

  const BoutReal wall_decay_length =
      alloptions[name]["wall_decay_length"]
          .doc("Unstructured grids: decay length [m] of the cross-field loss to the "
               "wall. The flux through a wall face is D * n / length (and "
               "chi * n * T / length for heat), on the part of the face that "
               "faces across the flux surfaces. Zero or negative: no loss")
          .withDefault<BoutReal>(0.0);
  us_wall_inv_length = (wall_decay_length > 0.0) ? rho_s0 / wall_decay_length : 0.0;

  // Numerical safeguard for cells that hold no plasma (the equivalent on flat-cell
  // grids of low_n_diffuse_perp in evolve_density and evolve_pressure)
  const BoutReal low_n_floor_si =
      alloptions[name]["us_low_density_floor"]
          .doc("Unstructured grids: density [m^-3] below which extra "
               "cross-field diffusion keeps near-empty cells from "
               "draining further. The extra diffusivity is "
               "us_low_density_D * floor / n (n limited from below at "
               "floor / 1000), for particles, momentum and heat. Zero: off")
          .withDefault<BoutReal>(0.0);
  // Note: The density unit is read only when the safeguard is on
  us_low_n_floor = (low_n_floor_si > 0.0)
                       ? low_n_floor_si / units["inv_meters_cubed"].as<BoutReal>()
                       : 0.0;
  us_low_n_D = alloptions[name]["us_low_density_D"]
                   .doc("Unstructured grids: the diffusivity [m^2/s] of the low-density "
                        "safeguard at the floor density")
                   .withDefault<BoutReal>(1.0)
               / diffusion_norm;

  diagnose = alloptions[name]["diagnose"]
                 .doc("Output additional diagnostics?")
                 .withDefault<bool>(false);
  // Only create the operator when Fci, otherwise other operators are used
  if (anomalous_nu.isFci()) {
    dagp_op = FCI::getDagp_fv(mesh, rho_s0);
  }

  substitutePermissions("name", {name});
  substitutePermissions("optional", {"temperature", "velocity"});
  std::vector<std::string> output_vars;
  if (include_D) {
    output_vars.push_back("density_source");
    output_vars.push_back("particle_flow_xlow");
    output_vars.push_back("particle_flow_ylow");
    if (us_wall_inv_length > 0.0) {
      output_vars.push_back("wall_loss_flow");
    }
  }
  if (include_D or include_chi) {
    if (Unstructured::active()) {
      output_vars.push_back("core_energy_flow");
    }
    output_vars.push_back("energy_source");
    output_vars.push_back("energy_flow_xlow");
    output_vars.push_back("energy_flow_ylow");
  }
  if (include_D or include_nu) {
    setPermissions(readOnly(fmt::format("species:{}:AA", name)));
    output_vars.push_back("momentum_source");
    output_vars.push_back("momentum_flow_xlow");
    output_vars.push_back("momentum_flow_ylow");
  }
  substitutePermissions("output", output_vars);
}

void AnomalousDiffusion::transform_impl(GuardedOptions& state) {

  GuardedOptions species = state["species"][objectName()];

  // Diffusion operates on 2D (axisymmetric) profiles
  // Note: Includes diffusion in Y, so set boundary fluxes
  // to zero by imposing neumann boundary conditions.
  const Field3D N = GET_NOBOUNDARY(Field3D, species["density"]);

  if (Unstructured::active()) {
    // Diffusion through the faces of the flat-cell grid.
    // Core boundary values are in the ghost cells; no flux through walls.
    // Like the structured operator this includes the poloidal part of
    // Grad_perp, unless us_radial_only is set.
    const auto& us = Unstructured::get();
    const bool iso = !us_radial_only;
    const Field3D T3 = species.isSet("temperature")
                           ? GET_NOBOUNDARY(Field3D, species["temperature"])
                           : 0.0;
    const Field3D V3 = species.isSet("velocity")
                           ? GET_NOBOUNDARY(Field3D, species["velocity"])
                           : 0.0;
    // Energy that leaves the plasma through each core face, for evolve_pressure
    // (core_power_total): held in the ghost cell of the face
    Field3D core_flow{zeroFrom(N)};
    // Low-density safeguard: us_low_n_D * floor / n, negligible where there is plasma
    // (1e-7 of us_low_n_D at 1e19 m^-3 with a floor of 1e12 m^-3)
    Field3D Dlow{zeroFrom(N)};
    if (us_low_n_floor > 0.0) {
      Dlow = us_low_n_D * us_low_n_floor / floor(N, 1e-3 * us_low_n_floor);
    }
    if (include_D) {
      const Field3D D = Field3D{anomalous_D} + Dlow;
      add(species["density_source"], us.Div_a_Grad_perp_upwind(D, N, iso));
      const BoutReal AA = get<BoutReal>(species["AA"]);
      add(species["momentum_source"], us.Div_a_Grad_perp_upwind(AA * V3 * D, N, iso));
      add(species["energy_source"],
          us.Div_a_Grad_perp_upwind((3. / 2) * T3 * D, N, iso, &core_flow));
    }
    if (include_chi) {
      add(species["energy_source"],
          us.Div_a_Grad_perp_upwind((Field3D{anomalous_chi} + Dlow) * N, T3, iso,
                                     &core_flow));
    }
    if (include_D or include_chi) {
      add(species["core_energy_flow"], core_flow);
    }
    if (include_nu) {
      const BoutReal AA = get<BoutReal>(species["AA"]);
      add(species["momentum_source"],
          us.Div_a_Grad_perp_upwind(Field3D{anomalous_nu} * AA * N, V3, iso, nullptr,
                                     Unstructured::Scale::signed_));
    }
    if (us_wall_inv_length > 0.0) {
      // Cross-field loss to the wall with a decay length. The particle flow
      // through each wall face goes to the recycling component.
      const BoutReal inv = us_wall_inv_length;
      if (include_D) {
        const Field3D D{anomalous_D};
        const BoutReal AA = get<BoutReal>(species["AA"]);
        Field3D flow{zeroFrom(N)};
        flow.allocate();
        add(species["density_source"], us.wallLoss(D, N, inv, &flow));
        add(species["momentum_source"], us.wallLoss(AA * V3 * D, N, inv));
        add(species["energy_source"], us.wallLoss((3. / 2) * T3 * D, N, inv));
        set(species["wall_loss_flow"], flow);
      }
      if (include_chi) {
        add(species["energy_source"],
            us.wallLoss(Field3D{anomalous_chi} * N, T3, inv));
      }
    }
    return;
  }

  // Not averaging when in Fci
  Field2D N2D = N.isFci() ? Field2D{} : DC(N);

  const Field3D T = species.isSet("temperature")
                        ? GET_NOBOUNDARY(Field3D, species["temperature"])
                        : 0.0;

  Field2D T2D = N.isFci() ? Field2D{} : DC(T);

  const Field3D V =
      species.isSet("velocity") ? GET_NOBOUNDARY(Field3D, species["velocity"]) : 0.0;

  Field2D V2D = N.isFci() ? Field2D{} : DC(V);

  // This boundary operator does not work for Fci, so skip if Fci
  if (!anomalous_sheath_flux && !N.isFci()) {
    // Apply Neumann Y boundary condition, so no additional flux into boundary
    // Note: Not setting radial (X) boundaries since those set radial fluxes
    for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
      N2D(r.ind, mesh->ystart - 1) = N2D(r.ind, mesh->ystart);
      T2D(r.ind, mesh->ystart - 1) = T2D(r.ind, mesh->ystart);
      V2D(r.ind, mesh->ystart - 1) = V2D(r.ind, mesh->ystart);
    }
    for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
      N2D(r.ind, mesh->yend + 1) = N2D(r.ind, mesh->yend);
      T2D(r.ind, mesh->yend + 1) = T2D(r.ind, mesh->yend);
      V2D(r.ind, mesh->yend + 1) = V2D(r.ind, mesh->yend);
    }
  }

  Field3D flow_xlow, flow_ylow; // Flows through cell faces

  if (include_D) {
    // Particle diffusion. Gradients of density drive flows of particles,
    // momentum and energy. The implementation here is equivalent to an
    // advection velocity when field aligned
    //
    //  v_D = - D Grad_perp(N) / N
    //
    // When run in Fci the operator (dagp_op) is used, which is a
    // diffusion operator for curvilinear coordinates that needs special
    // variables in the grid.

    if (N.isFci()) {
      add(species["density_source"],
          (*dagp_op)(anomalous_D, N, flow_xlow, flow_ylow, false));
    } else {
      add(species["density_source"],
          Div_a_Grad_perp_upwind_flows(anomalous_D, N2D, flow_xlow, flow_ylow));
    }
    add(species["particle_flow_xlow"], flow_xlow);
    add(species["particle_flow_ylow"], flow_ylow);

    // Note: Upwind operators used, or unphysical increases
    // in temperature and flow can be produced
    auto AA = get<BoutReal>(species["AA"]);

    if (N.isFci()) {
      add(species["momentum_source"],
          (*dagp_op)(AA * V * anomalous_D, N, flow_xlow, flow_ylow, false));
    } else {
      add(species["momentum_source"],
          Div_a_Grad_perp_upwind_flows(AA * V2D * anomalous_D, N2D, flow_xlow,
                                       flow_ylow));
    }
    add(species["momentum_flow_xlow"], flow_xlow);
    add(species["momentum_flow_ylow"], flow_ylow);

    if (N.isFci()) {
      add(species["energy_source"],
          (*dagp_op)((3. / 2) * T * anomalous_D, N, flow_xlow, flow_ylow, false));
    } else {
      add(species["energy_source"],
          Div_a_Grad_perp_upwind_flows((3. / 2) * T2D * anomalous_D, N2D, flow_xlow,
                                       flow_ylow));
    }
    add(species["energy_flow_xlow"], flow_xlow);
    add(species["energy_flow_ylow"], flow_ylow);
  }

  if (include_chi) {
    // Gradients in temperature that drive energy flows
    if (N.isFci()) {
      add(species["energy_source"],
          (*dagp_op)(anomalous_chi * N, T, flow_xlow, flow_ylow, false));
    } else {
      add(species["energy_source"],
          Div_a_Grad_perp_upwind_flows(anomalous_chi * N2D, T2D, flow_xlow, flow_ylow));
    }
    add(species["energy_flow_xlow"], flow_xlow);
    add(species["energy_flow_ylow"], flow_ylow);
  }

  if (include_nu) {
    // Gradients in flow speed that drive momentum flows
    auto AA = get<BoutReal>(species["AA"]);
    if (N.isFci()) {
      add(species["momentum_source"],
          (*dagp_op)(anomalous_nu * AA * N, V, flow_xlow, flow_ylow, false));
    } else {
      add(species["momentum_source"],
          Div_a_Grad_perp_upwind_flows(anomalous_nu * AA * N2D, V2D, flow_xlow,
                                       flow_ylow));
    }
    add(species["momentum_flow_xlow"], flow_xlow);
    add(species["momentum_flow_ylow"], flow_ylow);
  }
}

void AnomalousDiffusion::outputVars(Options& state) {
  // Normalisations
  auto Omega_ci = get<BoutReal>(state["Omega_ci"]);
  auto rho_s0 = get<BoutReal>(state["rho_s0"]);
  const std::string& name = objectName();

  if (diagnose) {

    // Save particle, momentum and energy channels

    set_with_attrs(state[{std::string("anomalous_D_") + name}], anomalous_D,
                   {{"time_dimension", "t"},
                    {"units", "m^2 s^-1"},
                    {"conversion", rho_s0 * rho_s0 * Omega_ci},
                    {"standard_name", "anomalous density diffusion"},
                    {"long_name", std::string("Anomalous density diffusion of ") + name},
                    {"source", "anomalous_diffusion"}});

    set_with_attrs(state[{std::string("anomalous_Chi_") + name}], anomalous_chi,
                   {{"time_dimension", "t"},
                    {"units", "m^2 s^-1"},
                    {"conversion", rho_s0 * rho_s0 * Omega_ci},
                    {"standard_name", "anomalous thermal diffusion"},
                    {"long_name", std::string("Anomalous thermal diffusion of ") + name},
                    {"source", "anomalous_diffusion"}});

    set_with_attrs(state[{std::string("anomalous_nu_") + name}], anomalous_nu,
                   {{"time_dimension", "t"},
                    {"units", "m^2 s^-1"},
                    {"conversion", rho_s0 * rho_s0 * Omega_ci},
                    {"standard_name", "anomalous momentum diffusion"},
                    {"long_name", std::string("Anomalous momentum diffusion of ") + name},
                    {"source", "anomalous_diffusion"}});
  }
}
