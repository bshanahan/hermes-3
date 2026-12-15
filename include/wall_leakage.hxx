#pragma once
#ifndef WALL_LEAKAGE_H
#define WALL_LEAKAGE_H

#include "component.hxx"
#include "unstructured.hxx"

#include <bout/constants.hxx>
#include <bout/mesh.hxx>
#include <bout/utils.hxx>

#include <algorithm>
#include <cmath>
#include <fmt/format.h>
#include <string>
#include <vector>

/// Leakage of plasma through wall faces of a flat-cell (unstructured) grid,
/// for a grid edge that lies in the plasma and not on the vessel: the radial
/// edge of a SOLPS-ITER grid, where the same condition is used
/// (BCCON = 10, BCENE = BCENI = 14).
///
/// Through each chosen face, per unit area across the flux surfaces,
///   particles of the ion species   particles * n_f * c_s
///   heat of ions and of electrons  energy * n_f * T_f * c_s   (conduction and convection)
/// with c_s = sqrt((T_e,f + T_i,f) / m_i). n_f and T_f are the values on the
/// face. They follow from the cell values by equating the flow above with the
/// cross-field diffusion over the distance d from the cell centre to the face:
///   D (n - n_f) / d                       = particles * c_s * n_f
///   chi n (T - T_f) / d + 3/2 T_f Gamma   = energy * c_s * n_f * T_f
/// (the convective part as in anomalous_diffusion). Without the face values the
/// flow would be taken at the cell centre, which overestimates it where the
/// profiles fall steeply towards the edge.
///
/// The ions take their parallel momentum with them. Their flow through each face
/// is passed to the recycling component (species:<ion>:wall_loss_flow), which
/// returns it as neutrals like any other ion flow to a wall face.
///
/// Options, in the section named after the component:
///   ion        Ion species, e.g. d+
///   electrons  Electron species (default e)
///   particles  Leakage factor of the particle flow (e.g. 1.5e-3)
///   energy     Leakage factor of the heat flow (e.g. 1.5e-2)
///   labels     Face labels of the grid file that leak, e.g. "-44, -43, -42"
///   boxes      or: wall faces in these boxes, "Rmin, Rmax, Zmin, Zmax | ..." [m]
/// The diffusion coefficients are those of anomalous_diffusion: the options
/// <species>:anomalous_D, <species>:anomalous_chi, or D_<species>, chi_<species>
/// in the grid file.
struct WallLeakage : public NamedComponent<WallLeakage> {
  WallLeakage(std::string name, Options& alloptions, Solver*)
      : NamedComponent(name, {readOnly("species:{ion}:{ion_inputs}"),
                              readOnly("species:{electrons}:{e_inputs}"),
                              readWrite("species:{ion}:{ion_outputs}"),
                              readWrite("species:{electrons}:{e_outputs}")}) {
    if (!Unstructured::active()) {
      throw BoutException("wall_leakage needs a flat-cell (unstructured) grid");
    }
    const auto& us = Unstructured::get();
    Options& options = alloptions[name];
    const auto& units = alloptions["units"];
    Nnorm = get<BoutReal>(units["inv_meters_cubed"]);
    Omega_ci = 1.0 / get<BoutReal>(units["seconds"]);
    Tnorm = get<BoutReal>(units["eV"]);
    const BoutReal rho_s0 = get<BoutReal>(units["meters"]);
    const BoutReal diffusion_norm = rho_s0 * rho_s0 * Omega_ci; // m^2/s

    ion = trim(options["ion"].doc("Ion species that leaks, e.g. d+").as<std::string>());
    electrons = trim(
        options["electrons"].doc("Electron species").withDefault<std::string>("e"));
    alpha_n = options["particles"]
                  .doc("Leakage factor of the particle flow: particles * n * c_s")
                  .withDefault<BoutReal>(0.0);
    alpha_e = options["energy"]
                  .doc("Leakage factor of the heat flow of each species: "
                       "energy * n * T * c_s")
                  .withDefault<BoutReal>(0.0);
    diagnose = options["diagnose"]
                   .doc("Output additional diagnostics?")
                   .withDefault<bool>(false);

    if (alloptions[ion].isSet("wall_decay_length")
        and alloptions[ion]["wall_decay_length"].as<BoutReal>() > 0.0) {
      throw BoutException("wall_leakage: {}:wall_decay_length is also set; both give the "
                          "ion flow to the wall",
                          ion);
    }

    active_face.assign(us.nfaces, false);
    std::vector<int> chosen;
    if (options.isSet("labels")) {
      chosen = us.wallFacesWithLabels(
          options["labels"]
              .doc("Face labels of the grid file that leak, e.g. '-44, -43, -42'")
              .as<std::string>());
    } else {
      chosen = us.wallFacesInBoxes(
          options["boxes"]
              .doc("Wall faces that leak, as boxes 'Rmin, Rmax, Zmin, Zmax | ...' in metres")
              .as<std::string>());
    }
    BoutReal area = 0.0;
    for (const int f : chosen) {
      active_face[f] = true;
      area += TWOPI * us.wall_perp_area[f] * SQ(us.length_norm);
    }
    output.write("\twall_leakage: {} faces on this processor, {:.4f} m^2 across the flux "
                 "surfaces\n",
                 chosen.size(), area);

    D_i = coefficient(alloptions, ion, "D", "anomalous_D") / diffusion_norm;
    chi_i = coefficient(alloptions, ion, "chi", "anomalous_chi") / diffusion_norm;
    chi_e = coefficient(alloptions, electrons, "chi", "anomalous_chi") / diffusion_norm;

    substitutePermissions("ion", {ion});
    substitutePermissions("electrons", {electrons});
    substitutePermissions("ion_inputs", {"AA", "density", "temperature", "velocity"});
    substitutePermissions("e_inputs", {"temperature"});
    substitutePermissions("ion_outputs", {"density_source", "momentum_source",
                                          "energy_source", "wall_loss_flow"});
    substitutePermissions("e_outputs", {"energy_source"});
  };

  void outputVars(Options& state) override {
    if (!diagnose) {
      return;
    }
    const BoutReal Pnorm = SI::qe * Tnorm * Nnorm;
    set_with_attrs(state[fmt::format("S{}_leak", ion)], particle_source,
                   {{"time_dimension", "t"},
                    {"units", "m^-3 s^-1"},
                    {"conversion", Nnorm * Omega_ci},
                    {"long_name", "particle source from leakage through the grid edge"},
                    {"source", "wall_leakage"}});
    set_with_attrs(state[fmt::format("E{}_leak", ion)], ion_energy_source,
                   {{"time_dimension", "t"},
                    {"units", "W m^-3"},
                    {"conversion", Pnorm * Omega_ci},
                    {"long_name", "ion energy source from leakage through the grid edge"},
                    {"source", "wall_leakage"}});
    set_with_attrs(state[fmt::format("E{}_leak", electrons)], electron_energy_source,
                   {{"time_dimension", "t"},
                    {"units", "W m^-3"},
                    {"conversion", Pnorm * Omega_ci},
                    {"long_name",
                     "electron energy source from leakage through the grid edge"},
                    {"source", "wall_leakage"}});
  }

  static constexpr auto type = "wall_leakage";

private:
  std::string ion, electrons;
  BoutReal Nnorm, Omega_ci, Tnorm;
  BoutReal alpha_n, alpha_e;
  bool diagnose;
  std::vector<bool> active_face;
  Field3D D_i, chi_i, chi_e; ///< Cross-field coefficients, normalised
  Field3D particle_source, ion_energy_source, electron_energy_source;

  /// The coefficient anomalous_diffusion uses for this species [m^2/s]
  static Field3D coefficient(Options& alloptions, const std::string& species,
                             const std::string& mesh_prefix, const std::string& option) {
    Field3D value{0.0};
    bout::globals::mesh->get(value, mesh_prefix + "_" + species);
    if (alloptions[species].isSet(option)) {
      value = alloptions[species][option].as<Field3D>();
    }
    return value;
  }

  void transform_impl(GuardedOptions& state) override {
    const auto& us = Unstructured::get();
    auto sp_i = state["species"][ion];
    auto sp_e = state["species"][electrons];
    const Field3D N = get<Field3D>(sp_i["density"]);
    const Field3D Ti = get<Field3D>(sp_i["temperature"]);
    const Field3D V = get<Field3D>(sp_i["velocity"]);
    const Field3D Te = get<Field3D>(sp_e["temperature"]);
    const BoutReal AA = get<BoutReal>(sp_i["AA"]);

    particle_source = 0.0;
    ion_energy_source = 0.0;
    electron_energy_source = 0.0;
    particle_source.allocate();
    ion_energy_source.allocate();
    electron_energy_source.allocate();
    Field3D momentum_source{zeroFrom(N)};
    momentum_source.allocate();
    Field3D flow{zeroFrom(N)};
    flow.allocate();

    for (int f = 0; f < us.nfaces; f++) {
      if (!active_face[f] or us.wall_perp_area[f] == 0.0) {
        continue;
      }
      const int c = us.faceL[f];
      const int i = us.ys + c;
      const BoutReal n = std::max(N(0, i, 0), 0.0);
      const BoutReal te = std::max(Te(0, i, 0), 0.0);
      const BoutReal ti = std::max(Ti(0, i, 0), 0.0);
      const BoutReal d = us.face_dn[f];
      const BoutReal D = D_i(0, i, 0);
      if (n <= 0.0 or D <= 0.0) {
        continue; // nothing diffuses to the face
      }
      // Face values: three passes of the fixed point in c_s (it changes by a few
      // per cent between the cell centre and the face)
      BoutReal n_f = n, te_f = te, ti_f = ti, cs = 0.0;
      // Conduction carries what the convective 3/2 T Gamma does not
      const BoutReal conducted = std::max(alpha_e - 1.5 * alpha_n, 0.0);
      for (int pass = 0; pass < 3; pass++) {
        cs = sqrt((te_f + ti_f) / AA);
        n_f = n / (1.0 + alpha_n * cs * d / D);
        const BoutReal load = conducted * cs * (n_f / n) * d;
        te_f = (chi_e(0, i, 0) > 0.0) ? te / (1.0 + load / chi_e(0, i, 0)) : 0.0;
        ti_f = (chi_i(0, i, 0) > 0.0) ? ti / (1.0 + load / chi_i(0, i, 0)) : 0.0;
      }
      const BoutReal per_volume = us.wall_perp_area[f] / us.vol[c];
      const BoutReal gamma = alpha_n * cs * n_f; // particles per area
      particle_source(0, i, 0) -= gamma * per_volume;
      momentum_source(0, i, 0) -= AA * V(0, i, 0) * gamma * per_volume;
      ion_energy_source(0, i, 0) -= alpha_e * cs * n_f * ti_f * per_volume;
      electron_energy_source(0, i, 0) -= alpha_e * cs * n_f * te_f * per_volume;
      flow(0, us.ys + us.faceR[f], 0) += gamma * us.wall_perp_area[f];
    }
    add(sp_i["density_source"], particle_source);
    add(sp_i["momentum_source"], momentum_source);
    add(sp_i["energy_source"], ion_energy_source);
    add(sp_e["energy_source"], electron_energy_source);
    add(sp_i["wall_loss_flow"], flow);
  };
};

namespace {
RegisterComponent<WallLeakage> register_wall_leakage;
}

#endif // WALL_LEAKAGE_H
