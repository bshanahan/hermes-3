#pragma once
#ifndef TEMPERATURE_COUPLING_H
#define TEMPERATURE_COUPLING_H

#include "component.hxx"

#include <bout/constants.hxx>
#include <bout/utils.hxx>

#include <fmt/format.h>
#include <string>

/// Energy exchange that pulls the temperatures of two species together,
///
///   Q = 3/2 * rate * n_a n_b / (n_a + n_b) * (T_b - T_a)
///
/// added to species a and taken from species b, so the sum of their thermal
/// energies is unchanged. With a rate well above every other rate the two
/// species share one temperature, the density-weighted mean.
///
/// This is a switch for model comparisons, not a physics model: fluid neutral
/// models that solve one energy equation for ions and neutrals together
/// (SOLPS-ITER's) have the neutrals at the ion temperature everywhere. With
/// this component between a neutral species and its ion, Hermes-3 makes the
/// same assumption while the neutrals keep their own density and momentum
/// equations.
///
/// Options, in the section named after the component:
///   species_a, species_b   The two species, e.g. d and d+
///   rate                   Exchange rate [1/s]
struct TemperatureCoupling : public NamedComponent<TemperatureCoupling> {
  TemperatureCoupling(std::string name, Options& alloptions, Solver*)
      : NamedComponent(name, {readOnly("species:{a}:{inputs}"),
                              readOnly("species:{b}:{inputs}"),
                              readWrite("species:{a}:energy_source"),
                              readWrite("species:{b}:energy_source")}) {
    Options& options = alloptions[name];
    const auto& units = alloptions["units"];
    Nnorm = get<BoutReal>(units["inv_meters_cubed"]);
    Omega_ci = 1.0 / get<BoutReal>(units["seconds"]);
    Tnorm = get<BoutReal>(units["eV"]);

    a = trim(options["species_a"].doc("First species, e.g. d").as<std::string>());
    b = trim(options["species_b"].doc("Second species, e.g. d+").as<std::string>());
    rate = options["rate"]
               .doc("Rate at which the two temperatures approach each other [1/s]")
               .as<BoutReal>()
           / Omega_ci;
    diagnose = options["diagnose"]
                   .doc("Output additional diagnostics?")
                   .withDefault<bool>(false);

    substitutePermissions("a", {a});
    substitutePermissions("b", {b});
    substitutePermissions("inputs", {"density", "temperature"});
  };

  void outputVars(Options& state) override {
    if (!diagnose) {
      return;
    }
    set_with_attrs(state[fmt::format("E{}{}_couple", a, b)], exchange,
                   {{"time_dimension", "t"},
                    {"units", "W m^-3"},
                    {"conversion", SI::qe * Tnorm * Nnorm * Omega_ci},
                    {"long_name", "energy given to the first species by temperature "
                                  "coupling"},
                    {"source", "temperature_coupling"}});
  }

  static constexpr auto type = "temperature_coupling";

private:
  std::string a, b;
  BoutReal Nnorm, Omega_ci, Tnorm;
  BoutReal rate; ///< normalised
  bool diagnose;
  Field3D exchange;

  void transform_impl(GuardedOptions& state) override {
    auto sp_a = state["species"][a];
    auto sp_b = state["species"][b];
    const Field3D Na = floor(get<Field3D>(sp_a["density"]), 0.0);
    const Field3D Nb = floor(get<Field3D>(sp_b["density"]), 0.0);
    const Field3D Ta = get<Field3D>(sp_a["temperature"]);
    const Field3D Tb = get<Field3D>(sp_b["temperature"]);

    exchange = 1.5 * rate * Na * Nb / floor(Na + Nb, 1e-30) * (Tb - Ta);
    add(sp_a["energy_source"], exchange);
    subtract(sp_b["energy_source"], exchange);
  };
};

namespace {
RegisterComponent<TemperatureCoupling> register_temperature_coupling;
}

#endif // TEMPERATURE_COUPLING_H
