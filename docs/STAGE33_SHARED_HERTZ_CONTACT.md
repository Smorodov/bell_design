# Stage 33 — Shared Hertz-contact material law

Date: 2026-12-18

## Scope

This stage removes a duplicated implementation of the spherical Hertz effective-modulus calculation. The calculation is now centralized in `src/excitation/hertz_contact.hpp` and shared by:

- `makeScaledClapperDynamicsConfig()` for geometry-scaled internal clapper simulations;
- `synth-contact` / `synth-clapper` when a material-derived contact coefficient is needed.

## Contract

Inputs are tip and bell Young's moduli in Pa, Poisson ratios (dimensionless), and spherical tip radius in metres. The output is the coefficient `k` in:

`F = k * delta^(3/2)`

with units N/m^(3/2), using:

`1/E_eff = (1 - nu_tip^2)/E_tip + (1 - nu_bell^2)/E_bell`

`k = (4/3) * E_eff * sqrt(R)`

The helper rejects non-finite or non-positive moduli/radius and Poisson ratios outside `(-1, 0.5)`. Output values are reset to zero on failure. It can also return the effective modulus for synthesis metadata.

An explicit user-provided `--hertz-stiffness` remains authoritative; the material-derived coefficient is still calculated for validation and reporting. No contact force law, damping assumption, plasticity model, energy equation, or similarity exponent was changed.

## Validation

- CMake Release configure: passed.
- Targets `bell`, `clapper_scaling_contract`, `clapper_dynamics_contract`, `hammer_contact_contract`, and `clapper_acoustic_objective_contract`: built successfully.
- Targeted CTest: 4/4 passed (`hammer_contact_contract`, `clapper_dynamics_contract`, `clapper_acoustic_objective_contract`, `clapper_scaling_contract`).
- Full CTest and Windows/MSYS2 validation were not run.
