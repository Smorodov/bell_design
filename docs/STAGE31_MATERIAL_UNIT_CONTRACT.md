# Stage 31 — Material unit contract

## Established source convention

`BellMaterial` continues to store: Young's modulus in MPa, Poisson ratio as a dimensionless ratio, and density in tonne/mm^3. This stage deliberately preserves existing preset numbers and does not migrate persisted JSON values.

## Shared conversions

All conversion from this legacy material convention into SI is centralized in `src/math/units.hpp`:

- `megapascals_to_pascals`: multiply by 10^6.
- `tonnes_per_cubic_millimetre_to_kilograms_per_cubic_metre`: multiply by 10^12.

Cylindrical FEM model construction and clapper Hertz-contact calculations use the shared Young's-modulus conversion. FEM density conversion uses the shared density helper. New call sites must use these helpers rather than embedding factors.

## Scope and limitations

This is a centralization of conversion behavior, not a full dimensional-type system. Function signatures still use `double`; dimensions are expressed in names and documentation. No material preset, constitutive equation, physical scaling law, target profile, or optimizer objective was changed. Mass, inertia, stiffness, pressure, time and frequency conversions are not claimed to be fully audited by this stage.

## Validation

`unit_conversion_contract` checks reference values: 11,000 MPa becomes 1.1e10 Pa; 8.6e-9 tonne/mm^3 becomes 8,600 kg/m^3. Targeted GCC 14.2 / C++17 Release validation on 2026-12-18:

- `bell` built successfully.
- `unit_conversion_contract`, `clapper_scaling_contract`, `cylindrical_bell_geometry_path_contract`, and `cylindrical_internal_solver_compare` built successfully.
- CTest: 4/4 passed.
- All 27 project JSON files parsed; local Markdown links checked with no broken links.
- Full all-target CTest and Windows/MSYS2 validation were not run.
