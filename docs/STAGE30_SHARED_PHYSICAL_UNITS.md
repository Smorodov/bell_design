# Stage 30 — shared physical length conversions

## Scope

Bell geometry and meridional profiles are represented in millimetres. FEM, radiation, synthesis geometry and VRML output consume SI lengths in metres. Stage 30 introduces the shared header `src/math/units.hpp` with `Units::millimetres_to_metres()` and `Units::metres_to_millimetres()`.

## Migrated call sites

- FEM conversion of mesh nodes, profiles, arc length and wall thickness to SI.
- Directional radiation integration coordinates and segment lengths.
- Finite-distance radiation coordinates and integration sub-length.
- VRML vertex coordinates (metres, as required by the exporter contract).
- Geometry-based modal synthesis dimensions.

The helper names state both source and destination units. They are intentionally narrow conversion functions: they do not validate values or infer dimensions.

## Deliberately not changed

- Material conversion from MPa and tonne/mm^3 to Pa and kg/m^3 remains documented at the FEM material boundary and needs a separate typed contract.
- Time constants, acoustic thresholds, solver tolerances and dimensionless `1e-3` values were not replaced merely because their numeric spelling resembles a unit conversion.
- Clapper similarity laws and Hertz stiffness scaling were not modified.
- Geometry storage remains in millimetres for compatibility with the existing JSON and geometry model.

## Validation

`unit_conversion_contract` checks 1000 mm = 1 m, representative bell dimensions, both conversion round trips and zero. The Stage 30 validation run built `bell`, `bell_experimental`, and the five targeted test executables. CTest passed 5/5: `unit_conversion_contract`, `vrml_export_contract`, `directional_radiation_equivalence`, `finite_distance_radiation_contract`, and `cylindrical_axis_regularity_contract`. Full CTest and Windows/MSYS2 validation were not run.
