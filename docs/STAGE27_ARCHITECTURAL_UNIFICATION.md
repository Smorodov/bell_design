# Stage 27 — architectural unification, first pass (2026-12-18)

## Scope

Stage 27 begins the project-wide consistency work without changing the optimizer objective, target-frequency definitions, geometry parameterization, or physical excitation models. The work consolidates three duplicated mechanisms that had independently implemented the same contract.

## Canonical geometry JSON loading

The command implementations in `synth-geometry`, `synth-contact` (including its clapper path), and `export-wrl` now call `BellOptimizer::loadBellGeometryJson()` from `src/core/bell_geometry_json.*`.

The loader requires a `geometry` object and finite numeric values for `H`, `R_mouth`, `t_top`, and `t_bottom`, plus an array of finite numeric `r_knots`. `ellipticity` is optional and defaults to 1.0 for legacy circular profiles. The completed `BellGeometry` is validated once through `BellGeometry::isValid()` before any consumer receives it. Geometry lengths are millimetres; `r_knots` are normalized radial values.

`BellGeometry::isValid()` now rejects non-finite dimensions and knot values as well as values outside the existing physical ranges. The starter `bells/best_geometry.json` remains a five-knot seed; Stage 27 does not rewrite it or force every result to have the same knot count.

## Shared numerical algorithms

- Hammer and clapper dynamics now use the same header-only classical RK4 implementation in `src/math/rk4.hpp`. Their derivative systems and physical parameters remain separate.
- Cylindrical modal tracking and the experimental cylindrical modal-field overlap now use `Math::smallestSingularValue2x2()` from `src/math/singular_values_2x2.hpp`. The implementation scales the matrix before evaluating the robust determinant/sigma-maximum expression, avoiding the cancellation-prone discriminant used by the former modal-field implementation.

## Contract coverage

`shared_geometry_and_rk4_contract` verifies loading the repository seed, rejection of missing required geometry fields, RK4 accuracy on `y'=y`, and representative/near-degenerate 2x2 singular values.

## Validation performed

- Release CMake configure succeeded (GCC 14.2, C++17).
- `bell` target built successfully.
- `bell_experimental` target built successfully, including the unified modal-field overlap implementation.
- Five focused CTests passed: `shared_geometry_and_rk4_contract`, `target_profile_loader_contract`, `modal_family_tracking`, `meridian_endpoint_tangency_contract`, and `cylindrical_modal_family_tracking`.
- `bell export-wrl bells/best_geometry.json` completed successfully and exported a 16,320-polygon model.
- Full CTest suite and Windows/MSYS2 validation were not run.

## Remaining unification work

This is a first pass, not a claim that the whole project is now fully uniform. Further audits remain for CLI/global option ownership (including `--workdir`), JSON schema/version policy across evolution/target/synthesis/material files, common finite/range validation helpers, duplicated unit conversions, and run-script conventions. These should be addressed in separate stages with compatibility tests before moving or deleting more files under `bells/`.
