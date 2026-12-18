# BellOptimizer 1.2.185 — Stage 28 versioned configuration contract

BellOptimizer is a C++17 research application for round-bell profile optimization, cylindrical/Fourier modal analysis, localized contact simulation and audio synthesis. Its structural model is a reduced-order meridional Q4 cylindrical FEM model with Fourier harmonics; it is not a general-purpose 3-D FEM package.

## Current scope and status

- Active line: round bells with round profiles. Chinese-bell work is isolated under `research/chinese_bell/` and excluded from the normal build.
- Default optimization objective: `frequency_profile`. `clapper_acoustic` remains experimental and is not calibrated against measured hardware.
- Orthodox and Western/European target profiles are separate JSON configurations. Their seed profiles are resampled to the configured `num_knots` count.
- Geometry variables are normalized radii at equally spaced heights. Knot heights are currently fixed; increasing `num_knots` adds radial shape variables but does not make knot heights adaptive.
- `synth-geometry` is a modal preview. `synth-contact` simulates a localized striker impact and directional radiation; the two paths are not interchangeable.
- Peak-normalized audio is for auditioning. `--normalization none` preserves a relative float32 pressure-proxy level, not calibrated pascals or SPL.
- Sorted-index target selection is still a provisional frequency-order convention, not a calibrated physical modal-family classifier.

## Quick start

Windows/MSYS2 UCRT64:

```bat
build.cmd
test.cmd
run_orthodox_880.cmd
```

Portable CMake:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SMOKE_TESTS=ON -DBUILD_CHINESE_RESEARCH=OFF
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

The six `run_orthodox_*.cmd` and `run_western_*.cmd` launchers create isolated folders under `runs/`. Each run optimizes a geometry, writes `best_geometry.json`, creates audio in `audio/`, and exports a VRML 2.0 model in the sibling `model/` directory. The 3D model is always exported from that run’s own optimized `best_geometry.json`, never from the generic starter geometry in `bells/`. The launcher also attempts localized contact synthesis; that stage is computationally more expensive and its completion depends on mesh and modal-solver cost. The per-case result layout is `runs/<profile>_<frequency>Hz/{best_geometry.json,audio/,model/}`.

## Documentation map

- [Project guide](docs/PROJECT_GUIDE.md) — current architecture, configuration, geometry representation and command workflows.
- [Russian run guide](docs/RUN_OPTIMIZATION_EXAMPLES_RU.md) — Windows launchers and output locations.
- [Validation status](docs/VALIDATION.md) — verified results, limits and outstanding validation gates.
- [Development workflow](docs/DEVELOPMENT.md) — change discipline and release checklist.
- [Stage 26 maintenance review](docs/STAGE26_DOCUMENTATION_AND_CHAIN_REVIEW.md).
- [Stage 27 architectural unification](docs/STAGE27_ARCHITECTURAL_UNIFICATION.md).
- [Stage 28 versioned configuration contract](docs/STAGE28_VERSIONED_CONFIGURATION_CONTRACT.md).
- [Stage 20 modal quality audit](docs/MODAL_SPECTRAL_QUALITY_AUDIT_STAGE20.md).
- [Stage 21 mesh/contact audit](docs/STAGE21_ROUND_BELL_SCALE_MESH_CONTACT_AUDIT.md).
- [Stage 22 modal truncation audit](docs/STAGE22_MODAL_TRUNCATION_FEEDBACK_AUDIT.md).
- [Stage 23 VRML exporter](docs/STAGE23_VRML_3D_MODEL_GENERATOR.md).
- [Stages 24–25 geometry and modal tracking](docs/STAGE24_MERIDIAN_ORTHODOX_PROFILE.md), [Stage 25](docs/STAGE25_SORTED_MODE_TRACKING_FIX.md).
- [Consolidated numerical research](research/CONSOLIDATED_NUMERICAL_RESULTS.md), [bronze damping reference](research/BELL_BRONZE_MODAL_DAMPING.md), and [finite-distance radiation validation](research/FINITE_DISTANCE_MULTI_MODE_VALIDATION.md).

## Source layout

- `src/core/` — geometry, materials, optimization and candidate evaluation.
- `src/fem/` — cylindrical Q4 assembly, sparse eigensolver and modal evaluation.
- `src/excitation/` — localized striker, hammer contact and internal clapper dynamics.
- `src/acoustics/`, `src/audio/`, `src/synthesis/` — radiation, pressure and WAV generation.
- `src/commands/` — CLI commands.
- `src/export/` — 3-D model export.
- `tests/` — regression contracts and numerical audits.
- `research/` — reproducible research fixtures and non-production investigations.

### Architectural consistency

The first shared contracts for geometry JSON loading, RK4 integration, and 2x2 singular values are documented in [Stage 27](docs/STAGE27_ARCHITECTURAL_UNIFICATION.md). Stage 30 centralizes geometric millimetre/metre conversions in [the shared physical-units contract](docs/STAGE30_SHARED_PHYSICAL_UNITS.md). Stage 28 adds a shared version validator for target, evolution, and synthesis JSON. CLI ownership, unit-conversion helpers, and run-script conventions remain staged work.
