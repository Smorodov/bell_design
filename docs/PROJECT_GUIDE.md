# BellOptimizer — project guide

This document describes the current supported project structure and workflows. The latest maintenance review is [Stage 26](STAGE26_DOCUMENTATION_AND_CHAIN_REVIEW.md); material unit conversions are centralized as documented in [Stage 31](STAGE31_MATERIAL_UNIT_CONTRACT.md). Verified measurements and known gaps are tracked in [VALIDATION.md](VALIDATION.md); the development/release procedure is in [DEVELOPMENT.md](DEVELOPMENT.md).

## 1. Scope

BellOptimizer is a C++17 application for round-bell profile optimization, cylindrical/Fourier modal analysis, localized contact simulation and audio synthesis. The structural model is a reduced-order meridional Q4 cylindrical FEM model with Fourier harmonics, not a general-purpose 3-D FEM package.

The active production line is round bells with round profiles. Chinese-bell work is isolated under `research/chinese_bell/` and excluded from the normal build. The default objective is `frequency_profile`; `clapper_acoustic` is an experimental alternative and is not calibrated against measured hardware.

## 2. Build and tests

Windows/MSYS2 UCRT64:

```bat
build.cmd
test.cmd
```

Portable CMake:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SMOKE_TESTS=ON -DBUILD_CHINESE_RESEARCH=OFF
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

`build.cmd` configures and builds; it does not run tests. CalculiX is optional and used only for external reference checks. See [DEVELOPMENT.md](DEVELOPMENT.md) before changing the numerical model or preparing a release.

## 3. Main commands

```text
bell optimize [--solver=ccx|internal] [--workdir DIR] [--evolution FILE] [--targets FILE]
bell synth [file.dat] [--workdir DIR]
bell export-wrl [geometry.json] [--output bell.wrl] [--max-polygons 200000]
bell synth-geometry [geometry.json] [--ellipticity q] [--output file.wav] [--workdir DIR]
bell synth-contact [geometry.json] [--output file.wav] [--mesh-nodes n] [--modal-max-modes n] [--normalization peak|none]
bell synth-clapper [geometry.json] [--output file.wav] [--mesh-nodes n] [--modal-max-modes n] [--normalization peak|none]
```

`--workdir` changes the working directory before relative paths are resolved. Use a separate working directory for each independent optimization: each run writes its own `best_geometry.json` and may use an existing geometry there as an initial guess.

`export-wrl` writes a closed VRML 2.0 bell shell in meters, subject to the configured polygon ceiling. See [Stage 23](STAGE23_VRML_3D_MODEL_GENERATOR.md).

## 4. Physical units and materials

`BellMaterial` retains its established input convention: Young's modulus `E` is in MPa, Poisson ratio `nu` is dimensionless, and density `rho` is in tonne/mm^3. SI FEM and contact calculations must convert these values through `math/units.hpp` (`megapascals_to_pascals` and `tonnes_per_cubic_millimetre_to_kilograms_per_cubic_metre`). Do not repeat conversion factors at call sites. Geometry inputs remain millimetres and use the same shared unit module for metre conversion. These helpers convert values only; they do not validate physical ranges or provide compile-time dimensional types.

## 5. Profiles and optimization settings

Target profiles use JSON schema v2. The `bells/targets*.json` files define acoustic targets; `bells/evolution*.json` files define search settings, material and `seed_family`. Profile names are descriptive metadata, not hidden scoring switches. Schema v1 is not supported.

Bundled demonstration profiles:

- Western: `targets_western_220.json`, `targets_western_440.json`, `targets_western_880.json` with `evolution_european.json`.
- Orthodox: `targets_orthodox_220.json`, `targets_orthodox_440.json`, `targets_orthodox_880.json` with `evolution_orthodox.json`.

The Western minor-third reference is `Hum : Prime : Tierce : Quint : Nominal = 0.5 : 1 : 1.2 : 1.5 : 2`; the major-third variant uses 1.25 for Tierce. The Orthodox/Sysoi ratios are an experimental target based on one historical exemplar, not a universal Russian bell law. See the Russian guide for source context.

The two-stage round-bell optimizer is opt-in. It evaluates candidates with a fast internal solver and optionally refines a shortlist with direct cylindrical FEM. The tested `m=0` correspondence does not establish shortlist recall over the full search domain; keep this mode disabled unless the specific experiment is designed to measure that risk.

Only `sorted_index` target selectors are currently implemented. They refer to the frequency-sorted modal array (or grouped frequency slots in the clapper objective); they do not identify a calibrated physical modal family. Stage 25 ensures modal-family diagnostics do not reorder the array used by sorted-index targets.

## 5. Geometry parameterization — important

The profile is stored as `geometry.r_knots`, a sequence of normalized radii from 0 to 1. The corresponding heights are **not independently optimized**: `BellGeometry::getKnotZ(i)` places them uniformly from the crown to the mouth:

`z_i = i * H / (N - 1)`.

The `num_knots` setting in the evolution JSON controls the requested number of radial profile values. The optimizer's seed provider resamples its selected seed family to that count. The saved `best_geometry.json` stores the actual optimized `r_knots` array; its array length is the number of knots used by that result. It is not a fixed file-wide constant. For example, the current Orthodox and European demonstration evolution files request nine knots, while the generic starter `bells/best_geometry.json` may contain a different count.

Increasing `num_knots` adds radial shape degrees of freedom, but it does not add free vertical knot positions. More knots also require adequate FEM mesh resolution; a dense profile parameterization on a coarse mesh can create poorly resolved shape changes. A knot-count comparison is meaningful only when optimization budget, initial conditions, mesh resolution and random seed policy are controlled.

The generator uses a monotone shape-preserving meridian curve with clamped endpoint tangents. The crown is represented by the spline/profile knots rather than a separately parameterized analytic spherical cap. See [Stage 24](STAGE24_MERIDIAN_ORTHODOX_PROFILE.md).

## 6. Structural, excitation and acoustic models

Material is selected by preset name in the evolution configuration. `bell_bronze_reference` is a legacy BellOptimizer engineering parameter (`E=11000 MPa`, `nu=0.34`, `rho=8.60e-9 tonne/mm^3`) with unknown calibration provenance; it is not a certified composition or a verified universal bell-bronze property. `bronze_aluminum_reference` is a mechanical reference. Chemical composition and foundry process are not modeled.

The default `frequency_profile` excitation influence is a simplified proxy. The `clapper_acoustic` path uses a planar physical pendulum, spherical Hertz contact and modal coupling. Its geometric similarity assumptions are a research model, not a universal scaling law for real clappers. Transfer fractions describe only the represented coupled model and omit unmodeled modes and several real-world loss mechanisms.


### Optional suppression of unlisted acoustic modes

The experimental `clapper_acoustic` objective can add a soft penalty for acoustic modal groups that are not named in the selected target profile. Configure it in the evolution JSON:

```json
"objective_model": "clapper_acoustic",
"unwanted_mode_suppression": {
  "enabled": true,
  "weight": 0.25,
  "relative_threshold": 0.05
}
```

The protected set is assembled dynamically from `frequency_reference.mode`, every selector in `frequency_targets`, and both `mode` and `reference_mode` selectors in `amplitude_targets`. It is an exact set, not a fixed count or a contiguous prefix. Zero-weight selectors remain protected because they are explicitly listed, but they do not activate their corresponding frequency/amplitude constraint. Any selector outside the available modal basis is ignored only when its configured weight is zero; active out-of-range selectors remain invalid.

For each unlisted degeneracy group, pressure amplitude is compared with the strongest explicitly configured group. Only the amount above `relative_threshold` is penalized. The RMS of these excesses is multiplied by `weight` and added to frequency and amplitude errors. RMS normalization keeps the penalty scale from growing simply because a candidate produced more computed modes. Degenerate pairs continue to use the existing root-sum-square group pressure, so the penalty does not depend on the arbitrary eigenvector basis inside a pair.

The option is disabled by default and rejected for `frequency_profile`; it does not change existing production runs. `bells/evolution_orthodox_acoustic.json` is an explicit starting example. The default weight and threshold are tuning parameters, not experimentally calibrated perceptual constants.

`synth-geometry` renders an axisymmetric modal preview. It is not an impact simulation. `synth-contact` uses a localized striker projection and Fourier-resolved cylindrical modes; `synth-clapper` simulates a pendulum/clapper impact. These are distinct paths and their WAV levels must not be compared as if they shared one calibrated source model.

## 7. Modal coverage and WAV normalization

See [Stage 37 — controlled physical modal count](STAGE37_CONTROLLED_MODAL_COUNT.md) for the rationale and boundary-pair rule.

The default 20-mode cap keeps routine synthesis conservative; higher counts are opt-in diagnostics. The user-facing count is an upper target for modes supplied to synthesis. The cylindrical evaluator retains a 12-candidate physical guard window to avoid truncating Fourier eigenspaces; the synthesis command budgets that window inside the target and records the target, seed and actual returned count in metadata. Filtering can leave fewer usable modes than the target. Sparse eigensolver subspace oversampling is a separate internal convergence mechanism. See [Stage 37](STAGE37_CONTROLLED_MODAL_COUNT.md). A fixed mode count does not represent a fixed absolute-frequency band when bell size changes. `synth-contact` and `synth-clapper` expand modal requests geometrically from an initial request of 20 up to `--modal-max-modes` (default 20; accepted range 20–512), stopping when the requested ceiling `min(20 kHz, 0.49 * sample_rate)` is covered, the cap is reached, or a larger solve fails. If expansion fails, the last successful lower-band result is retained and the metadata reports incomplete coverage. A cap hit is not evidence of a complete spectrum.

Both contact-driven renderers default to peak-normalized PCM16 for listening. `--normalization none` writes float32 WAV without peak gain normalization; the values preserve a relative pressure-proxy scale, not calibrated pascals or SPL. Room acoustics, microphone calibration and a validated receiver model are not included.

## 8. Output files and run scripts

The Windows launchers `run_western_220.cmd`, `run_western_440.cmd`, `run_western_880.cmd`, and their Orthodox equivalents call `run_bell_case.cmd`. Each case writes under `runs/<profile>_<frequency>Hz/`, including copies of its evolution/target JSON, `best_geometry.json`, an `audio/` folder, and a sibling `model/` folder. The model is exported by `export-wrl` from the exact `best_geometry.json` produced by that case; the generic starter `bells/best_geometry.json` is not used for case exports. `run_all_demo_cases.cmd` runs all six cases sequentially and can take a long time.

The modal-preview WAV is produced by `synth-geometry`. The launcher also attempts `synth-contact`, which is more expensive and may be the limiting step on a small mesh. If contact synthesis does not complete, the modal preview remains useful for listening but does not validate the localized-impact path.

`best_bell.dat` is optional legacy/external-solver modal data. The internal optimizer does not guarantee it. The starter geometry `bells/best_geometry.json` is an input seed, not proof of the geometry or knot count produced by a later optimization run.

## 9. Synthesis SDK

`BellSynthesis::bell_synthesis` is a standalone C++17 library for host applications consuming precomputed modal/acoustic boundary bundles. It excludes optimizer, mesh generation, FEM and CalculiX. Install with `cmake --install build --prefix <prefix>`, then use `find_package(BellSynthesis CONFIG REQUIRED)` and link `BellSynthesis::bell_synthesis`.

The `.bmodal`/`.acfield` data are boundary/modal caches, not full FEM restarts. The SDK does not currently provide a high-level `renderStrike()` facade, real-time callback, streaming sink, C ABI or Unity/C# binding.

## 10. Geometry and casting boundaries

Geometry validation checks positive wall thickness, thickness ratios and gradients, inner surfaces and Q4 element/Jacobian quality. Mold filling, gating, feeding, solidification and thermal casting are outside the current model.


## JSON configuration schema versions

Project JSON configuration documents use an explicit integer `schema_version`.
Target acoustic profiles currently use version 2; evolution configurations and
synthesis configurations use version 1. The shared validator rejects missing,
non-integer, non-positive, and unsupported versions. Each document family retains
its own payload schema and version lifecycle; a common version field does not imply
that unrelated configuration payloads are interchangeable.

Geometry dimensions in `geometry` objects are expressed in millimetres; `r_knots`
contains normalized radii. Target-profile `target_hz` values are absolute hertz,
while `ratio` values are dimensionless. Synthesis `sample_rate` is samples per
second, `duration` and fade/tail times are seconds, and `max_frequency` is hertz.


## Physical length units

Bell geometry and meridional profile coordinates are stored in millimetres. Convert to SI metres through `Units::millimetres_to_metres()` from `src/math/units.hpp`; use `Units::metres_to_millimetres()` for the reverse conversion. Do not introduce local `1e-3` or `/1000` conversions for geometric lengths. See [Stage 30](STAGE30_SHARED_PHYSICAL_UNITS.md). Material-unit conversions remain separately documented and are not covered by these length helpers.


## Clapper dynamics and physical scaling

Clapper configuration values use SI units. The Hertz contact coefficient is expressed in N/m^(3/2), not N/m; see [Stage 32 clapper units and scaling](STAGE32_CLAPPER_DYNAMIC_UNITS_AND_SCALING.md) for the dimensional contract, similarity laws, and model limitations.

## Physical model limitations

The current structural/contact/acoustic assumptions and the most important unresolved physical uncertainties are summarized in [Stage 42 — physical and mathematical model audit](audits/STAGE42_PHYSICAL_MATHEMATICAL_MODEL_AUDIT.md). In particular, the default `bell_bronze_reference` modulus is 11 GPa. Stage43 confirms that unit conversion is correct but the parameter provenance is undocumented; published bell-bronze references are much higher. Treat 11 GPa as an unverified legacy engineering parameter, not a confirmed typo, and do not change it without calibration and accounting for previously optimized geometries.


### Stage44 numerical correspondence note

The Stage44 audit found that the legacy meridional axisymmetric FEM and the vector-Fourier FEM restricted to `m=0` agree to numerical precision on identical 11/15/31/51-node meshes (maximum relative frequency difference 5.1e-8). Mesh refinement remains relevant: the maximum first-eight-mode frequency change from 31 to 51 nodes is 2.82%. The contact sweep also shows that a 20-mode cap can leave a low spectral ceiling; see `docs/audits/STAGE44_AXISYMMETRIC_MESH_CORRESPONDENCE_AND_MODAL_SWEEP.md`. The uploaded 275.423 Hz contact metadata could not be reproduced from the Stage43 `best_geometry.json` snapshot, so its exact geometry and source revision must be supplied before attributing the difference to the solver.
