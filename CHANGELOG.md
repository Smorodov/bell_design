## Stage44 — axisymmetric solver correspondence and small-mesh modal sweep (2026-12-19)
- Added a focused audit comparing the legacy meridional axisymmetric FEM with the vector-Fourier FEM restricted to `m=0` on 11, 15, 31, and 51-node meshes.
- The maximum same-mesh relative frequency difference across eight modes and four meshes is 5.1e-8; the two axisymmetric formulations agree to numerical precision.
- Recorded mesh sensitivity: maximum change among the first eight frequencies is 10.53% from 15 to 31 nodes and 2.82% from 31 to 51 nodes.
- Ran four contact-modal experiments on the Stage43 reference geometry. Raising the modal cap from 20 to 40 at 11 nodes increases the returned ceiling from 661 Hz to 1.37 kHz and materially changes energy transfer and raw acoustic output.
- The uploaded 275.423 Hz metadata result is not reproducible from the Stage43 `best_geometry.json` snapshot (same 31-node/cap-20 run returns 649.144 Hz); the exact geometry and source revision for that upload remain required.
- No production FEM, contact, material, or synthesis defaults changed. No full CTest, Windows build, or independent 3-D CalculiX run was performed.

## Stage43 — material parameter provenance clarification (2026-12-19)
- Traced the 11,000 MPa default: source literal and unit conversions are consistent; no documented calibration rationale was found.
- Reclassified the value as an unverified legacy engineering parameter, not a confirmed decimal-place/unit bug.
- Added analytical frequency and Hertz reduced-modulus sensitivity estimates and a restrained calibration recommendation.
- No production code, material preset, geometry, modal cap, synthesis default, or test configuration changed.

# Changelog

## 1.2.185 — Stage 38 through-thickness Q4 convergence audit (2026-12-18)

- Extended the fixed-geometry thickness refinement diagnostic from 1–4 to 1–6 bilinear axisymmetric meridional Q4 layers.
- Kept the outer/inner boundaries and 31 profile stations fixed; only intermediate through-thickness nodes and element count change.
- Stored the generated per-mode CSV and summary under `research/stage38_thickness_audit/`.
- On this geometry, the first frequency changes from 433.5363 Hz (1 layer) to 418.3923 Hz (6 layers); the 5-to-6-layer change across modes 1–10 is at most 0.1127%, with minimum absolute shape correlation 0.9999776. The 1-to-2 refinement still shows a 19.74% maximum normalized shape error, confirming that one layer is not a safe assumption.
- This is diagnostic only: production `BellGenerator` remains unchanged, profile-direction resolution remains fixed, and full mesh independence / independent 3-D validation are not established.
- GNU C++ Release build succeeded for `thickness_mesh_convergence`, `cylindrical_internal_solver_compare`, `internal_fem_compare`, and `inner_normal_offset_contract`; three selected CTests passed (`thickness_mesh_convergence`, `cylindrical_internal_solver_compare`, `inner_normal_offset_contract`). `internal_fem_compare` was built but not run by the selected CTest expression. Full CTest and Windows/MSYS2 were not run.

## 1.2.185 — Stage 34 configuration-driven unlisted modal suppression (2026-12-18)

- Added an optional soft penalty for acoustic modal groups not explicitly selected by the target profile.
- Derives the protected set from the reference mode, every frequency target, and both selectors of every amplitude target; supports sparse selector sets and arbitrary target counts without a hard-coded mode count.
- Zero-weight selectors remain protected but do not activate their target constraints. Degenerate modal groups retain their root-sum-square pressure treatment.
- Added an RMS hinge penalty controlled by `unwanted_mode_suppression.enabled`, `weight`, and `relative_threshold`; disabled by default and restricted to the experimental `clapper_acoustic` objective.
- Added `bells/evolution_orthodox_acoustic.json` as an explicit opt-in example and documented the behavior and limitations.
- Targeted GNU C++ build succeeded; three targeted CTests passed. Full CTest, production optimization, and Windows/MSYS2 validation were not run.

## 1.2.185 — Stage 33 shared Hertz-contact material law (2026-12-18)

- Added one shared spherical Hertz coefficient helper with explicit SI input/output units and finite/range validation.
- Reused the helper in both geometrically scaled clapper setup and `synth-contact` default material-based contact setup, removing duplicated effective-modulus calculations.
- Extended the clapper scaling contract to verify the shared calculation against an independent reference and reject invalid Poisson ratios.
- Explicit user-supplied `--hertz-stiffness` remains supported; this stage does not alter the contact force law, damping assumptions, impact energy, or scaling exponents.
- Validation is limited to the targeted build/tests; full CTest and Windows/MSYS2 remain outstanding.

## 1.2.185 — Stage 31 material-unit contract (2026-12-18)

- Extended the shared `math/units.hpp` conversion layer with explicit MPa-to-Pa and tonne/mm^3-to-kg/m^3 conversions.
- Replaced duplicated material conversion factors in cylindrical FEM model construction and clapper Hertz-contact setup with the shared helpers.
- Documented the established `BellMaterial` storage units (MPa, dimensionless Poisson ratio, tonne/mm^3) at the data structure.
- Extended `unit_conversion_contract` with reference-value checks for bronze Young's modulus and density. No material preset values, physical equations, or scaling laws were changed.
- Validation is limited to the targeted build and tests listed in the Stage 31 report; full CTest and Windows/MSYS2 remain outstanding.

## 1.2.185 — Stage 26 maintenance checkpoint (2026-12-18)

- Consolidated the current project and Russian run documentation; clarified `num_knots`, saved `r_knots`, fixed knot heights, and the distinction between modal preview and localized contact synthesis.
- Fixed `synth-contact` command-line parsing for the already-advertised `--modal-max-modes` option.
- Removed duplicate stage release-note files and transient modal/metadata dumps while retaining compact aggregate research results and reproducible fixtures.
- Reviewed reduced Orthodox and Western optimization-to-modal-preview runs: both saved nine profile radii and produced modal-preview WAVs. Localized `synth-contact` did not complete within the available execution window; this remains an open validation gate.
- No optimizer objective, target profile, or production geometry/scoring behavior was changed.


## 1.2.184 — Stage 18 (2026-11-11)

- Added adaptive absolute-frequency modal expansion to `synth-contact` and `synth-clapper`.
- Modal requests grow from 24 by doubling up to `--modal-max-modes` (default 192; accepted range 24..512), stopping at `min(20 kHz, 0.49 × sample rate)` or the configured cap.
- If a larger expansion solve fails, the last successful modal result is retained and the metadata reports incomplete coverage.
- Synthesis metadata now records the adaptive solve count, final request and frequency-band coverage.
- Updated the consolidated project guide and validation record.

- Added a physical circular-bell rank-2 modal-subspace probe using harmonics `{0,1,2,3}` and the full consistent mass matrix. Ten near-degenerate pairs retained minimum principal overlap 0.999999963871 across sparse-ordering changes.
- Demonstrated that individual vector assignment can be materially lower (minimum 0.761178) while the full pair subspace remains stable.
- Added the Stage 13 research report and reproduction instructions. Production screening, objective formulas, target profiles and the optimizer loop remain unchanged.
- Explicitly recorded the remaining coverage gap: the fast meridional solver does not represent non-axisymmetric `m>0` cosine/sine families.

## Stage 12 — 2026-11-11
- Prepared the two-stage round-bell optimization architecture independently of target-profile definitions.
- Added a solver-independent candidate handoff selector with disabled-by-default screening and mandatory fallback for ambiguous, unmatched and failed fast evaluations.
- Added `multifidelity_pipeline_contract` and Stage 12 integration/calibration documentation.
- Production optimizer, objective formulas and target-profile schema remain unchanged; all-candidate accurate evaluation remains the default.

## 1.2.184 — Stage 11 round-bell clapper objective integration (2026-11-10)

- Wired `objective_model: "clapper_acoustic"` into circular-bell evolutionary candidate scoring as an explicit opt-in; `frequency_profile` remains the default.
- The clapper path computes a grouped modal frequency anchor on the canonical shape, scales the geometry, recomputes direct cylindrical FEM on the final physical geometry, then simulates inner-wall pendulum/Hertz contact and scores the generic profile targets against near-degenerate modal groups.
- Added dimensionally similar clapper scaling: lengths/tip radius `s`, mass `s^3`, inertia `s^5`, gravity-similar initial angular velocity `s^-1/2`; Hertz stiffness is recalculated from material properties and scaled tip radius.
- Removed the target-profile v1 compatibility loader and legacy fixed target arrays. Migrated all bundled `bells/targets*.json` files to schema v2. Geometry seed family is owned only by `evolution.seed_family`.
- Added clapper scaling and generic grouped-objective tests; focused 7-test clapper/profile selection passed 7/7.
- A deterministic two-candidate CLI smoke run completed in about 3.2 s with one valid clapper-scored candidate. The selected 340.4 mm bell uses an approximately 0.197 kg reference-scaled clapper, not 5 kg; the exact mass, inertia, dimensions, Hertz stiffness and strike fraction are persisted in `best_geometry.json`.
- Remaining gates: full all-target build/CTest, Windows/MSYS2, mesh/mode/time-step convergence, fixed-candidate ranking stability, physical modal-family identity and measured bell/clapper calibration. No default objective switch.

## 1.2.184 — modal subspace invariance audit

- Expanded the principal-angle contract with two deterministic 30-case sweeps: arbitrary in-plane basis rotations/permutations/sign changes/scalings, and controlled out-of-plane principal-angle perturbations.
- The 30 basis-invariance cases retained unity similarity with worst absolute error 2.22e-16; the 30 calibrated-angle cases matched the analytical cosine with worst absolute error 2.22e-16.
- Built and passed `modal_subspace_similarity_contract`, `modal_subspace_conditioning_contract`, `modal_tracker_fem_continuation`, and `cylindrical_modal_field_cross_mesh` with GCC 14.2 / C++17 Release.
- Cross-mesh controlled FEM fixture retained minimum one-to-one overlap 0.999854 and two-mode subspace similarity 0.999966.
- This is a numerical contract expansion, not a resolution of the 1.2.182 cross-solver calibration failure: the trace metric is not yet used for cross-solver assignment, and no 30-geometry recall promotion is claimed. Multi-fidelity shortlist remains disabled; production objective remains `western_five_partial`.

## 1.2.183 — degenerate boundary-trace subspace metric

- Added a rank-1/rank-2 principal-angle similarity metric for boundary-trace subspaces.
- The metric is invariant to eigenvector sign, scaling, and orthogonal basis rotation; invalid/rank-deficient bases are rejected.
- Added synthetic tests for rotation invariance, orthogonal subspaces, and rank deficiency.
- This is a diagnostic primitive only: cross-solver family assignment and optimizer screening remain disabled pending validation against full-volume mass-weighted overlap and shortlist recall.
- Production objective remains `western_five_partial`; Chinese research remains excluded from the normal build.

## 1.2.182 — cross-solver modal-shape calibration probe

- Expanded the local round-bell multi-fidelity probe from five to 30 deterministic profile perturbations.
- Enabled outer-wall modal-shape capture in both the fast meridional solver and direct cylindrical `m=0` vector FEM reference.
- Associated modes by sign-invariant outer-wall radial/axial trace similarity using the existing `trackModalFamilies` assignment; frequency is only a weak tie-breaker.
- Reports matched-family frequency errors, trace similarity, ambiguous assignments and Spearman ranking correlation.
- Explicitly documents that boundary-trace matching is not a full-volume or degenerate-subspace proof; no production shortlist or objective switch is enabled.


## 1.2.180 — round-bell modal-family spectrum audit

- Added `clapper_modal_spectrum_family_audit`, a reproducible direct vector-FEM diagnostic for the circular reference bell.
- The audit shows that a dominant Fourier label is not a reliable family identity in the current combined-harmonic eigensolve: all 16 close-frequency candidate pairs in the 40-mode diagnostic were flagged as mixed/ambiguous by the 0.95 mass-energy criterion.
- Documented why frequency-only degeneracy grouping is not sufficient to prove physical modal-family identity or the five-partial mapping.
- Defined the next required step: independently solve harmonic blocks while preserving the correct axis constraints, then track families within each block.
- No production optimizer objective was changed; `western_five_partial` remains the default. The clapper objective remains experimental.

# 1.2.179 — degenerate modal-family objective

- The clapper acoustic objective now groups adjacent modes whose relative frequency gap is at most 5e-5.
- Group frequency is the arithmetic mean; group pressure is the root-sum-square of member modal-pressure magnitudes, making an exactly degenerate subspace score invariant to orthogonal eigenvector-basis rotations.
- Updated the objective contract test to cover a degenerate Hum pair, basis rotation, common gain and zero target-family rejection.
- Updated round-bell readiness documentation: the grouping primitive is not a substitute for explicit physical target-family mapping or candidate-level modal tracking.
- Production optimizer remains on `western_five_partial`; no candidate-evaluation integration or default-objective switch in this release.


## 1.2.178 — reuse candidate modal state for clapper evaluation

- Added `evaluateClapperModalStateFromCandidate`, which consumes the already-computed modal modes and matching SI inner-wall profile. It has no mesh/model/material/FEM arguments and cannot launch a duplicate FEM solve.
- Retained `evaluateClapperModalStateForGeometry` as a standalone diagnostic convenience wrapper; documented that it must not be called from optimizer candidate evaluation.
- Added `clapper_candidate_data_reuse_contract` for insufficient mode count, invalid profile and output-reset behavior.
- Updated round-bell readiness and development-plan documents.
- Full configured Release build reached 100%. Of 97 CTest cases, 95 passed; two long ellipse-specific convergence audits exceeded the execution window. All five clapper-focused tests, including the new API contract and internal-clapper WAV smoke, passed.
- The production optimizer remains on `western_five_partial`; candidate wiring, final-scale FEM recomputation, ranking validation and physical calibration are still pending.


## 1.2.177 — round-bell optimizer readiness audit

- Froze active development scope to circular/round bell profiles; the detached Chinese-bell research module remains disabled by default and is not advanced by this release.
- Added a focused readiness report covering round-bell FEM/modal state, clapper contact, objective boundary, physical scaling and required integration contracts.
- Verified a complete configured Release build with GCC 14.2 / C++17.
- Passed the 22-test round/clapper-focused regression selection and a further 12 integration/library contracts. The complete 96-test suite was not claimed: two long elliptical-convergence audits are outside the round-only gate, and a broad run exceeded the execution window.
- Confirmed that production optimization still uses `western_five_partial`; the clapper acoustic objective remains unconnected.
- Identified required next implementation changes: reuse candidate FEM modal data rather than solving twice, and run clapper contact against modal fields from final physically scaled geometry.
- No objective formula, FEM equation, contact law or default optimization behavior was changed.


## 1.2.176 — optimizer modal-order audit and correction

- Audited the production objective boundary and documented the exact frequency, amplitude and geometry terms, including the solver-dependent physical meaning of `ModalMode::amplitude`.
- Fixed modal-family tracking order: tracking now runs after direct elliptical FEM evaluation or coordinate morphing, so later replacement/sorting no longer silently discards the tracked family assignment before objective scoring.
- Added `docs/OPTIMIZER_AUDIT.md` with remaining physical, convergence, acoustic-reference and acceptance gates for future clapper-driven optimization.
- Production objective remains `western_five_partial`; the clapper objective remains a tested but unconnected primitive. No objective switch or Chinese objective integration was made.


## 1.2.172 — prepared stereo receiver state

- Added immutable `PreparedStereoRadiation` to separate per-mode polar-field construction from listener-yaw queries. It returns complex left/right transfer, ear range scales and propagation delays, and rejects yaw outside its prepared envelope.
- Routed production clapper far-field stereo synthesis through the prepared receiver object after FEM/contact/modal release. Mono and finite-distance paths remain unchanged.
- Extended the real-FEM polar contract with yaw/azimuth query matrix across three geometry/mesh cases, exact-polar comparisons, stable polar-field build-count assertions and out-of-envelope rejection.
- Full Release build passed; focused stereo/radiation tests passed 9/9; 92 CTest cases registered, full suite not run. Production stereo WAV smoke passed (48 kHz, 16-bit, two channels, 32 modes).
- No FEM/contact physical equations or optimizer objective changed. No interactive UI or persistent cross-process cache is claimed.


- Added an adaptive local polar family of complex directional radiation fields covering the supported head-yaw interval (-90 to +90 degrees), with maximum 2-degree node spacing and complex interpolation.
- Stereo far-field synthesis now evaluates each ear at its own polar and azimuth angles without repeating FEM, clapper contact, or modal time integration. The local grid typically needs 2–4 radiation surface integrations per mode and can be reused across supported head yaw. Mono remains on the single-polar path; finite-distance mode is unchanged.
- Added interpolation and frame-rotation contract; synthetic fixture error is 0.442% of reference peak on the global 91-node grid and 0.365% across the production yaw envelope.

## 1.2.169 — clapper/modal covariance and polar-angle audit

- Added an end-to-end clapper frame-covariance contract using the production contact integrator, an exactly degenerate cosine/sine modal pair, a rotated strike azimuth, release modal state and complex directional radiation.
- Added a stereo polar-angle approximation audit. In its documented synthetic fixture, the centre-polar shortcut error is 29.30% at 1.5 m and 14.20% at 3 m; a polar-specific field agrees with direct quadrature to numerical precision.
- Updated the acoustic audit, validation record and development plan. The current production shortcut remains unchanged and is explicitly treated as an approximation pending a 3D/polar-dependent field.
- No production FEM, clapper, acoustic-kernel or optimizer-objective equations changed.

# Changelog

## 1.2.185 — Stage 38 through-thickness Q4 convergence audit (2026-12-18)

- Extended the fixed-geometry thickness refinement diagnostic from 1–4 to 1–6 bilinear axisymmetric meridional Q4 layers.
- Kept the outer/inner boundaries and 31 profile stations fixed; only intermediate through-thickness nodes and element count change.
- Stored the generated per-mode CSV and summary under `research/stage38_thickness_audit/`.
- On this geometry, the first frequency changes from 433.5363 Hz (1 layer) to 418.3923 Hz (6 layers); the 5-to-6-layer change across modes 1–10 is at most 0.1127%, with minimum absolute shape correlation 0.9999776. The 1-to-2 refinement still shows a 19.74% maximum normalized shape error, confirming that one layer is not a safe assumption.
- This is diagnostic only: production `BellGenerator` remains unchanged, profile-direction resolution remains fixed, and full mesh independence / independent 3-D validation are not established.
- GNU C++ Release build succeeded for `thickness_mesh_convergence`, `cylindrical_internal_solver_compare`, `internal_fem_compare`, and `inner_normal_offset_contract`; three selected CTests passed (`thickness_mesh_convergence`, `cylindrical_internal_solver_compare`, `inner_normal_offset_contract`). `internal_fem_compare` was built but not run by the selected CTest expression. Full CTest and Windows/MSYS2 were not run.

## 1.2.185 — Stage 33 shared Hertz-contact material law (2026-12-18)

- Added one shared spherical Hertz coefficient helper with explicit SI input/output units and finite/range validation.
- Reused the helper in both geometrically scaled clapper setup and `synth-contact` default material-based contact setup, removing duplicated effective-modulus calculations.
- Extended the clapper scaling contract to verify the shared calculation against an independent reference and reject invalid Poisson ratios.
- Explicit user-supplied `--hertz-stiffness` remains supported; this stage does not alter the contact force law, damping assumptions, impact energy, or scaling exponents.
- Validation is limited to the targeted build/tests; full CTest and Windows/MSYS2 remain outstanding.

## 1.2.185 — Stage 31 material-unit contract (2026-12-18)

- Extended the shared `math/units.hpp` conversion layer with explicit MPa-to-Pa and tonne/mm^3-to-kg/m^3 conversions.
- Replaced duplicated material conversion factors in cylindrical FEM model construction and clapper Hertz-contact setup with the shared helpers.
- Documented the established `BellMaterial` storage units (MPa, dimensionless Poisson ratio, tonne/mm^3) at the data structure.
- Extended `unit_conversion_contract` with reference-value checks for bronze Young's modulus and density. No material preset values, physical equations, or scaling laws were changed.
- Validation is limited to the targeted build and tests listed in the Stage 31 report; full CTest and Windows/MSYS2 remain outstanding.

## 1.2.183 — degenerate boundary-trace subspace metric

- Added a rank-1/rank-2 principal-angle similarity metric for boundary-trace subspaces.
- The metric is invariant to eigenvector sign, scaling, and orthogonal basis rotation; invalid/rank-deficient bases are rejected.
- Added synthetic tests for rotation invariance, orthogonal subspaces, and rank deficiency.
- This is a diagnostic primitive only: cross-solver family assignment and optimizer screening remain disabled pending validation against full-volume mass-weighted overlap and shortlist recall.
- Production objective remains `western_five_partial`; Chinese research remains excluded from the normal build.

## 1.2.166 — shared audio output and far-field radiation

- Extracted mono/stereo PCM16 RIFF/WAVE writing into `src/audio/wav_writer.*`; all synthesis workflows now share it. Added validation for headers, interleaving, clipping, invalid inputs and file-write failures.
- Moved direct azimuthal radiation and Fourier/Bessel field construction into `src/acoustics/directional_radiation.*`. Production mono and stereo far-field synthesis now share the harmonic field builder.
- Added a complex-amplitude/phase equivalence test. Across the tested frequency/polar/azimuth matrix, maximum relative complex difference was `2.99e-14`. The direct integral remains as a regression reference only.
- Full configured build succeeded; focused 10/10 WAV/acoustic/contact/stereo tests passed. Full suite and Windows/MSVC remain untested.
- No FEM/contact physical formulas or optimizer objective changed.

## 1.2.165 — first source-level cleanup pass

- Enabled the same strict warning level for the CLI executable as for the core libraries (`-Wall -Wextra -Wpedantic`, or `/W4` on MSVC).
- Removed two proven-unused internal helpers: `basisForLabel` in contact synthesis and `smoothstep` in the legacy synthesis module.
- No physical formulas, acoustic transfer kernels, clapper/contact behavior or optimizer objective changed.
- Rebuilt all configured targets without compiler warnings and reran the focused 10-test regression group.


This is a concise milestone history, not an append-only list of every patch release.

## 1.2.164 — source and evidence consolidation

- Removed generated WAVs, raw CSV matrices, metadata sidecars and historical per-version reports from the source package.
- Replaced research outputs with maintained numerical summaries and explicit interpretation/limitations.
- Consolidated architecture, modal tracking, clapper/contact, stereo and validation documentation.
- Removed three one-shot result-generating audit tests after preserving their findings.
- No production FEM, contact, optimizer objective or acoustic kernel formula changed.

## 1.2.161–1.2.163 — stereo comparison studies

- Added real-FEM far-field/finite-distance receiver comparison, matched stereo WAV comparison and a 27-configuration listener geometry matrix.
- Established shared FEM/contact/modal history for left and right channels.
- Retained far-field as default; finite-distance remains opt-in because neither approximate kernel has independent physical validation.

## 1.2.159–1.2.160 — modal continuation and acoustic mesh study

- Added controlled one-to-one cross-mesh modal assignment and principal-subspace comparison.
- Closed the diagnostic modal-tracking stage for the tested geometry, q path, mesh and Fourier cases.
- Quantified selected modal-pair acoustic mesh refinement; coarse mesh is not accepted as converged for that metric.

## 1.2.140–1.2.158 — clapper and acoustic foundation

- Added inner-wall modal export, spherical-tip contact geometry, rigid-pendulum clapper dynamics, conservative Hertz contact and post-separation modal audio synthesis.
- Added clapper-to-modal evaluation and a clapper acoustic objective primitive, without switching the production optimizer.
- Added frequency-dependent modal decay reference, directional acoustic field, stereo receiver geometry and opt-in finite-distance radiation comparison.

## Earlier solver foundation

Earlier releases introduced the internal sparse eigensolver, cylindrical Q4 vector FEM, Fourier modal families, exact cylindrical-axis regularity, localized strike projection and mesh/modal validation. Detailed equations and contracts are in `docs/MATHEMATICAL_AND_ALGORITHMIC_FOUNDATIONS.md`, `docs/MODAL_ANALYSIS.md` and `docs/VALIDATION.md`.


## 1.2.167 — coordinate-covariant directional-field reuse
- Added no-copy rotated-frame evaluation for immutable-base directional acoustic fields.
- Expanded rotation contracts with joint-frame covariance, additive composition, repeated receiver-angle equivalence, and base-field immutability checks.
- Documented the boundary between algebraic covariance and end-to-end production geometry validation.

## 1.2.168 — joint stereo coordinate covariance
- Added a contract for common source/strike/listener z-axis rotation, complex left/right transfer invariance, ear geometry and propagation-delay invariance.
- Documented the remaining production clapper/modal-phase integration gap and far-field ear-polar-angle approximation.
- Full configured build succeeded; 86 of 88 registered tests are confirmed passing. Two long ellipticity audits exceeded the available test-run window and remain unverified.


## 1.2.171 — real-FEM polar interpolation validation

- Added `real_fem_polar_interpolation_contract`, validating local 2-degree complex polar interpolation using actual cylindrical FEM modal fields across a 17-node baseline, a 25-node refinement, and a second bell profile.
- Covered 54 modes, 1,620 complex ear/yaw/distance comparisons, and 162 direct-quadrature spot checks. Worst per-mode peak-normalized complex error was 0.01182%; maximum phase error above 10% of each mode peak was 0.00127 degrees. Both pass the 1% / 1-degree acceptance gate.
- Retained linear complex interpolation and the 2-degree maximum node spacing. No optimizer objective, FEM, clapper contact or physical radiation equations were changed.
- Updated stereo audit, validation, development plan, codebase audit and README.

- Full configured Release build passed with GCC 14.2 / C++17. Nine focused stereo/radiation tests passed 9/9; 92 CTest tests are registered (the full suite was not run). A production 0.25 s stereo clapper smoke generated a valid 48 kHz, 16-bit, 2-channel PCM WAV using 32 modes.

## 1.2.173 — acoustic field cache and stereo phase/time kernel

- Added versioned, checksummed binary `AcousticFieldCache` storing full-polar complex modal radiation fields and required geometry/material/solver fingerprints.
- Cache intentionally excludes strike force, clapper/contact history, modal release amplitudes/velocities, decay/T60, receiver geometry and audio samples.
- Added receiver preparation from a loaded cache; listener distance, direction, ear spacing and yaw can vary without new radiation surface integrations.
- Factored modal pressure evaluation into a shared mono/stereo kernel; propagation delay is applied once as a time shift, preserving complex directional modal phase.
- Added cache round-trip/identity/corruption/reuse contract and stereo phase/ITD/onset contract.

## 1.2.174
- Added a reusable boundary-modal profile containing inner/outer geometry and Fourier modal traces, plus modal frequency/mass metadata.
- Added a paired `.bmodal` + `.acfield` profile bundle with identity checks, checksums, dimensional validation and reconstruction of boundary-only `ModalMode` records.
- Strike force, clapper motion/contact, modal release state, T60 overrides and PCM remain outside the reusable profile.
- Added `bell_modal_profile_contract` covering round-trip preservation, profile identity rejection and receiver preparation from loaded radiation data. The real-FEM polar contract also round-trips four actual FEM modes and checks exact inner/outer Fourier boundary-trace preservation.
- Full Release build passed; 14 focused cache/FEM/stereo/clapper tests passed 14/14. 95 CTest tests are registered; the full suite was not run. A 0.25 s stereo clapper smoke generated a valid 48 kHz PCM16 stereo WAV using 32 modes.


## 1.2.175 — standalone Bell Synthesis SDK

- Added installable C++17 `bell_synthesis` library target and exported `BellSynthesis::bell_synthesis` CMake package.
- SDK target contains profile/cache I/O, boundary-mode reconstruction, clapper/contact integration, directional/listener radiation helpers and audio primitives. It does not link optimizer, FEM, mesh generation, CalculiX or CLI code.
- Added public header installation, package version metadata and an external CMake consumer example.
- Added a link contract that links only the SDK target.
- No optimizer objective or physical model coefficients changed.
- A high-level one-call renderer, streaming callback, stable C ABI and game-engine bindings remain future work.


## 1.2.181 — round-bell multi-fidelity calibration probe

- Added a reproducible five-geometry diagnostic comparing the current fast axisymmetric solver with the direct cylindrical vector FEM `m=0` path.
- The first probe reports Spearman ranking correlation 0.30 and up to 43.16% difference among the first five frequency ranks. The result shows that raw frequency-rank mapping is not sufficient for multi-fidelity screening.
- Added `docs/MULTIFIDELITY_CALIBRATION.md` with setup, observed metrics, limitations, and next calibration requirements.
- No production optimizer behavior, objective, solver default, or Chinese/elliptical scope changed.


## Documentation review — generic acoustic target profiles (2026-11-10)

- Added the selector-based target-profile architecture and explicit legacy-v1 migration contract.
- Corrected user/developer documentation to state that Stage 8 still has four fixed frequency/amplitude target slots and hard-coded sorted-mode mappings.
- Clarified that acoustic target profiles and geometry seed families are conceptually independent, while Stage 8 retains a legacy `tradition`-to-seed coupling.
- Clarified that `tuning_model` is currently allow-listed metadata and must not select a hard-coded objective in the generic architecture.
- Preserved the Sysoi target as a single-exemplar experimental reference, not a universal Orthodox tuning law.
- Added `docs/ROUND_BELL_TARGET_PROFILE_ARCHITECTURE_REVIEW_STAGE9_2026-11-10.md` with the source findings and next implementation gates.
- No production source code, objective, default profile, or project version changed in this documentation-only review.

## Stage 10 — generic target profiles (2026-11-10)

- Implemented selector-based v2 target profile loading with variable-length frequency/amplitude targets and explicit reference modes.
- Preserved legacy v1 files through conversion to the generic target representation.
- Unified production candidate scoring and removed profile-name-dependent objective/reporting branches.
- Moved geometry seed selection to `evolution.seed_family`, with legacy fallback and conflict detection.
- Added v2 example and loader contract test. Full Western score/ranking parity, full CTest and Windows verification remain open gates.

## 1.2.184 — Stage 19 (2026-11-11)

- Added `--normalization peak|none` to `synth-contact` and `synth-clapper`; legacy peak-normalized PCM16 remains the default.
- Added unclipped IEEE float32 mono/stereo WAV output for raw pressure-proxy comparisons.
- Added raw acoustic RMS metadata alongside raw peak proxy and applied gain.
- Added four-scale geometry preparation and WAV/metadata comparison utilities.
- Added float32 WAV writer contract coverage and consolidated scale-audit documentation.
- Four focused contracts passed; the full four-scale FEM audio sweep remains outstanding because the attempted run exceeded the available execution window.

## 1.2.185 — Stage 24 (2026-12-16)
- Corrected meridian parameterization to shape-preserving `z(r)` with exact horizontal endpoint tangencies at crown and mouth.
- Added inverse lookup table for efficient `r(z)` evaluation and retained positive-inner-shell/self-intersection checks.
- Reworked Russian Orthodox seed profiles to a nine-knot spherical-cap-derived crown, fuller body, and flared lower skirt.
- Added a low-weight crown/flare shape term to the acoustic optimizer objective and a dedicated endpoint/profile contract test.

## Stage 25 — sorted-index modal objective tracking correction (2026-12-17)

- Fixed a semantic mismatch in `frequency_profile` optimization: target profiles select modes by `sorted_index`, but modal-family tracking previously reordered the candidate mode array by shape similarity before the objective read those indices.
- Modal-family tracking now runs on a diagnostic copy. The original solver frequency order is preserved for frequency anchors, frequency ratios, amplitude targets, scaling, and objective evaluation.
- Ambiguous near-degenerate assignments no longer commit a shape-based permutation. The tracker reports ambiguity while retaining the solver's original frequency order.
- Added a regression case proving that a rotated near-degenerate pair is reported as ambiguous and is not arbitrarily reordered.
- Validation: targeted modal tracking, endpoint tangency, VRML export, and cylindrical modal-family tests pass; a reduced orthodox/880 Hz optimization smoke run completes successfully. The full 50-generation run and full test suite were not run.

## Stage 27 — first architectural unification pass (2026-12-18)

- Consolidated geometry JSON parsing and validation into `loadBellGeometryJson()` for geometry synthesis, contact/clapper synthesis, and VRML export.
- Made geometry validity reject non-finite dimensions and normalized knot values.
- Replaced duplicated hammer/clapper RK4 implementations with one shared vector ODE integrator while retaining separate physical derivative systems.
- Replaced duplicated 2x2 smallest-singular-value calculations with one scaled, cancellation-resistant implementation used by modal tracking and experimental modal-field overlap.
- Added a shared geometry/RK4/singular-value contract test.
- Five focused CTests, production `bell` build, experimental library build, and a VRML export smoke check passed. Full CTest and Windows/MSYS2 validation remain outstanding.


## Stage28 — Versioned configuration contract

- Added a shared JSON `schema_version` validator used by target profiles,
  evolution configurations, and synthesis configurations.
- Added schema version 1 to all bundled evolution and synthesis JSON files;
  target acoustic profiles remain on schema version 2.
- Invalid or unsupported `synthesis.json` now fails explicitly instead of
  silently falling back to defaults. A missing synthesis file still uses the
  documented built-in defaults.
- Added `config_schema_contract` covering missing, malformed, non-positive,
  and unsupported schema versions.


## Stage29 — per-case 3D model and audio organization (2026-12-18)

- Updated `run_bell_case.cmd` to create a `model/` directory beside `audio/` for each profile/frequency run.
- Exported `<profile>_<frequency>Hz.wrl` from that run's optimized `best_geometry.json`.
- Added output existence checks and updated run documentation.
- Kept the generic `export_model.cmd` utility for manual exports; automated demo cases no longer depend on the generic starter geometry.

## Stage 30 — shared physical length conversions

- Added one shared, explicitly named millimetre/metre conversion contract in `src/math/units.hpp`.
- Replaced local millimetre-to-metre factors in FEM mesh conversion, directional and finite-distance radiation, VRML export, and geometry-based synthesis.
- Added `unit_conversion_contract` for representative bell dimensions, round trips, and zero.
- This stage does not change material-unit conversions, model parameters, optimization objectives, or physical scaling laws; those remain separately audited work.


## Stage 32 — Clapper dynamic units and scaling (2026-12-18)

- Documented SI units for clapper scaling inputs, dynamic configuration, and results.
- Clarified the Hertz coefficient dimension N/m^(3/2), distinct from linear spring stiffness.
- Extended the scaling contract to check time-step/duration scaling and independently verify the Hertz effective-modulus expression after MPa-to-Pa conversion.
- Added a focused note describing similarity laws and their physical limitations.
- No contact equations, material presets, optimizer objectives, or calibration claims were changed.

## Stage 35 — hammer modal-spectrum audit (2026-12-18)

- Replaced point strike modal coupling in `synth-contact` with reciprocal Gaussian finite-area patch averaging (`--contact-patch-radius`).
- Made azimuthal Fourier order configurable (`--max-azimuthal-harmonic`, default 8; cosine and sine subspaces included).
- Added selectable per-mode fixed-T60 / structural-loss decay for `synth-contact`.
- Added per-mode energy, displacement, velocity and directional acoustic-proxy CSV diagnostics.
- Corrected hammer release timestamp to use the actual RK4 integration step.
- Added an integration-step contract assertion and Stage35 audit documentation.

## Stage 36 — contact-spectrum convergence audit

- Audited two reproducible contact-synthesis runs at 11 and 17 meridional mesh nodes; documented several-percent frequency shifts and incomplete modal-band coverage.
- Preserved per-mode CSV, metadata and raw preview WAVs for both runs under `examples/stage36_convergence_audit/`.
- Corrected contact metadata to report the configured Fourier range `m=0..N` and both real cosine/sine components, instead of the stale hard-coded `m=0..3` claim.
- Explicitly documented that the archived best geometry is nominally 864 Hz, not a verified `orthodox_880` solution, and that the full patch/harmonic/mesh sensitivity matrix remains incomplete.

## Stage39 — production through-thickness mesh support

- Added `BellMeshConfig::thicknessLayers` (default `1`, preserving the historical production mesh) and generated structured Q4 rows from the outer wall to the inner wall.
- Added explicit zero-based outer/inner boundary-node maps to `BellMeshData`; both axisymmetric and cylindrical modal exporters now read the physical boundary rows through these maps. Legacy hand-built two-row meshes without maps retain their previous interpretation.
- Added `--thickness-layers` to `synth-contact` and `synth-clapper` (accepted range 1–16); both the axisymmetric mesh and cylindrical vector-FEM mesh receive the same setting.
- Extended the inner-surface modal export contract to a three-layer production mesh and extended the thickness convergence diagnostic to carry explicit boundary maps.
- This stage enables controlled multilayer production runs but does not promote a layer count as the universal default. Stage38 convergence was thickness-only on one profile resolution and one geometry; full production promotion still requires profile refinement and independent 3D validation.

## Stage40 — FEM rotation-axis audit
- Audited the meridional FEM coordinate convention: `r` is radial distance and `z` is the rotation/axial axis; cylindrical integration and axis regularity use the same convention.
- Added `fem_rotation_axis_contract`, covering crown-on-axis placement, nonnegative radii, positive Q4 Jacobians, and revolution-coordinate invariants on a six-layer mesh.
- Targeted CTest: `fem_rotation_axis_contract` passed (1/1). No production coordinate or solver behaviour changed.

## Stage 41 — modal amplitude sensitivity audit (2026-12-19)

- Added a bounded diagnostic audit of strike-patch sensitivity and its implications for modal amplitudes.
- Retained four completed `synth-contact` runs with WAV, metadata, and per-mode audit CSV outputs.
- Documented that the 11-node patch sweep changes represented bell-energy transfer and leading modal-group energy share while frequencies remain unchanged; results are normalized within a truncated 14-mode set.
- Recorded the incomplete wider mesh matrix and the limitations of interpreting high-mode amplitudes without mesh/family convergence and calibrated contact data.
- No production solver, mesh, modal cap, contact, damping, or synthesis defaults changed.

## Stage 41 — modal amplitude sensitivity audit (2026-12-19)

- Added a bounded diagnostic audit of strike-patch sensitivity and its implications for modal amplitudes.
- Retained four completed `synth-contact` runs with WAV, metadata, and per-mode audit CSV outputs.
- Documented that the 11-node patch sweep changes represented bell-energy transfer and leading modal-group energy share while frequencies remain unchanged; results are normalized within a truncated 14-mode set.
- Recorded the incomplete wider mesh matrix and the limitations of interpreting high-mode amplitudes without mesh/family convergence and calibrated contact data.
- No production solver, mesh, modal cap, contact, damping, or synthesis defaults changed.

## Stage 42 — physical and mathematical model audit (2026-12-19)

- Added a focused audit of model assumptions, physical parameter plausibility, structural support, Q4 thin-wall behavior, reduced Hertz impact, damping/radiation coupling, and interpretation of numerical error indicators.
- Flagged the default bell-bronze Young's modulus (11 GPa) as a high-priority provenance discrepancy against published bell-bronze references (~86.7–117 GPa); no preset was changed because existing optimized geometries may compensate for the legacy value.
- Confirmed that the modal solve models axis regularity but has no explicit physical suspension/support boundary; this is documented as a limitation rather than silently replaced by an assumed clamp.
- No production code, material values, modal cap, mesh defaults, contact law, or synthesis behavior changed.

## Stage49 — 2026-12-19
- Добавлен `--modal-max-frequency-hz` для управления верхней частотой модального диапазона в `synth-contact`.
- Значение по умолчанию сохраняет прежний предел Nyquist/20 kHz.
- Добавлен Python-сценарий частотного sweep по кратностям опорной частоты.
- Добавлена русская инструкция с оговорками о геометриях, фиксированной сетке и некалиброванном raw-уровне.
- C++ сборка и расчётные прогоны для Stage49 не выполнялись.
