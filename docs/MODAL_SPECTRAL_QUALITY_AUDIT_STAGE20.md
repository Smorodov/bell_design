# Stage 20 — modal spectral quality and scale-coupling audit

Date: 2026-11-12  
Baseline: BellOptimizer 1.2.184 / Stage 19  
Scope: round bells with circular profiles only. Chinese-bell research remains detached and is not part of this stage.

## Executive result

Stage 20 is an audit checkpoint, not a production-scoring change. The existing modal solver and subspace tools pass the focused checks listed below. Near-degenerate modal pairs are demonstrably stable as subspaces even when their individual eigenvectors are not stable. A corrected four-scale clapper run also shows that the Stage 19 scale recipe omitted a scale-dependent pivot position; at the smallest scale this caused initial geometric interference and an invalid zero-time impact.

No mode has been declared a confirmed numerical artifact in this audit. Weak acoustic modes are not rejected. Modal shape/family purity remains an explicit **not evaluated / not calibrated** quality dimension; it is not replaced by residual, acoustic amplitude, or mode count. Optimizer scoring is unchanged.

## 1. Baseline and reproducibility

- Input archive: `BellOptimizer-1.2.184-round-bell-raw-level-scale-audit-stage19-2026-11-11.zip`
- ZIP entries: 345; integrity test: passed.
- SHA-256: `9eb1cbc381f090b21c865152733c59c8cc43735ccace87bc96488086b1b9e038`
- Compiler: GCC 14.2; language mode: C++17; CMake Release; Chinese research OFF.
- Main executable `bell` and the selected audit/test targets were built successfully.
- Full all-target build was started but did not finish within the execution window. Full CTest and Windows/MSYS2 validation are not claimed.

## 2. Near-degenerate modes: compare subspaces

The real cylindrical FEM probe solves the same circular-bell generalized eigenproblem using two sparse orderings. It detects ten near-degenerate pairs among the first 24 returned modes.

- Minimum rank-2 principal-subspace similarity: **0.999999963871**.
- Worst best-assigned individual-vector overlap: **0.761178295302**.
- Maximum relative frequency mismatch across matched pairs: **3.7042e-8**.
- The subspace comparison passed its `> 0.999` acceptance gate.

This is direct evidence that an eigensolver may rotate the basis inside a physically unchanged degenerate eigenspace. A low individual-vector correlation must not by itself classify a mode as parasitic or unstable. Use the rank-2 subspace metric for the circular cosine/sine pairs.

The implementation currently supports equal-dimensional one- and two-dimensional subspaces. General higher-rank clusters need a separate validated extension before being used as a production gate.

## 3. Round-geometry mesh convergence

`round_geometry_modal_convergence` was run against the retained 61-geometry round-bell dataset. Each successful geometry was solved at meridional resolutions 41, 51, 61, 71 and 81 nodes; ten low modes were assigned between adjacent meshes.

- Geometries completed: **61**
- Geometry failures: **0**

| Mesh transition | Maximum relative frequency change | Minimum shape correlation | Maximum normalized shape L2 error |
|---|---:|---:|---:|
| 41 → 51 | 1.57367% | 0.928834 | 37.0497% |
| 51 → 61 | 0.861101% | 0.987456 | 15.7892% |
| 61 → 71 | 0.527205% | 0.995939 | 9.00306% |
| 71 → 81 | 0.344881% | 0.997185 | 7.49838% |

Frequency and shape correlation improve monotonically with refinement in the worst-case summary. The normalized shape L2 error remains a stricter and more mesh-sensitive metric. This tool currently uses a one-to-one assignment of individual axisymmetric modes and a sampled meridional correlation; it is not a mass-weighted full cylindrical FEM subspace comparison. Near-degenerate clusters in this particular convergence table therefore remain a limitation.

## 4. Four-scale clapper / energy-transfer audit

### Correction to the Stage 19 recipe

The `synth-clapper` default pivot is 70 mm below the first inner-profile point. That is an absolute offset, not a geometrically scaled one. Omitting `--pivot-z` from a scale sweep therefore changes the dimensionless clapper trajectory. At scale 0.2, the default configuration started with the tip already intersecting the bell: first contact at `t=0`, strike height 27.3%, and transfer fraction below 0.1%. That run is invalid for scale comparison.

For the current `bells/best_geometry.json` reference geometry, the scale-consistent pivot positions are:

| Linear scale | `--pivot-z` (m) |
|---:|---:|
| 0.2 | 0.00323426 |
| 0.5 | 0.00808565 |
| 1.0 | 0.01617130 |
| 2.0 | 0.03234260 |

These are geometry-specific values for the retained best-geometry profile, not universal constants. When the reference geometry changes, recompute the inner-top coordinate and use `pivot_z = inner_top_z - 0.07 * scale`.

### Run conditions

- Same circular profile, linearly scaled by 0.2, 0.5, 1 and 2.
- Meridional mesh: 31 nodes; requested modal cap: 24; solver returned 32 modes (pair buffer).
- Same material preset, 48 kHz, 6 s raw float32 output, fixed T60=5 s, listener geometry and normalization `none`.
- Clapper dimensions and mass scaled as `length ~ s`, `mass ~ s^3`, `inertia ~ s^5`; initial angular velocity `~ s^-1/2`.
- Pivot offset scaled with the geometry. Contact integration step and impact horizon were scaled as in the Stage 19 recipe (`~ sqrt(s)`).
- All four strikes landed at 69.0% of bell height.
- WAVs and per-mode raw CSVs were intentionally not retained; compact results are in `stage20_scale_summary.csv`.

### Results

| Scale | Initial clapper energy | Bell modal energy at separation | Transfer fraction | Peak force | Max represented mode | Raw WAV RMS proxy | Energy drift |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.2 | 0.008667 J | 0.003010 J | 34.73% | 358 N | 6244 Hz | 0.669 | 3.14e-5 |
| 0.5 | 0.33856 J | 0.13546 J | 40.01% | 3.84 kN | 2498 Hz | 3.160 | 4.02e-5 |
| 1.0 | 5.41696 J | 2.40014 J | 44.31% | 23.08 kN | 1249 Hz | 10.139 | 4.66e-5 |
| 2.0 | 86.6714 J | 42.2625 J | 48.76% | 138.96 kN | 624 Hz | 32.281 | 5.21e-5 |

The initial clapper energy follows `s^4` to the reported precision. The transfer fraction rises from 34.7% to 48.8%; it is not scale-invariant in this physical run. The energy drift is below `5.3e-5` in all four cases, and the independent `sqrt(s)` step reruns at scales 0.2, 0.5 and 2.0 reproduced the reported energy/transfer values within displayed precision.

Interpretation is limited: this is one geometry, one coarse 31-node mesh and 32 returned modes. It does not establish a general transfer law. The increase in transfer fraction may reflect the changing ratio between Hertz contact duration and the bell's modal periods; it needs mode-count and mesh convergence before use in optimization.

The maximum represented frequency drops approximately as `1/s` because the same small number of modes is used. None of the four runs reaches the 20 kHz synthesis ceiling; the 2.0-scale run ends at about 624 Hz. The raw WAV RMS proxy increases with scale in this run, but it is neither calibrated pressure nor SPL. These outputs cannot be used as absolute loudness measurements. Missing high-frequency modes can nevertheless make a large bell sound duller and perceptually less bright.

## 5. Modal quality dimensions and current disposition

| Quality dimension | Stage 20 status | Interpretation |
|---|---|---|
| Frequency accuracy | Partial evidence | Round-geometry refinement and scale/material invariance contracts pass; not a universal error bound. |
| Spectral completeness | **Incomplete** | Four-scale runs hit the low modal cap and remain far below 20 kHz. |
| Modal-family membership | Partial evidence | Harmonic energy shares and rank-2 subspace tests work for the tested cases; broad family coverage is not calibrated. |
| FEM numerical stability | Partial evidence | Residual, axis-regularity, tracking and cross-mesh contracts pass; no complete full-FEM convergence matrix across all four scales. |
| Energy balance | Pass for tested scale cases | Relative drift is below `5.3e-5`; physical contact parameters remain demonstrators. |
| Acoustic relevance | Proxy only | Directional far-field proxy, fixed decay; no calibrated microphone, room, or SPL validation. |
| Modal spectral/shape purity | **Not evaluated / not calibrated** | No reliable universal threshold yet. Do not infer purity from residual, amplitude, or frequency alone. |

Classification policy:

1. **Confirmed physical mode** — may be used for synthesis after its frequency, family identity and numerical stability are supported.
2. **Suspicious / unresolved mode** — preserve and report; investigate boundary conditions, local deformation, mesh sensitivity and family continuity.
3. **Confirmed parasitic/numerical artifact** — exclude only after independent evidence, not merely because it is weak or has a rotated eigenvector.

No mode was promoted to the third category in Stage 20. No production selector, optimizer objective, or candidate rejection policy was changed.

## 6. Focused software verification

GCC 14.2 / C++17 Release:

- Main `bell` target built and linked.
- Full cylindrical rank-2 subspace probe passed.
- Round geometry convergence: 61/61 geometries, no solver failures.
- Selected CTest contracts: **17/17 passed**, covering physical modal selection, eigenpair integrity, modal family grouping, subspace similarity/conditioning, cylindrical family tracking, axis regularity, modal physics, cross-mesh modal fields, FEM matrix, inner-surface export, acoustic modal validation, clapper modal spectrum, and FEM continuation.
- Full all-target build was attempted but stopped at 70/210 build steps when the execution window expired. Full CTest, Windows/MSYS2, and hardware/acoustic calibration remain open.

## 7. Decisions and next gates

- Keep Stage 20 as an audit-only checkpoint; do not add modal-purity penalties to optimizer fitness yet.
- Preserve weak acoustic modes unless a separate physical/numerical test proves they are artifacts.
- Next technical gate: repeat the four-scale transfer audit with a refined meridional mesh and higher modal caps, then compare convergence of transfer fraction and per-mode energy.
- Next purity gate: build a mass-weighted, mesh-aware shape/family metric for the production modal path, validate it against known circular symmetry pairs and controlled perturbations, and report unresolved modes separately.
- Do not start SF3 or Chinese-bell production work in this stage.
