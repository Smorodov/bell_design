# Stage 37 — controlled physical modal count

## Purpose

Make routine hammer/clapper synthesis conservative and predictable while distinguishing the mode count exposed to synthesis from the larger candidate window required for robust modal-family screening.

## Changes

- `synth-contact` and `synth-clapper` now target 20 modes by default. `--modal-max-modes` defaults to 20 and accepts explicit diagnostic targets up to 512.
- The cylindrical modal evaluator uses a 12-candidate physical surplus internally. An experiment with a smaller surplus failed the existing circular-strike rotation-covariance contract: the coarse-mesh relative error was 5.96e-4 against a 5e-4 limit with a +2 window, and the full returned list also exposed a truncated higher Fourier eigenspace with a +8 window. A +12 window passed the covariance contract on 15/23/31-node meshes.
- The synthesis command translates the desired output count to the FEM seed request (`target - 12`, lower-bounded at 1), so the user-facing cap controls the number of modes actually supplied to synthesis rather than blindly adding the evaluator guard window. Metadata now records the target, FEM seed request, and actual returned count separately.
- Adaptive expansion remains available when the user explicitly sets a target above 20. It expands the desired output count until the requested frequency ceiling is covered, the cap is reached, or a larger solve fails.
- Sparse eigensolver subspace oversampling remains a separate internal convergence mechanism.

## Interpretation and limitations

Twenty modes is a conservative working default, not a proven universal accuracy boundary. The mode count alone does not establish spectral completeness or mesh convergence. Higher counts may be useful diagnostically, but should be trusted only when mesh refinement, eigenpair residuals, modal-family/subspace tracking, contact coupling and audio-spectrum stability support them.

The +12 guard window is an empirical safeguard supported by the circular-rotation regression test. It is not a general proof that all degenerate clusters are complete for every geometry, mesh or harmonic order. If the evaluator filters an unusual number of candidates, the actual returned count may be below the target; metadata makes this visible. A target of 20 therefore does not imply exactly 20 usable modes or complete coverage to 20 kHz.

## Verification status

- GCC 14.2 Release C++17 `bell` target built successfully.
- `circular_localized_strike_projection` passed on 15/23/31-node meshes; maximum rotation-covariance error was 5.55e-5 (limit 5e-4).
- `clapper_modal_spectrum_family_audit` passed.
- `contact_directional_audio_smoke` passed.
- Full CTest, Windows/MSYS2 and full profile/audio validation were not run.
