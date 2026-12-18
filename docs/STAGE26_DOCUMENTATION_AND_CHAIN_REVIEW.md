# Stage 26 — documentation and generation-chain review

Date: 2026-12-18. Base: Stage25 archive `BellOptimizer-1.2.185-round-bell-stage25-sorted-mode-tracking-fix-2026-12-17.zip`.

## Scope

This maintenance stage reviewed the project documentation, configuration examples, geometry persistence, command-line options and the reduced optimization-to-audio preview workflow. It did not change the optimizer objective, target frequencies, geometry model or candidate scoring.

## Geometry count clarification

`evolution_orthodox.json` and `evolution_european.json` request `num_knots: 9`. The optimizer resamples the selected seed family to the requested count and persists the resulting normalized radii in `best_geometry.json` as `r_knots`. The generic starter `bells/best_geometry.json` is a separate seed geometry and can contain five values. The knot heights are fixed and uniformly spaced; only radial values are optimization variables. Therefore the saved file must be inspected for each individual run.

## Reduced profile checks

Both bundled profile families were exercised with a deliberately small run (`population_size=6`, `generations=2`, `num_knots=9`):

| Profile | Objective error | Saved radial knots | Modal preview |
|---|---:|---:|---|
| Orthodox 880 Hz | 0.215373 | 9 | generated |
| Western 880 Hz | 4.852475 | 9 | generated |

These are chain smoke results, not converged optimization results. The `synth-geometry` WAVs are axisymmetric modal previews, not localized striker impacts. The reduced `synth-contact` attempt did not complete within the available execution window; contact-driven audio remains an open gate.

## Source correction

`synth-contact` displayed and range-checked `--modal-max-modes`, but its argument parser did not read the option. Stage26 adds the missing parser branch. A CLI smoke check confirms the option is recognized and an out-of-range value is rejected by validation rather than reported as an unknown option.

## Documentation and archive cleanup

- Consolidated current instructions in `README.md`, `docs/PROJECT_GUIDE.md` and `docs/RUN_OPTIMIZATION_EXAMPLES_RU.md`.
- Clarified the difference between the starter geometry, `num_knots`, saved `r_knots`, modal preview and localized-contact synthesis.
- Removed duplicate `RELEASE_NOTES_STAGE*.md` files; historical entries remain in `CHANGELOG.md` and stage audit documents.
- Removed transient Stage21 mode/metadata dumps except the four source pairs required to rerun the Stage22 truncation aggregation. Retained aggregate CSV results, source fixtures and research code.
- Removed the obsolete `make_audio.cmd` wrapper and its generated `bells/best_bell.dat` output. The CCX regression fixture under `tests/reference/ccx/` remains intact.
- Excluded build directories, generated WAVs, logs and temporary audit outputs from the release archive.

## Verification

- GCC 14.2 / C++17 Release: `bell` target built successfully.
- CLI: `synth-contact --help` advertises `--modal-max-modes`; the parser/range smoke check passed.
- Focused CTest: `target_profile_loader_contract`, `modal_family_tracking`, `meridian_endpoint_tangency_contract`, `cylindrical_modal_family_tracking` — 4/4 passed.
- `tools/audit_modal_truncation_feedback.py` reran from the retained minimal Stage21 source data and regenerated the two Stage22 aggregate CSV files.
- All project JSON files parsed; all local Markdown links resolved.
- Full all-target build/CTest and Windows/MSYS2 validation were not run in this stage.
