# Stage 34 — configuration-driven unlisted modal suppression

## Purpose

Add an optional soft acoustic penalty for modal groups not explicitly selected by a target profile. The protected set is derived from the selected JSON profile at runtime; no fixed number of target modes and no contiguous-prefix assumption are introduced.

## Behavior

- Protect `frequency_reference.mode`.
- Protect every `frequency_targets[].mode` selector.
- Protect both `amplitude_targets[].mode` and `amplitude_targets[].reference_mode` selectors.
- Keep zero-weight selectors protected without activating their corresponding target constraint.
- Compare each unlisted modal-group pressure norm against the strongest protected group's pressure norm.
- Apply a hinge above the configured relative threshold and aggregate by RMS, so a varying number of returned modal groups does not linearly inflate the penalty.
- Continue using the existing root-sum-square pressure norm for degenerate groups.
- Add the weighted suppression term to the experimental `clapper_acoustic` objective only.
- Leave all existing behavior unchanged when disabled; reject enabling it with `frequency_profile`.

## Configuration

See `bells/evolution_orthodox_acoustic.json`:

```json
"unwanted_mode_suppression": {
  "enabled": true,
  "weight": 0.25,
  "relative_threshold": 0.05
}
```

The option is disabled when omitted. Weight and threshold must be finite and non-negative. The example values are initial tuning values, not perceptually calibrated constants.

## Validation

- `bell` built successfully with GNU C++ 14.2.0 / C++17.
- `clapper_acoustic_objective_contract`, `target_profile_loader_contract`, and `config_schema_contract`: 3/3 targeted CTests passed.
- The acoustic objective contract covers variable target counts, sparse selector sets, zero-weight selectors, amplitude target/reference protection, threshold behavior, and degenerate-subspace invariance.
- Full CTest, production optimization, and Windows/MSYS2 validation were not run.
