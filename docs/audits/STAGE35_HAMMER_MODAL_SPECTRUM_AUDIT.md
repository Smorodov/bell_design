# Stage 35 — hammer excitation and modal audio audit

## Scope

This stage improves the hammer-driven `synth-contact` path. It does not change the optimizer objective or the separate clapper simulation.

## Changes

1. **Finite-area strike coupling.** The former single-node point coupling is replaced by a Gaussian-weighted surface patch. The same normalized patch average is used in the contact displacement and in each mode's generalized force coefficient. This preserves reciprocal coupling in the reduced modal contact model and avoids a mathematical Dirac strike's unrestricted spatial bandwidth. `--contact-patch-radius` controls the Gaussian sigma (default 0.012 m; this is a modeling parameter, not a measured hammer-tip radius).
2. **Azimuthal basis coverage.** `--max-azimuthal-harmonic` controls the highest Fourier order (default 8, allowed 1..16). The evaluator includes both cosine and sine components for each nonzero order. This removes the former fixed order-3 ceiling in `synth-contact`.
3. **Per-mode decay option.** `--decay-model fixed-t60|structural-loss` now selects the existing validated modal decay law for this command. `fixed-t60` remains the default. `structural-loss` applies `alpha_i = pi * eta * f_i`; it must only be used with a defensible loss-factor value. The default eta shown in help/config is a sensitivity placeholder, not a measured bronze property.
4. **Modal diagnostic CSV.** Every successful `synth-contact` run writes `<output>_modal_audit.csv` with frequency, near-degenerate frequency-group membership (0.1% grouping tolerance), modal mass, patch coupling, energy at separation, individual and group energy fractions, peak modal coordinate/velocity, decay coefficient, and isolated acoustic peak/RMS proxies. These acoustic values are directional and uncalibrated; they are not SPL.
5. **Time-step consistency.** The actual integration step `duration / ceil(duration/requested_step)` is retained in the contact result and used to timestamp hammer release. This removes a small timing mismatch when the requested duration is not an integer multiple of the requested step.

## Interpretation

Modal energy and audible amplitude are not expected to decrease monotonically with mode number. A mode with a large normal displacement over the strike patch can receive more energy than a lower mode; radiation efficiency and the acceleration-to-pressure conversion can also make a mechanically modest mode acoustically prominent. The CSV is intended to identify where the distribution changes.

Do not add an arbitrary high-frequency amplitude roll-off. Any additional frequency-dependent attenuation must be supported by measured material loss, acoustic radiation loss, contact-tip mechanics, or comparison with measured bell recordings.

## Current model limits

- The Gaussian patch is a reduced-order spatial averaging approximation, not a full 3D Hertz contact-pressure solution. The Hertz stiffness remains an effective lumped contact parameter and may need recalibration when patch radius changes.
- `structural-loss` models structural loss only. It does not yet add a rigorously energy-coupled acoustic radiation damping term to each structural mode.
- The modal radiation output remains a linear far-field proxy and is not calibrated SPL.
- The azimuthal harmonic cap and adaptive modal cap must be checked for convergence for each bell size and strike position.
- Nearly degenerate modal pairs should be compared by pair/group energy, not by individual eigenvector amplitude, because the basis orientation inside a degenerate subspace is arbitrary.

## Reproduction

Example:

```sh
bell synth-contact bells/best_geometry.json \
  --output contact.wav --contact-patch-radius 0.012 \
  --max-azimuthal-harmonic 8 --modal-max-modes 192 \
  --decay-model fixed-t60 --t60 5 --normalization none
```

Outputs:

- `contact.wav`
- `contact_metadata.txt`
- `contact_modal_audit.csv`

For a sensitivity study, repeat with patch sigma values such as 0.006, 0.012 and 0.024 m, and harmonic orders 4, 8 and 12 while holding geometry, mesh, impact energy and listener position fixed.
