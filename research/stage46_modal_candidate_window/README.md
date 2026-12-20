# Stage46 — modal candidate-window underfill fix

## Problem

The contact synthesis CLI requested a target of 20 usable modes, but
`evaluateAdaptiveModalBand()` subtracted the evaluator's 12 guard candidates
before calling the evaluator. The evaluator then added those 12 candidates
back. Consequently, the global eigensolver inspected only 20 eigenpairs total.
After filtering invalid/near-null candidates, only 14 physical modes remained.
The adaptive loop stopped because the requested CLI cap (20) had been reached,
although the usable-mode target had not been met.

This can truncate the spectrum before the axisymmetric mode near the designed
hum and make contact synthesis sound unlike the symmetric modal synthesis.

## Change

- Pass the full requested synthesis count to the cylindrical evaluator.
- The evaluator's own `+12` candidate surplus remains responsible for guard
  candidates; it is no longer cancelled by the caller.
- Limit output to the requested count, extending the cutoff only when needed
  to retain a numerically degenerate Fourier eigenspace.
- Keep the existing symmetric solver and the physical contact model unchanged.

## Targeted verification

Built the `bell` executable in Release mode and ran `synth-contact` on the
Stage45 `bells/best_geometry.json` profile with mesh-nodes=31,
modal-max-modes=20, max-azimuthal-harmonic=8 and the Stage45 hammer parameters.

Before the change:
- 14 modes returned;
- highest frequency 649.144 Hz;
- energy transfer fraction 0.190811%.

After the change:
- 20 modes returned;
- highest frequency 749.201 Hz;
- energy transfer fraction 0.259393%;
- contact energy relative error 1.36943e-08;
- peak contact force 184.1878 N.

The original 14 lower frequencies remain in the spectrum and six additional
physical modes are now included, extending coverage above the expected
axisymmetric bell partial region. This confirms the under-filled candidate
window was real and that the change fixes the premature 14-mode cutoff on this
profile.

## Scope and limitations

This is a targeted integration check, not a full physical validation of the
non-axisymmetric FEM model or a calibrated SPL validation. The test profile is
the Stage45 `bells/best_geometry.json`; the user's separately uploaded
`best_geometry(1).json` was not available in this build workspace, so the
exact user-profile run must be repeated when that file is supplied in the
current workspace. The symmetric model was not modified.
