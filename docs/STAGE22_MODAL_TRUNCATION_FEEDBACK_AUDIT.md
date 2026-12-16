# Stage 22 — Modal truncation feedback audit

Date: 2026-12-12

## Purpose and scope

Stage 21 showed that the scale-1.0 / 51-node energy-transfer estimate changes as
more modes are included. This audit determines whether that difference is
primarily the energy carried directly by the additional modes, or whether
adding modes changes the nonlinear clapper/contact trajectory and therefore
the energy in modes already present.

This is a post-processing audit of the retained Stage 21 per-mode CSV and
metadata files. **No new physical simulations were run.** The source solver,
optimizer objective, candidate selector, production thresholds and rejection
policy were not changed.

Compared runs use the same scale-1.0 circular geometry, 51-node mesh, clapper
parameters, material preset, contact law, strike position, time integration,
listener and audio settings. The requested modal caps were 24, 48, 96 and 192;
the solver returned 32, 56, 104 and 200 modes respectively because of its
pair-buffer handling. The 200-mode run is the retained Stage 21 smoke/baseline
run and is used as the comparison reference.

## Results

| Requested cap | Modes used | Max frequency | Bell modal energy | Transfer | Contact duration | Peak force |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 32 | 1,229.64 Hz | 2.425648 J | 44.7788% | 1.028 ms | 23.015 kN |
| 48 | 56 | 2,143.56 Hz | 2.241160 J | 41.3730% | 1.056 ms | 21.436 kN |
| 96 | 104 | 3,661.24 Hz | 2.188324 J | 40.3976% | 1.068 ms | 21.092 kN |
| 192 | 200 | 6,472.84 Hz | 2.159873 J | 39.8724% | 1.072 ms | 20.935 kN |

All four retained runs have relative energy drift below `7.0e-5`. The transfer
fraction converges monotonically in this one test ladder, but this is not a
universal convergence guarantee or a minimum-mode recommendation.

## Where the truncation difference comes from

The per-mode CSVs allow the shared low-frequency prefix to be compared with
the corresponding prefix of the 200-mode run. Frequencies and ordering agree
for these same-mesh runs. The energy decomposition is:

| Requested cap | Energy in retained run | Same prefix energy in 200-mode run | Prefix difference | Energy in omitted 200-mode tail |
|---:|---:|---:|---:|---:|
| 24 | 2.425648 J | 2.109430 J | +0.316218 J | 0.050442 J |
| 48 | 2.241160 J | 2.156520 J | +0.084640 J | 0.003353 J |
| 96 | 2.188324 J | 2.159463 J | +0.028861 J | 0.000409 J |
| 192 | 2.159873 J | 2.159873 J | 0 J | 0 J |

For the 24-cap run, the omitted high-mode tail in the 200-mode reference
contains only about 2.34% of its total modal energy. Yet the 32 modes shared
with the reference contain **0.316 J more energy** in the truncated run. The
net total is 0.266 J above the 200-mode result. Therefore, the transfer error
cannot be explained simply as energy residing in omitted high modes. Most of
the difference is already present in the states of the modes retained by the
truncated model.

The same pattern persists at larger caps, though it shrinks: the shared-prefix
energy excess is 0.08464 J at 48 requested modes and 0.02886 J at 96 requested
modes, while the omitted reference tails are only 0.00335 J and 0.000409 J.

This is consistent with the implementation of the coupled contact equations:
all included modes contribute to normal displacement at the contact point;
that displacement changes Hertz penetration and contact force; the force
feeds back into each modal acceleration and the clapper torque. Changing the
modal set therefore changes the entire impact trajectory, not just the sum of
energy in newly added modes. This is the main explanation supported by the
current data and source inspection.

## Contact-response evidence

As the modal set grows from 32 to 200 returned modes, contact duration rises
from 1.028 ms to 1.072 ms, while peak force falls from 23.015 kN to 20.935 kN.
The direction and size of these changes are consistent with a meaningful
change in the nonlinear contact trajectory. The energy drift remains small,
so the observed difference is not explained by gross numerical energy loss.

The raw acoustic RMS proxy also falls across this ladder (10.2522, 9.7380,
9.4400, 9.2737), but it is not calibrated SPL and should not be interpreted as
an absolute loudness result.

## Near-degenerate modes and comparison limits

Some frequencies occur as near-identical pairs. Individual modal energy can
move between the two vectors of a pair when the basis rotates within a
near-degenerate eigenspace. The added family CSV therefore also aggregates
energy for numerically coincident frequencies before comparing those pairs.
This prevents a simple basis rotation from being mistaken for a physical
change in total pair energy.

This is only frequency-based clustering within the same mesh and same solver
ordering. It is **not** mass-weighted mode-shape correlation, principal-angle
subspace tracking, or a cross-mesh modal-family audit. The current per-mode
CSV does not retain the full mode shapes needed for those tests. In particular,
individual vector rows should not be used to claim a mode has changed identity.

## Conclusions

1. Modal truncation changes the coupled contact trajectory and the energy in
   modes that remain in the model; it is not merely omission of the high-mode
   energy tail.
2. In the 24-cap case, the shared 32-mode prefix has +0.316 J relative to the
   corresponding 200-mode prefix, while the omitted reference tail contains
   only 0.050 J.
3. Increasing the cap improves the transfer estimate in this test ladder,
   but 96 requested / 104 returned modes still differ from the 200-mode
   reference by about 0.525 percentage points. No universal sufficient mode
   count can be inferred from this single geometry and mesh.
4. The contact force and duration also change with modal cap, supporting the
   nonlinear-feedback interpretation. Energy drift remains below `7.0e-5`.
5. No optimizer or production policy changes are justified by this audit.

## Recommended next stage

Add a diagnostic-only export of each mode's mass-normalized inner-boundary
trace and its normal displacement participation at the actual strike point.
Then compare modes across 51/71/101-node meshes using mass-weighted overlaps
and principal angles for near-degenerate groups. Keep this diagnostic path
separate from production synthesis and do not alter the contact equations or
optimizer acceptance rules until the tracking is validated.

## Reproducibility

Run from the project root:

```bash
python tools/audit_modal_truncation_feedback.py
```

The script uses only the Python standard library and writes:

- `research/scale_audio_audit/stage22/stage22_modal_truncation_summary.csv`
- `research/scale_audio_audit/stage22/stage22_modal_family_energy_comparison.csv`

Inputs are the Stage 21 per-mode CSVs and their corresponding metadata under
`research/scale_audio_audit/stage21/`. The family comparison groups only
numerically coincident frequencies (including near-degenerate pairs); it does
not claim general mode tracking.
