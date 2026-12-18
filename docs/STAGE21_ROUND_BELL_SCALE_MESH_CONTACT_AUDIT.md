# Stage 21 — Round-bell scale, mesh and contact-step audit

Date: 2026-12-07

## Scope and execution status

This first Stage 21 result package is based on the Stage 20 archive
`BellOptimizer-1.2.185-round-bell-modal-spectral-quality-audit-stage20-2026-11-12.zip`.

Seven successful synth-clapper calculations were completed:
- Four physical scales (0.2, 0.5, 1.0, 2.0), all at 51 meridional mesh nodes.
- Mesh convergence at scale 1.0 using 51, 71 and 101 nodes.
- One contact-step sensitivity rerun at scale 1.0 / 51 nodes, halving the
  contact integration step from 2.0e-6 s to 1.0e-6 s.

The original full 4-scale × 3-mesh matrix is not complete: mesh 71 and 101
were not yet run at scales 0.2, 0.5 and 2.0. Those cases remain follow-up work.

No optimizer objective, candidate selector, production thresholds, or rejection
policy was changed.

## Common setup

- Geometry: supplied circular profile cases `geometry_0.2.json`,
  `geometry_0.5.json`, `geometry_1.json`, `geometry_2.json`.
- Material: `bell_bronze_reference`; fixed T60 = 5 s.
- Audio: 48 kHz, 6 s, mono, float32 raw proxy, normalization disabled.
- Adaptive modal solve cap: 192 requested modes. The solver returned 200 modes
  after pair-buffer handling, with four adaptive solves per calculation.
- Clapper scaling: mass = 5 s^3 kg; COM length = 0.46 s m; tip length =
  0.52 s m; tip radius = 0.035 s m; initial angular velocity = 3.2/sqrt(s) rad/s.
- Pivot: `pivot_z = 0.01617130 * s` m.
- Contact step = `2e-6 * sqrt(s)` s; impact horizon = `0.25 * sqrt(s)` s,
  except the half-step sensitivity run.
- Strike height remained approximately 69% of bell height, inside the 50–70% band.

## Four-scale results (51 nodes)

| Scale | Modes | Maximum represented frequency | 20 kHz covered | Energy transfer | Relative energy drift |
|---:|---:|---:|:---:|---:|---:|
| 0.2 | 200 | 32,364.2 Hz | Yes | 32.0734% | 2.78361e-5 |
| 0.5 | 200 | 12,945.7 Hz | No | 36.3517% | 3.67119e-5 |
| 1.0 | 200 | 6,472.84 Hz | No | 39.8724% | 4.42074e-5 |
| 2.0 | 200 | 3,236.42 Hz | No | 43.6114% | 5.37704e-5 |

The maximum represented frequency scales almost exactly as 1/s. The 0.2-scale
case reaches about five times the frequency of scale 1, while scale 2 reaches
about half. Only scale 0.2 covers the requested 20 kHz ceiling. Larger profiles
remain spectrally incomplete at the 192-mode request cap.

Energy transfer fraction increases monotonically with scale in this four-point
sample. This is specific to this geometry, clapper law and contact setup; it is
not a universal scale law and does not justify changing production selection.

## Mesh convergence at scale 1.0

| Mesh nodes | Maximum frequency | Energy transfer | Bell modal energy | Peak contact force | Contact duration | Energy drift |
|---:|---:|---:|---:|---:|---:|---:|
| 51 | 6,472.84 Hz | 39.8724% | 2.15987 J | 20,935.0 N | 1.072 ms | 4.42074e-5 |
| 71 | 6,381.57 Hz | 39.5768% | 2.14386 J | 20,868.1 N | 1.088 ms | 9.36807e-5 |
| 101 | 6,332.52 Hz | 39.7455% | 2.15300 J | 20,888.4 N | 1.082 ms | 7.43470e-5 |

From 51 to 101 nodes, maximum represented frequency falls by 2.17%;
energy transfer changes by only -0.32% relative (about -0.127 percentage
points). Peak force changes by about -0.22%, and contact duration by about
+0.93%. All three runs keep conservative energy drift below 1e-4.

The broad modal energy distribution is stable across these three meshes:
most energy remains in the 250–500 Hz and 500–1000 Hz bands. This is a
band-integrated comparison, not a mass-weighted eigenvector/subspace shape
comparison; near-degenerate modal families still require the dedicated
subspace metric described in Stage 20.

## Contact integration step sensitivity

At scale 1.0 / 51 nodes, halving the contact step from 2.0e-6 s to 1.0e-6 s
while keeping the 0.25 s impact horizon fixed produced identical displayed
values for maximum represented frequency (6,472.84 Hz), contact duration
(1.072 ms), peak contact force (20,935.0 N), bell modal energy (2.15987 J),
energy transfer fraction (39.8724%) and raw acoustic RMS proxy (9.27371).

Relative energy drift changed from 4.42074e-5 to 4.42383e-5 (about 0.07%
relative). This indicates good step-size stability for this one tested case,
not a global contact integrator convergence proof.

## Modal energy distribution

`stage21_modal_energy_bands.csv` contains energy fractions summed into fixed
frequency bands for all completed runs. Most original per-mode CSV and verbose metadata dumps were transient diagnostics
and have been removed. Only the four scale-1 modal-cap input pairs needed to
re-run the Stage22 truncation aggregation are retained. WAV files were
intermediate products and are not retained. RMS values are
raw acoustic proxies, not calibrated SPL.

For scale 1.0, approximately 99.8% of bell modal energy at separation lies
below 2 kHz. For scale 0.2, a much larger fraction lies between 2 and 8 kHz,
consistent with the inverse-scale frequency shift. These values describe this
clapper impact and are not a measure of perceived loudness.

## Conclusions

1. Energy conservation remained numerically tight in all seven calculations
   (relative drift below 1e-4).
2. Scale-1 transfer and contact metrics are stable across 51/71/101 nodes.
3. Halving the contact step produced no meaningful change at displayed
   precision for the tested scale-1 case.
4. The 200-mode adaptive solve is still insufficient for 20 kHz coverage
   except at scale 0.2. At scale 2, the represented spectrum ends near 3.24 kHz.
5. The added 24-cap screening (32 modes actually used) is mesh-stable between
   51 and 71 nodes, but not mode-count converged: at scale 1 its transfer
   estimate is 4.91 percentage points above the 200-mode result. A 96-cap /
   104-return solve is within 0.53 percentage points for that one case.
6. The four-scale energy-transfer trend is monotonic for this test family,
   but it should remain diagnostic only.
7. No modes are classified as parasitic, and no weak-mode rejection or
   optimizer objective changes are warranted by this evidence.


## Additional low-mode screening (2026-12-08)

To test whether approximately 20 modes are sufficient, an additional fixed-cap
screening sweep was run. The CLI request was 24 modes; the eigensolver returned
32 modes because it retains a pair buffer. For scales 0.2, 0.5, 1.0 and 2.0,
these runs were completed on both 51- and 71-node meshes. All eight runs had
energy drift below 5.5e-5.

| Scale | Transfer at 51 nodes | Transfer at 71 nodes | Difference |
|---:|---:|---:|---:|
| 0.2 | 34.9867% | 34.6818% | 0.305 pp |
| 0.5 | 40.3852% | 40.0896% | 0.296 pp |
| 1.0 | 44.7788% | 44.5141% | 0.265 pp |
| 2.0 | 49.3268% | 49.1182% | 0.209 pp |

At a fixed low modal count, mesh 51-to-71 sensitivity is small. However, this
does **not** establish that 24 requested modes are sufficient: modal truncation
changes the energy-transfer estimate substantially.

A mode-count ladder was therefore run at scale 1.0 / 51 nodes:

| Requested cap | Modes actually used | Maximum represented frequency | Energy transfer |
|---:|---:|---:|---:|
| 24 | 32 | 1,229.64 Hz | 44.7788% |
| 48 | 56 | 2,143.56 Hz | 41.3730% |
| 96 | 104 | 3,661.24 Hz | 40.3976% |
| 192 | 200 | 6,472.84 Hz | 39.8724% |

The 24-cap result differs from the 200-mode baseline by 4.91 percentage points;
the 48-cap result differs by 1.50 pp; and the 96-cap result differs by 0.53 pp.
For this one scale and mesh, 96 requested modes appear much closer to the
200-mode energy-transfer estimate, but this is not yet a universal minimum for
all scales/geometries. The trend is monotonic in this ladder, but a separate
mode-family and shape comparison remains necessary.

Spectral completeness is a different question. Even 104 returned modes only
reach 3.66 kHz at scale 1.0, while the 200-mode baseline reaches 6.47 kHz;
neither covers the 20 kHz synthesis ceiling. Thus 20–24 modes are not adequate
for reliable energy-transfer estimation in this tested case and are far from
sufficient for broad-band acoustic completeness.

The scale-0.2 / 101-node / 24-cap run did not finish within the available
execution window and is intentionally excluded. The 101-node scale-1 baseline
from the original Stage21 package remains the only 101-node result. No WAVs
from this screening sweep are retained; metadata and per-mode CSVs are kept
for reproducibility.

## Follow-up work

- Complete mesh 101 calculations at scales 0.2, 0.5 and 2.0 only if full
  cross-scale mesh convergence is still required; 24-cap runs at 51/71 nodes
  show small mesh sensitivity but materially under-estimate modal energy transfer.
- Investigate efficient spectral coverage extension for large scales beyond
  the current 192-request / 200-return modal cap.
- Add modal-family/subspace tracking to cross-mesh comparisons before using
  mode-by-mode differences as evidence.
- Keep acoustic RMS as an uncalibrated proxy until radiation and loudness
  calibration are separately validated.

## Reproducibility files

- `research/scale_audio_audit/stage21/stage21_run_summary.csv`
- `research/scale_audio_audit/stage21/stage21_modal_energy_bands.csv`
- `research/scale_audio_audit/stage21/stage21_modal_count_screening.csv`
- `research/scale_audio_audit/stage21/stage21_modal_count_comparison_scale1_mesh51.csv`
- The four Stage22 source pairs under `modal_count_screening/{modes,metadata}/`
  and `modes/s1_mesh51_smoke_modes.csv` / `metadata/s1_mesh51_smoke_metadata.txt`.

## Comparison with Stage 20

Stage 20 reported transfer fractions of 34.73%, 40.01%, 44.31% and 48.76%
for scales 0.2, 0.5, 1.0 and 2.0, respectively, using a 31-node mesh and
32-mode solve. Stage 21 at 51 nodes / 200 returned modes reports 32.07%,
36.35%, 39.87% and 43.61%. The differences are -2.66, -3.66, -4.44 and
-5.15 percentage points. Since both mesh density and modal count changed,
this is not an isolated modal-count experiment. It does show that the earlier
32-mode transfer figures should not be treated as final high-mode estimates.

The per-mode energy distribution also shifts strongly with scale. At scale
0.2, about 89.7% of modal energy is between 2 and 8 kHz; at scale 1.0, only
about 0.22% lies above 2 kHz. The corresponding distribution table is in
`stage21_modal_energy_bands.csv`.
