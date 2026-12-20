# Stage 41 — modal amplitude sensitivity audit

## Purpose

Check whether changing the assumed finite contact patch produces stable modal amplitudes and energy distribution, and place this beside the existing mesh-resolution evidence. This stage is diagnostic. It does not change the production mesh, modal count, contact law, damping, or synthesis defaults.

## Why frequency convergence is not enough

A stable eigenfrequency does not guarantee a stable strike amplitude. Modal excitation depends on the mode shape sampled over the strike patch, modal mass, contact trajectory, and contact model. Near-degenerate eigenvectors may rotate within their subspace; their individual signed coupling coefficients are not invariant. For such clusters, compare group energy and subspace measures rather than the amplitude of an arbitrarily oriented individual eigenvector.

## Runs completed in this stage

All new runs use archived `bells/best_geometry.json`, requested modal cap 20, Fourier order 8, strike height 0.72, 0.045 kg striker at 1.2 m/s, Hertz stiffness 2e7 N/m^1.5, contact duration 0.002 s, T60 5 s, and unnormalized directional acoustic proxy.

| Mesh nodes | Patch sigma (m) | Modes returned | Max returned frequency (Hz) | Bell energy transfer fraction |
|---:|---:|---:|---:|---:|
| 11 | 0.006 | 14 | 660.997 | 0.00168247 |
| 11 | 0.012 | 14 | 660.997 | 0.00166072 |
| 11 | 0.024 | 14 | 660.997 | 0.00154393 |
| 17 | 0.006 | 14 | 660.997 | see metadata |

The 11-node patch sweep changes total represented bell-energy transfer from 0.1682% to 0.1544% of initial striker energy (about 8.2% relative from smallest to largest patch). Peak contact force changes only from 184.232 N to 184.237 N. The leading near-degenerate group (group 3) carries 69.69%, 69.22%, and 67.67% of the energy represented by the 14 returned modes for patch radii 0.006, 0.012, and 0.024 m respectively. These percentages are normalized within the truncated modal set; they are not fractions of total physical bell energy.

This is a useful warning: the contact-patch assumption changes the distribution and total energy transfer even though the frequencies and number of returned modes are identical. It does not establish which patch radius is physically correct.

## Existing mesh comparison context

Stage 36 compared 11- and 17-node meshes at a 0.012 m patch radius, but requested 24 modes and returned 32. Early corresponding frequencies moved by about 0.9–6.1%. The leading group energy share changed from 36.51% to 35.88%, but that comparison is normalized over 32 returned modes and cannot be combined numerically with the 14-mode Stage 41 sweep. Stage 36 did not establish mesh convergence.

The additional Stage 41 17-node / 0.006 m run is retained as raw diagnostic data, but the corresponding 17-node / 0.012 m run did not complete within the execution window. The planned 23/31-node matrix was not completed. No conclusion about monotonic mesh refinement or a converged amplitude distribution is justified.

## Important interpretation

1. The solver returned 14 modes for a requested cap of 20; the cap is not the actual usable count.
2. The highest returned frequency in the 11-node runs is only about 661 Hz. This returned modal set is not a complete broadband description of the impact.
3. High-mode individual amplitudes should not be trusted merely because the eigenproblem converged. Contact coupling and eigenvector orientation, especially inside near-degenerate groups, can make individual coefficients sensitive.
4. Increasing mesh density is not inherently destabilizing or physically wrong. It can improve spatial resolution. But it can expose more high-frequency modes whose shapes are poorly resolved on the old mesh, and can change modal coupling. A finer mesh must therefore be accompanied by family/subspace tracking and amplitude/energy sensitivity checks.
5. Acoustic outputs are directional uncalibrated proxies, not measured sound pressure. Small numerical differences in these proxies are not automatically audible; audibility cannot be inferred without controlled listening or measurement.

## Decision

- Keep production mesh and default modal cap unchanged at this stage.
- Do not add arbitrary high-frequency amplitude roll-off.
- Do not interpret 0.1% numerical frequency convergence as 0.1% physical accuracy.
- Treat current modal amplitudes as model-dependent estimates, not validated physical amplitudes.
- Before tuning the sound, obtain a controlled reference: measured impact location/force or calibrated recordings, and a mesh × patch study with consistent modal-family tracking. Use grouped modal energy for near-degenerate clusters.
- The engineering objective should be a stable, audibly adequate low/mid-frequency modal subset, not the largest computable eigenpair count.

## Verification and limitations

- `bell` Release target compiled successfully with GCC in the current Linux environment.
- Four new diagnostic runs completed; their WAV, metadata, and modal CSV files are retained under `research/stage41_modal_amplitude_sensitivity/`.
- The wider matrix exceeded the available execution window and is explicitly incomplete.
- No production solver code or default behavior was changed.
- No full CTest suite, Windows/MSYS2 build, calibrated acoustic measurement, or blind listening test was performed.
