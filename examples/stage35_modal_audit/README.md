# Stage35 modal audit preview

These are smoke-test artifacts generated from `bells/best_geometry.json` using a reduced 17-node mesh, 24 requested modes, maximum azimuthal harmonic order 4, 1 s audio duration, and a structural-loss sensitivity value eta=0.002. They are not a converged production render and are not calibrated SPL.

- `contact_preview.wav`: preview generated with Gaussian patch sigma 12 mm.
- `contact_modal_audit.csv`: per-mode and near-degenerate-group energy/acoustic diagnostics for sigma 12 mm.
- `patch_sigma_006mm_modal_audit.csv` and `patch_sigma_024mm_modal_audit.csv`: patch-size sensitivity examples. The WAVs for these two sensitivity cases are intentionally omitted.
- `contact_metadata.txt`: run parameters and energy-balance report.

The example demonstrates why mode amplitudes need not decrease monotonically with frequency. In this particular reduced test, a near-degenerate pair around 414 Hz receives a large fraction of the impact energy, while the lowest pair around 132 Hz receives much less. This is a model diagnostic, not evidence that the same distribution applies to every bell.
