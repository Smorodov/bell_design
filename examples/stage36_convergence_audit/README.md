# Stage 36 contact-spectrum convergence samples

These are two diagnostic runs of the archived `bells/best_geometry.json`, at 11 and 17 meridional mesh nodes. All other contact/synthesis settings were held fixed. They are deliberately retained as raw float32 directional proxy WAVs and per-mode CSV/metadata; they are not calibrated SPL and are not production renders.

Important: the geometry file records a nominal prime frequency of 864 Hz, not 880 Hz. The separate `targets_orthodox_880.json` file is only a target definition. The mesh comparison shows several-percent frequency movement, so neither mesh is converged. See `docs/audits/STAGE36_CONTACT_SPECTRUM_CONVERGENCE_AUDIT.md` before interpreting these files.
