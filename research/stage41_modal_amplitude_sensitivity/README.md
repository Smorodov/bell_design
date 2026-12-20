# Stage 41 diagnostic data

These files are raw `synth-contact` outputs for a bounded sensitivity probe.

- Geometry: archived `bells/best_geometry.json` (prime frequency field 864 Hz; not certified as an 880 Hz optimized geometry).
- Mesh: 11 nodes for the patch-radius sweep; one additional 17-node / 0.006 m run.
- Requested modal cap: 20; the physical modal filter returned 14 modes in these runs.
- Fourier order: 8; strike height 0.72; striker 0.045 kg at 1.2 m/s; Hertz stiffness 2e7 N/m^1.5; contact duration 0.002 s; T60 5 s; unnormalized directional proxy.
- Patch radii: 0.006, 0.012, 0.024 m.

The audio files are short diagnostic proxies, not calibrated SPL and not final bell renders. The 17-node / 0.012 m run was not completed in this execution window; the 23/31-node matrix was not completed. Do not interpret this as a full mesh × patch convergence study.
