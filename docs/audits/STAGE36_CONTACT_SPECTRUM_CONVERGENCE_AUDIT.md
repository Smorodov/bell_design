# Stage 36 — contact-spectrum convergence audit

## Scope and limits

This is a bounded diagnostic follow-up to Stage 35, not a completed convergence certification and not a final 880 Hz Orthodox bell render. It uses the archived `bells/best_geometry.json` as supplied. That file records `frequencies.prime = 864 Hz`; it is not a geometry proven to meet the `orthodox_880` profile. The separate `bells/targets_orthodox_880.json` is a target definition, not proof that `best_geometry.json` was optimized against it.

The run matrix was intentionally reduced after a larger mesh/mode trial exceeded the available execution window. Two successful runs were retained with identical strike, material, contact, listener, patch and Fourier settings, changing only meridional mesh nodes:

- mesh nodes 11, Gaussian patch sigma 0.012 m, maximum azimuthal harmonic 8, requested modal cap 24 (32 modes returned by adaptive solve);
- mesh nodes 17, same settings (32 modes returned).

Both used 48 kHz, 0.3 s output, 0.002 s requested contact duration, fixed-T60 decay with T60=5 s, and unnormalized float32 output. These settings are diagnostic, not calibrated physical measurements. The WAVs are directional acoustic proxies, not SPL.

## Findings

1. **The low-order mesh is not converged.** Corresponding early sorted frequencies shifted by roughly 0.9–6.1% between 11 and 17 nodes. Examples: the first pair moved from 137.110 to 132.342 Hz (-3.48%); the prominent pair moved from 427.545 to 414.279 Hz (-3.10%); the pair near 606 Hz moved to 568.954 Hz (-6.15%). A 23-node run did not complete in the available time. Do not treat either mesh as production-accurate.
2. **The leading modal energy is not concentrated in the first modes.** At release, the strongest near-degenerate group in both runs was the pair around 414–428 Hz, carrying about 35.9–36.5% of the energy represented by the returned modes. Another strong group around 733–746 Hz carried about 20.4–22.5%. This is consistent with strike-patch coupling and mode shape, and disproves a simple rule that modal energy must monotonically decrease with mode index. These are energy fractions, not direct audible-amplitude rankings.
3. **The modal frequency band is truncated.** The 32 returned modes reached only about 997–1058 Hz, while the requested synthesis ceiling was 20 kHz. Metadata explicitly reports that the synthesis band is not covered. Conclusions apply only to the computed subset; missing higher modes may materially change the sound spectrum.
4. **A metadata defect was found and fixed.** The source configured harmonics `m=0..maxAzimuthalHarmonic`, but the metadata line still claimed `m=0..3`. It now reports the actual selected maximum and that both cosine and sine components are used for nonzero orders.
5. **This was not the full sensitivity matrix.** Patch radii 0.006/0.024 m, harmonic orders 4/12, and a higher mesh were not successfully completed in this run. No claim is made that patch-size or azimuthal-order convergence has been established.

## Interpretation

The user's concern about high-mode amplitudes is worth investigating, but “the first modes must always be strongest” is not a valid physical constraint. A localized strike injects energy according to each mode's displacement over the contact patch; acoustic output then depends on radiation efficiency and observation direction. Compare near-degenerate subspace energy and measured/calibrated sound pressure, not raw eigenvector component magnitude or sorted mode index alone.

Do not add an arbitrary high-frequency roll-off. Before tuning damping or modal amplitudes, the next required work is to obtain a geometry actually optimized for `orthodox_880`, increase mesh and modal coverage until both frequencies and group energies stabilize, and then sweep patch radius and Fourier order under fixed physical impact conditions.

## Reproduction

The two run outputs are retained in `examples/stage36_convergence_audit/`. Reproduce from the project root with:

```sh
bell synth-contact bells/best_geometry.json --output stage36_mesh11.wav \
  --mesh-nodes 11 --modal-max-modes 24 --max-azimuthal-harmonic 8 \
  --contact-patch-radius 0.012 --contact-duration 0.002 --duration 0.3 \
  --normalization none --decay-model fixed-t60 --t60 5
```

Change `--mesh-nodes 11` to `17` for the second retained run.
