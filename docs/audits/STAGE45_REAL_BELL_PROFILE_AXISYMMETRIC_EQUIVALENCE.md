# Stage45 — equivalence on the actual bell profile

## Purpose

Check whether the old meridional axisymmetric Q4 solver and the newer vector cylindrical FEM solver remain equivalent on the actual optimized contour stored in `bells/best_geometry.json`, rather than only on a hand-built synthetic contour. This is a correspondence check, not a high-accuracy convergence campaign.

## Geometry and shared setup

The test reads the production geometry values represented by `bells/best_geometry.json`:

- H = 658.3175709034034 mm
- mouth radius = 355.9758748202059 mm
- top thickness = 22.85675347179014 mm
- bottom thickness = 46.62524667849419 mm
- normalized profile knots = 0, 0.130778, 0.216866, 0.45905, 1
- ellipticity = 1

Both solvers use the same `BellGenerator` mesh, material preset, geometry, one through-thickness Q4 layer and profile resolutions 11, 15 and 31. The vector solver is restricted to Fourier harmonic m=0. Eight meridional modes are compared. No production solver equations or default parameters were changed.

## Results

The two solvers produce matching meridional frequencies to numerical roundoff when modes are matched by frequency rather than by sorted index:

| Profile nodes | Max relative difference, 8 matched modes |
|---:|---:|
| 11 | 1.01e-12 % |
| 15 | 1.92e-12 % |
| 31 | 1.36e-11 % |

Detailed mode-to-mode mapping is in `research/stage45_real_profile_equivalence/real_profile_frequency_correspondence.csv`.

## Important interpretation: sorted lists are not one-to-one

The vector cylindrical m=0 formulation has three displacement components (radial, circumferential and axial). The older meridional formulation has only radial and axial components. Therefore, the vector solver also returns torsional/circumferential modes that do not exist in the old two-component meridional model. These additional modes interleave with the meridional modes in the sorted frequency list. A direct comparison of mode 3 with mode 3, mode 4 with mode 4, etc. falsely suggests large disagreement. The correct comparison is by physical mode family; the eight meridional frequencies match to roundoff.

This is a useful distinction for interpreting the contact metadata: a count of returned eigenmodes is not automatically a count of distinct audible bell partials. Some vector modes may have negligible or zero normal surface motion and therefore negligible acoustic radiation under a normal strike. Their participation and acoustic contribution must be checked before treating them as audible spectral components.

## Conclusion

The real optimized bell contour does not reveal a breakdown of equivalence between the two axisymmetric formulations. On the same generated mesh and with m=0, their common meridional eigenfrequencies agree to numerical roundoff at all three tested profile resolutions. The earlier synthetic-contour result is therefore not hiding a geometry-specific frequency mismatch for this actual profile.

This result does **not** validate the non-axisymmetric m=1..8 families, the contact force projection, the 14-mode truncation, or the absolute physical accuracy of the material and support model. Those are separate questions. No high-precision mesh convergence or broad test suite was run, as requested.
