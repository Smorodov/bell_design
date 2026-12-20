# Stage 44 — axisymmetric solver correspondence and small-mesh modal sweep

Date: 2026-12-19

## Scope

This stage checks whether the legacy meridional axisymmetric FEM and the newer cylindrical vector-Fourier FEM describe the same `m=0` structural problem on identical meshes. It also performs a small contact-modal sweep on the Stage43 `bells/best_geometry.json` snapshot.

No production equations, material presets, geometry, contact parameters, synthesis defaults, or modal-selection rules were changed. The work adds one focused reproducibility audit and records the experiments. No broad test suite was run.

## 1. Same-mesh axisymmetric correspondence

The comparison uses the Stage43 reference geometry and the same generated mesh for both solvers at profile resolutions 11, 15, 31, and 51 nodes. Material and units are identical. The vector-Fourier system is restricted to `m=0`; its decoupled circumferential torsion DOFs are suppressed and radial axis regularity is imposed, matching the legacy meridional `(r,z)` subspace.

Eight positive eigenfrequencies are compared per mesh.

| Profile nodes | Maximum relative difference between solvers |
|---:|---:|
| 11 | 5.1e-8 |
| 15 | 2.3e-14 |
| 31 | 3.6e-10 |
| 51 | 3.0e-10 |

The maximum over all 32 matched pairs is `5.1e-8`. Thus the two implementations are numerically equivalent for the tested circular `m=0` problem. This is strong evidence that the basic axisymmetric stiffness/mass formulation, unit conversion, and axis constraints agree between the two code paths.

The mesh itself is not converged at 11–31 nodes. Maximum changes among the first eight legacy frequencies were:

- 11 to 15 nodes: 13.80%
- 15 to 31 nodes: 10.53%
- 31 to 51 nodes: 2.82%

The 31-to-51 change is much smaller, but the upper modes still move more than the first few. The 51-node mesh is a useful small-mesh reference, not proof of full production convergence.

Full values are in `research/stage44_axisymmetric_mesh/axisymmetric_mesh_correspondence.csv`.

## 2. Contact-driven multi-harmonic modal sweep

Runs use the Stage43 `bells/best_geometry.json`, `m=0..8`, 12 mm Gaussian strike patch, 0.045 kg striker, 1.2 m/s initial velocity, and unchanged contact stiffness `2e7 N/m^1.5`.

| Mesh nodes | Modal cap | Modes used | Highest mode (Hz) | Energy transferred | Raw acoustic RMS proxy |
|---:|---:|---:|---:|---:|---:|
| 11 | 20 | 14 | 660.997 | 0.166% | 0.01938 |
| 11 | 40 | 40 | 1369.61 | 0.318% | 0.06909 |
| 15 | 40 | 40 | 1348.03 | 0.408% | 0.06200 |
| 31 | 20 | 14 | 649.144 | 0.191% | 0.01869 |

Increasing the cap from 20 to 40 at 11 nodes expands the returned band from about 661 Hz to 1.37 kHz and changes energy transfer and the unnormalized acoustic proxy materially. Therefore the 20-mode cap is insufficient for this contact calculation. Peak normalization hides absolute-level differences in the final PCM files and must not be used to judge convergence.

The 11-node and 15-node 40-mode runs have similar upper spectral coverage, but the transferred energy differs. This is evidence that the impact projection and modal basis are still mesh-sensitive; it is not a basis for choosing the 11-node result as a reference.

All contact runs conserve the energy of their truncated coupled system to about `1.4e-8`–`3.5e-8` relative error. This verifies numerical integration consistency, not physical completeness of the modal basis.

The 11-node/80-mode and 21-node/40-mode exploratory runs exceeded the available execution window and are not counted as completed results.

## 3. Important non-reproduction of the user's uploaded metadata

The uploaded `orthodox_440Hz_contact_metadata.txt` reports 14 modes ending at `275.423 Hz` for a 31-node mesh. Running the Stage43 snapshot with the same reported mesh-node count and modal cap produces 14 modes ending at `649.144 Hz` instead.

Therefore the uploaded result cannot be reproduced from the Stage43 `bells/best_geometry.json` snapshot. The metadata file does not include the actual geometry dimensions/profile, material preset values, thickness-layer count, or source archive revision. At least one of those inputs or the source revision differs. The Stage44 sweep must not be presented as a direct reproduction of that 275 Hz result.

To resolve this exact discrepancy, the next comparison requires the `best_geometry.json` that generated the uploaded metadata and the exact project archive/revision used for that run. Do not change material modulus or mesh rules to force the two results to agree.

## 4. Conclusions

1. Legacy axisymmetric and vector-Fourier `m=0` solvers agree to numerical precision on identical meshes. No mismatch was found between these two axisymmetric formulations.
2. Mesh resolution is a separate source of error: 11–31 nodes are too coarse for stable higher modes; 31-to-51 is appreciably better but not a universal convergence proof.
3. The contact solver's 20-mode cap truncates the useful spectrum in these runs. Raising it to 40 materially changes energy transfer and raw acoustic output.
4. The user's 275.423 Hz metadata is not reproducible from the Stage43 geometry snapshot. Exact geometry/source provenance is needed before attributing that discrepancy to the FEM formulation.

## Validation performed

- Built `bell` and `axisymmetric_mesh_correspondence_audit` with GCC/CMake Release.
- Ran `axisymmetric_mesh_correspondence_audit`: PASS, four meshes, eight frequencies each.
- Ran the existing `cylindrical_internal_solver_compare`: PASS.
- Completed four `synth-contact` runs: (11,20), (11,40), (15,40), (31,20).
- No full CTest run, no Windows build, and no independent 3D CalculiX run. CalculiX was not available in this environment.
