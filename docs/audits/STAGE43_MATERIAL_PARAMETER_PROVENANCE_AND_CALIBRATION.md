# Stage 43 — material parameter provenance and calibration clarification

Date: 2026-12-19  
Base: Stage42 physical/mathematical model audit  
Scope: trace the default bell material modulus, verify unit handling, compare literature ranges, and define a proportionate calibration strategy. No production equations, material presets, geometries, modal limits, or synthesis defaults were changed. No test campaign was run.

## Executive conclusion

Stage42 correctly identified that the default `bell_bronze_reference` value is numerically far below published bell-bronze values. However, calling this a likely lost decimal place would be premature. The source code deliberately labels it `Current BellOptimizer production reference bronze; not a historical alloy certification.` The value is a literal preset choice, not a unit-conversion defect. The repository and prior project notes reviewed for this stage do not establish why 11 GPa was selected, nor do they document a calibration against a measured bell or coupon.

Therefore the correct classification is **unverified effective/engineering parameter**, not confirmed material-property typo. It must not be replaced by 90–117 GPa without identifying the intended model and checking how the optimized geometry and contact dynamics were calibrated.

## Source trace and units

- `src/core/bell_material.cpp` defines `bell_bronze_reference` as `E=1.10e4 MPa`, `nu=0.34`, `rho=8.60e-9 tonne/mm^3`.
- Its description says it is the current BellOptimizer production reference, not a historical alloy certification.
- `src/core/bell_types.h` uses the same default values.
- `src/math/units.hpp` conversion is MPa to Pa by multiplying by 1e6. The FEM and Hertz-contact call sites use this shared conversion.
- Stage31 documents that the units refactor deliberately preserved preset values; it did not validate or recalibrate them.
- `bronze_aluminum_reference` is a separate material preset with E=110 GPa; it is not evidence that the bell-bronze value is a typo.
- The reviewed project history and prior discussion do not record a physical measurement or calibration rationale for 11 GPa.

Thus the conversion chain is internally consistent: 11,000 MPa becomes 11 GPa. The unresolved issue is the physical meaning and provenance of the selected number.

## Literature comparison

Published bell-focused sources commonly use substantially higher values:

- Debut et al., *The sound of bronze: Virtual resurrection of a broken medieval bell* (2015), estimate an effective bell-bronze Young's modulus of 86.74 GPa after accounting for porosity.
- A bell-quality study reports CuSn20 at 117 GPa, density 8640 kg/m³ and Poisson ratio 0.34.
- A physical modelling study of a historical bell adjusted E against measured modal frequencies and used E=90 GPa.
- Other bell-design literature uses values around 105–112 GPa.

These are reference values for particular compositions, castings and calibration procedures. They do not prove that every bell must use one universal modulus, nor do they prove that the project's 11 GPa is a simple typo.

## Sensitivity implications

For a fixed geometry, density, Poisson ratio, boundary conditions and a linear-elastic eigenproblem, scaling the entire stiffness matrix by a factor `c` scales eigenfrequencies by `sqrt(c)`. This is a useful first-order sensitivity relation, not a complete material calibration.

Relative to 11 GPa:

| Candidate E | Approx. frequency multiplier |
|---:|---:|
| 86.74 GPa | 2.81 |
| 90 GPa | 2.86 |
| 98.6 GPa | 2.99 |
| 117 GPa | 3.26 |

For the spherical Hertz contact model, the effective modulus depends on both the steel tip and bell moduli. With the project's representative steel tip (200 GPa, Poisson 0.29) and bell Poisson ratio 0.34, the reduced modulus changes from 11.77 GPa at bell E=11 GPa to approximately 67.68–82.38 GPa for bell E=86.74–117 GPa. This is a factor of approximately 5.75–7.00 in Hertz stiffness coefficient at fixed tip radius. Contact duration and modal energy transfer therefore cannot be inferred by merely scaling the structural frequencies.

These figures are sensitivity calculations only. They are not predictions of the sound of a specific bell.

## What the existing optimizer can and cannot tell us

The optimizer can find a geometry whose model frequencies match a target profile under the selected material preset. This does not independently identify the true material modulus. Geometry, thickness, support assumptions and E can compensate for one another in the inverse problem. A good frequency fit under E=11 GPa is therefore not evidence that the alloy itself has E=11 GPa.

Likewise, matching one anchor frequency by changing global size does not validate the modal ratios, mode shapes, impact coupling or absolute clapper contact stiffness.

## Recommended decision

1. Keep `bell_bronze_reference` unchanged for reproducibility; do not silently rewrite old presets or optimized bell profiles.
2. Stop describing 11 GPa as a verified physical property of bell bronze. Describe it as a legacy BellOptimizer engineering parameter with unknown provenance.
3. For a physically interpretable bell case, calibrate a new explicitly named material/model configuration against at least several measured modal frequencies of a known bell with measured geometry and mass. Fit E only after geometry and support conditions are constrained; compare mode shapes or MAC as well as frequencies.
4. If no measured bell is available, expose a documented uncertainty interval and perform a small parameter sensitivity analysis. Do not claim that the resulting geometry is a physically calibrated bell.
5. Calibrate contact parameters separately. Changing E affects Hertz stiffness, but a spherical locally-flat Hertz approximation remains an independent model limitation.

## Scope boundary

This stage is a provenance and analytical-sensitivity clarification. It did not alter production code or material values, regenerate sound, increase mesh density, compute additional modes, or run broad tests. The Stage42 source finding remains valid as a discrepancy against literature, but its interpretation is refined here: **unknown provenance, not a confirmed unit or decimal-place bug**.

## References

- V. Debut et al., “The sound of bronze: Virtual resurrection of a broken medieval bell,” *Journal of Cultural Heritage* (2015), https://www.fct.unl.pt/sites/default/files/documentos/noticias/Debut%20et%20al%20%282015%29%20JCH%20-%20the%20sound%20of%20bronze.pdf
- “Quality Assessment of a Manufactured Bell Using a 3D Scanning Process,” *Sensors* 20 (2020), https://pmc.ncbi.nlm.nih.gov/articles/PMC7764211/
- “Physical modelling techniques for the dynamical characterization and sound synthesis of historical bells,” *Heritage Science* (2021), https://www.nature.com/articles/s40494-021-00620-2
- “Tonal optimization of bells utilizing evolutionary shape optimization,” *Journal of Sound and Vibration* (2021), https://www.sciencedirect.com/science/article/abs/pii/S0022460X21003059
