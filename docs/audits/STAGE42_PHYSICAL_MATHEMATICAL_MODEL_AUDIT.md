# Stage 42 — physical and mathematical model audit

Date: 2026-12-19  
Base: Stage41 modal-amplitude sensitivity audit  
Scope: physical assumptions, governing equations, parameter plausibility, model conditioning and interpretation of error. This is a source-and-document audit, not a new mesh-convergence campaign. No production code, geometry, material preset, modal cap or synthesis default was changed.

## Executive conclusion

The current pipeline is a useful reduced-order *qualitative* model, but it is not yet a quantitatively validated predictor of the sound of a real bell. Its main limitation is not eigensolver precision. It is uncertainty in physical inputs and omitted/collapsed physics.

The most important finding is a material-parameter discrepancy that must be resolved before interpreting absolute frequencies: the default `bell_bronze_reference` uses E = 11,000 MPa = 11 GPa, while published bell-bronze / CuSn20 examples report values around 86.7–117 GPa. Density and Poisson ratio are in a plausible range. The current default modulus is therefore roughly 8–11 times lower than these references. For an otherwise unchanged linear elastic model, frequencies scale approximately with sqrt(E), so this alone can shift frequencies by a factor of roughly 2.8–3.3. This is a high-priority provenance issue, not permission to change the preset blindly: existing optimized geometries may have compensated for it.

The second major issue is that the structural eigenproblem has no explicit physical suspension/support model. The axis regularity transform enforces mathematical behavior at r=0; it does not represent the crown, clapper support, yoke, or suspension boundary. The bell is effectively treated as an unconstrained body apart from axis regularity, with near-zero rigid-body modes filtered numerically. This can affect low-frequency modes and modal participation.

The contact and acoustic stages are further approximations: a scalar spherical Hertz law drives a truncated linear modal model; damping is applied after release; acoustic radiation is calculated as a directional pressure proxy, but its dissipated power is not fed back as mode-dependent radiation damping. Thus the simulated sound level and decay are not calibrated physical predictions.

## Findings by importance

### A. Critical — default bell-bronze Young's modulus is suspiciously low

Source: `src/core/bell_material.cpp`, `src/core/bell_types.h`, `docs/PROJECT_GUIDE.md`, `tests/material_preset_contract.cpp`.

- Default preset: E = 1.10e4 MPa = 11 GPa; nu = 0.34; rho = 8.60e-9 tonne/mm^3 = 8600 kg/m^3.
- The project itself includes a second bronze/aluminium-bronze reference with E = 1.10e5 MPa = 110 GPa.
- External bell-material literature found in this audit reports CuSn20 at 117 GPa and density 8640 kg/m^3; a bell-bronze study estimates an effective modulus of 86.74 GPa; another bell-metal source reports about 98.6 GPa measured on a bell specimen.
- Therefore 11 GPa is not consistent with those bell-bronze references. It may be a decimal-place / unit provenance error, or a deliberate effective value, but the current documentation calls it a bell-bronze engineering reference without explaining the factor-of-ten reduction.

First-order sensitivity: for fixed density, geometry, Poisson ratio and boundary conditions, linear elastic eigenfrequencies approximately obey f proportional to sqrt(E). Replacing 11 GPa by 87–117 GPa would nominally multiply frequencies by about 2.81–3.26. This is a scaling estimate, not a re-run or a substitute for calibration.

The same modulus is also passed into the spherical Hertz effective-modulus calculation, so the value affects both structural stiffness and contact stiffness / contact duration / energy transfer. A change is therefore not an isolated frequency correction.

**Recommendation:** do not silently change E. Trace the origin of 11,000 MPa and compare it with the material intended by the user. If it is a typo, create a new explicitly versioned preset and re-evaluate optimized geometries. Keep the legacy preset available for reproducibility. Calibrate E from a known bell or coupon if possible.

### B. High — physical suspension/support boundary is absent

Source: `src/fem/cylindrical_modal_evaluator.cpp`, `src/fem/cylindrical_global_modes.cpp`.

The structural solve applies the cylindrical-axis regularity transform. It does not impose a crown clamp, elastic suspension, yoke coupling, or measured support impedance. The solver filters near-zero eigenvalues; this is not equivalent to modeling the actual hanging condition.

For many bell modes, the crown may move little and support sensitivity may be modest, but that must not be assumed for every low mode. A support model can shift modes and alter modal mass/shape near the crown.

**Recommendation:** treat the current structural modes as free-body shell modes with axis regularity, not as a fully supported real installation. Add a minimal support-stiffness/spring boundary model only if measured/reference data show it is needed; avoid inventing a rigid clamp by default.

### C. High — continuum model is linear, isotropic, homogeneous and small-strain

Source: `src/math/cylindrical_strain.cpp`, `src/fem/cylindrical_q4_element.cpp`.

The element uses 3D isotropic linear elasticity and small strain. It is a reasonable first model for low-amplitude elastic vibration of a homogeneous bell wall, but it omits:

- spatial variation of alloy properties, casting porosity, inclusions and local defects;
- residual stress and material anisotropy;
- nonlinear material response / local yielding during impact;
- geometric nonlinearity.

For ordinary ringing after a moderate strike, linear vibration can be a sound approximation. The local contact zone is a different regime: the global linear modal model cannot predict local stress, plasticity or detailed contact compliance.

**Recommendation:** retain linear elasticity for the global ringing response, but label contact compliance and high-frequency local response as reduced-order approximations.

### D. High — thin-wall Q4 displacement interpolation may be the limiting structural approximation

Source: `src/fem/cylindrical_q4_element.cpp`, Stage38/39 audit records.

The model is a meridional bilinear Q4 continuum mesh with three displacement components and Fourier angular basis. It is not a shell element formulation. The default thickness discretization remains one layer. Additional layers are supported, but the Stage38 convergence result for one geometry (up to six layers) only establishes numerical stabilization for that selected setup; it does not rule out shear locking, profile-direction error, or wrong bending stiffness.

A linear-displacement solid element can be too stiff in thin bending-dominated regimes unless adequately resolved through thickness and along the meridian. Merely adding eigenpairs cannot repair this.

**Recommendation:** do not globally refine the production mesh or raise modal caps yet. Keep the current mesh as a computational baseline. If a targeted physical comparison confirms bending stiffness bias, compare against a shell / assumed-strain formulation or an independent 3D reference on one representative bell.

### E. High — impact model compresses distributed contact into a scalar Hertz interaction

Source: `src/excitation/hertz_contact.hpp`, `src/excitation/hammer_contact.cpp`, `src/commands/synthesize_contact.cpp`.

The contact force is F = k delta^(3/2), with a spherical effective radius and effective elastic modulus. It is applied to modal coordinates through each mode's displacement at the strike location / finite-patch coupling. This is a useful reduced-order impact model, but it assumes a Hertz-like local elastic contact and a prescribed effective tip radius.

It does not resolve the true clapper/hammer face, local bell curvature over the contact patch, local compliance of the clapper body, plasticity, friction, or impact loss. The modal basis is truncated, so unresolved local deformation is absent. The current RK4 integration reports energy drift, but a small drift only proves numerical energy consistency for this reduced model; it does not validate the contact physics.

**Recommendation:** regard transferred-energy fractions and individual modal amplitudes as scenario-dependent estimates until tip geometry, effective radius, contact stiffness and strike location are calibrated against hardware or measured force/velocity data.

### F. High — damping and acoustic radiation are not energetically coupled

Source: `src/excitation/modal_decay.cpp`, `src/commands/synthesize_contact.cpp`, `src/acoustics/directional_radiation.cpp`, `research/BELL_BRONZE_MODAL_DAMPING.md`.

The impact integration is conservative apart from energy exchanged between striker and represented bell modes. The selected decay is applied after separation. Fixed-T60 damping is a convenient envelope; structural-loss damping is material-only. Neither represents the full mode-dependent decay of a bell in air and under suspension.

The acoustic stage computes a directional far-field pressure proxy from surface-normal modal acceleration. It does not integrate total radiated acoustic power over the sphere and convert it into modal radiation damping. There is no two-way fluid-structure coupling or acoustic added mass.

**Recommendation:** do not interpret the WAV amplitude as SPL or the decay as measured bell decay. If decay accuracy becomes important, derive mode-dependent radiation damping from radiated power and modal energy, then calibrate against recordings. A single listener-direction pressure value must not be used as a damping coefficient.

### G. Medium — fixed Fourier truncation and axisymmetric geometry limit the represented physics

Source: `src/commands/synthesize_contact.cpp`, `src/fem/cylindrical_q4_element.cpp`.

The structural model uses an axisymmetric meridional geometry with a finite Fourier harmonic set (default synthesis path includes harmonics 0 through 3). The elliptical case is handled through a coordinate warp, not a general measured 3D geometry. This can represent selected non-axisymmetric modal families, but not arbitrary casting asymmetry, lugs/crown details, local thickness variation around azimuth, or high-order asymmetry beyond the retained harmonics.

**Recommendation:** keep the reduced Fourier model for the round-bell family. Do not describe it as a complete 3D model of a real asymmetric casting.

### H. Medium — high precision controls describe numerical solver behavior, not physical accuracy

The eigensolver residual tolerance, frequency convergence percentages, RK4 energy drift and shape-correlation thresholds quantify different numerical properties. None directly bounds error against a real bell. In particular:

- a small eigenpair residual means the discrete matrix eigenproblem was solved accurately;
- mesh convergence means the selected discretized formulation stabilizes under that refinement;
- energy conservation means the chosen reduced impact equations were integrated consistently;
- modal subspace similarity means the compared computed subspaces align.

None of these alone validates material data, support, contact law, damping, or sound radiation.

**Recommendation:** report numerical indicators with sensible significant digits, but report physical predictions as approximate ranges / calibrated quantities. Do not spend resources driving eigensolver tolerance far below the uncertainty in E, support and contact parameters.

## Error budget — current qualitative ranking

| Source | Likely importance | Present status |
|---|---|---|
| Default Young's modulus provenance | Very high | Suspicious factor-of-ten discrepancy; unresolved |
| Support / suspension boundary | High for some low modes | Not modeled |
| Geometry and wall-thickness accuracy | High | Profile validation exists; no as-built scan calibration |
| Thin-wall Q4 bending behavior | High / mode-dependent | Partially investigated; not physically benchmarked |
| Contact stiffness and effective tip geometry | High for amplitudes / transfer | Assumed, not measured |
| Modal truncation and harmonic truncation | High for impact spectrum | Incomplete coverage in many runs |
| Material + acoustic damping | High for decay | Material-only / fixed-T60 approximation; no coupled radiation loss |
| Air loading / added mass | Mode-dependent | Not modeled |
| Eigensolver tolerance | Usually lower than above once converged | Numerically controlled |

No defensible single total percentage error can be assigned from current evidence. The often-mentioned “greater than 10%” should be treated as an engineering warning, not a measured global error bound. Some outputs may be better; others (especially absolute frequencies if E=11 GPa is unintended, and amplitudes/decay without calibration) may be much worse.

## Practical decisions

1. Do not increase mesh density or modal count as a general response to poor sound.
2. Do not tune high-mode amplitudes until material modulus and impact assumptions are resolved.
3. Preserve the current preset and optimized profiles for reproducibility; do not overwrite historical data.
4. First resolve the provenance of E=11 GPa. This has the largest clear, quantified potential impact.
5. Then decide whether the real bell support should be represented.
6. Keep the structural FEM as a low-/mid-frequency modal model; treat the contact and acoustic layers as approximate until calibrated.
7. When comparing to recordings, compare frequency ratios, relative partial envelopes and decay by mode before comparing absolute amplitude.

## External material references reviewed

- Debut et al., “The sound of bronze: Virtual resurrection of a broken medieval bell” (2015): bell-bronze effective Young's modulus estimate 86.74 GPa; alpha phase estimate 113.2 GPa; density estimate 8.66 g/cm³. Search result/source: `https://www.fct.unl.pt/sites/default/files/documentos/noticias/Debut%20et%20al%20%282015%29%20JCH%20-%20the%20sound%20of%20bronze.pdf`.
- “Quality Assessment of a Manufactured Bell Using a 3D Scanning Process” (Sensors, 2020): CuSn20 density 8640 kg/m³, E=117 GPa, nu=0.34. `https://pmc.ncbi.nlm.nih.gov/articles/PMC7764211/`.
- Bell specimen mechanical properties report: E=98.6 ± 0.72 GPa and density about 8.4 kg/dm³. `https://campaners.com/pdf/pdf2647.pdf`.

## Work deliberately not performed

- No production parameter or equation was changed.
- No full test suite or broad mesh sweep was run.
- No claim of measured accuracy, audible improvement, or validated SPL is made.
- No default modulus correction was made because the provenance of the existing 11 GPa value and the degree to which optimized geometries compensate for it are unknown.
