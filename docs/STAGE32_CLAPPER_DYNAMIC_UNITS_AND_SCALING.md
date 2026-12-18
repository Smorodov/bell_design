# Stage 32 — Clapper dynamics: SI units and similarity scaling

## Scope

This stage documents and regression-tests the existing clapper scaling contract. It does not recalibrate the demonstrator reference clapper, alter the contact law, or claim measured acoustic accuracy.

## Unit contract

`ClapperScalingParams`, `ClapperDynamicsConfig`, and `ClapperScalingResult` use SI units: lengths in metres, mass in kilograms, pivot inertia in kg·m², time in seconds, angular velocity in rad/s, elastic moduli in pascals, and angles in radians. Bell material Young's modulus remains stored in MPa in `BellMaterial` and is converted through the shared `Units::megapascals_to_pascals()` helper before Hertz contact calculations.

The Hertz coefficient is not a linear spring stiffness. For spherical elastic contact, `F = k * delta^(3/2)`, so `k` has units N/m^(3/2). The implementation computes `k = (4/3) * E_eff * sqrt(R)`, which has precisely those units when `E_eff` is in Pa and `R` in metres. The associated stored elastic energy is `(2/5) * k * delta^(5/2)`.

## Similarity laws

For geometric scale `s = H/H_ref`, the current demonstrator model applies:

- lengths and tip radius: `s`;
- clapper mass: `s^3`;
- pivot moment of inertia: `s^5`;
- gravity-driven initial angular velocity: `s^(-1/2)`;
- integration step and maximum duration: `s^(1/2)`;
- Hertz coefficient, through `sqrt(R)`: `s^(1/2)`;
- initial pendulum energy: `s^4`.

The scale-energy audit checks contact/release, energy closure, transfer-fraction similarity, and the `s^4` initial-energy law at scales 0.2, 0.5, 1, and 2. The scaling contract independently checks the dimensional Hertz expression and the time-resolution scaling.

## Interpretation and limitations

The reference values in `ClapperScalingParams` are illustrative, not measured/calibrated. Similarity laws preserve a dimensionally consistent family; they do not prove that a real bell's clapper is geometrically similar across all sizes. In particular, real installations may use different clapper mass ratios, pivot positions, tip materials, and impact geometry. These require measured or specified design inputs.

No changes were made to the equations of motion, Hertz contact force, modal coupling, optimizer objective, or material presets. A full audit of hammer/contact parameters and real-world energy transfer remains separate work.
