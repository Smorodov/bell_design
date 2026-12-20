# Stage40 — FEM rotation-axis and element-orientation audit

## Result

The production FEM meridional model revolves around the **global Z axis**. `Node.r` is the nonnegative distance from that axis and `Node.z` is the axial coordinate. The cylindrical strain operator uses `(r, phi, z)`, the volume integration includes the cylindrical Jacobian factor `r`, and the axis regularity constraints are applied at `r = 0`. The VRML surface exporter uses `x = r cos(phi)`, `y = r sin(phi)`, `z = z`, independently confirming the same axis convention.

The generated meridional profile starts at the crown on `r=0` and progresses toward the mouth with increasing `z`. The Q4 connectivity is ordered `{inner_i, outer_i, outer_(i+1), inner_(i+1)}`. The cylindrical element assembler rejects nonpositive Jacobians, so a reversed element orientation is not silently accepted.

## Executed invariant test

Added `fem_rotation_axis_contract`, which builds the production geometry with six thickness layers and checks:

- crown nodes of both wall boundaries lie on `r=0`;
- all generated radii are finite and nonnegative;
- each Q4 element has positive Jacobian at all four 2x2 Gauss points;
- revolution about Z preserves the axial coordinate and the radial distance in the XY plane.

Observed result:

- PASS;
- axis = Z; radial coordinate = r;
- 6 thickness layers; 180 Q4 elements;
- minimum sampled Gauss-point Jacobian determinant = `6.34939e-06` (SI meridional coordinates);
- axial range = `0 .. 0.704943 m`;
- maximum radius = `0.355976 m`.

## Interpretation and limits

No wrong-axis or reversed-element-orientation defect was found in the inspected production FEM path. Therefore, the specific hypothesis that the current mesh is being revolved around the wrong global axis is not supported by the code and this test.

This does **not** prove that the bell's modal spectrum is physically accurate. Thin-wall Q4 interpolation, through-thickness locking, geometry/profile resolution, boundary conditions, mode-family selection, and excitation/radiation modelling remain separate possible causes of a gong-like sound. The Stage40 test checks coordinate conventions and local element orientation, not full 3D modal equivalence.

No production coordinate convention or solver behaviour was changed in this stage; only a regression test and this audit report were added.
