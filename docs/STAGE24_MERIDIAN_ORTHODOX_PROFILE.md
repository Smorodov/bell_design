# Stage 24 — meridian and Orthodox profile correction

## Coordinate convention

The meridian is parameterized by radius `r`, with height `z(r)`. This is preferable to a direct `r(z)` spline for the two requested horizontal tangencies: at the crown axis and at the mouth lip, `dz/dr = 0`. The inverse radius function `r(z)` is obtained by a bracketed Newton solve. Its derivative is mathematically singular at those endpoints; the implementation uses a large finite cap for numerical integration and normal construction, while the spline itself retains exact zero endpoint slopes.

## Interpolation and mesh safety

The meridian uses a shape-preserving monotone cubic Hermite interpolant. It preserves the strictly increasing radius/height data and prevents cubic overshoot from folding the meridian. This matters because a global clamped cubic spline produced non-monotone profiles for some Orthodox seeds. The profile generator rejects non-monotone input and still checks the positive inner offset and self-intersection.

The WRL exporter continues to sample by meridional arc length, then revolves the outer and inner profiles. The polygon budget and closed two-manifold checks are unchanged. This is a surface-mesh quality gate, not a substitute for foundry or production-CAD validation.

## Orthodox silhouette prior

The Orthodox seed family now uses nine radial knots. The upper portion is initialized from a spherical-cap relationship with a nominal cap height of one quarter of the bell height. Below it, the seed transitions into a fuller body and an increasingly flared lower skirt. The last intervals explicitly strengthen the flare toward the mouth.

These seeds are a geometric starting prior, not a universal historical template. Real Russian/Orthodox bell profiles vary by founder, period, size, and regional practice. The profile can be optimized acoustically while the shape regularizer discourages loss of crown roll-off and lower flare.

## Objective function

The existing frequency-ratio, amplitude-ratio, and overall proportion errors remain. A small additional shape term penalizes a crown whose first radial increment is not stronger than the next increment, and a mouth whose final flare increment is not stronger than the preceding body increment. Endpoint tangency is enforced geometrically by the spline, not left to a soft cost penalty.

## Regression test

`meridian_endpoint_tangency_contract` verifies:
- all three Orthodox seed profiles can build a positive inner profile;
- the upper crown knot is consistent with the selected spherical-cap height;
- the lower skirt has a stronger final flare;
- top and mouth endpoint tangent angles are below 0.02 degrees under the numerical derivative cap.

The cap angle is a numerical representation of the singular inverse derivative; it should not be interpreted as a measured physical manufacturing tolerance.
