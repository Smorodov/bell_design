# BellOptimizer 1.2.185 — Stage 23

## Added
- Standalone VRML 2.0 (`.wrl`) 3D bell-shell exporter: `bell export-wrl`.
- Circular and elliptical cross-section export using the geometry profile's ellipticity.
- Meter-based VRML coordinates, outside and inside walls, and a closed mouth rim.
- Automatic sampling reduction with a hard final polygon ceiling of 200,000.
- Topology checks for closed two-manifold edges, consistent face winding, finite vertices, and nonzero face areas.
- `BellGenerator::buildProfilesOnly()` for validated profile generation independent of acoustic FEM element-quality constraints.
- `vrml_export_contract` regression test.

## Preserved
- Acoustic solver, FEM discretization, optimizer objective and candidate selection, modal policies, and audio synthesis behavior are unchanged.

## Verification
- C++17 Release build: `bell_core`, `bell`, and `vrml_export_contract` succeeded.
- CTest: `vrml_export_contract` passed.
- CLI export from `bells/best_geometry.json`: 95,840 polygons with 300 profile samples and 160 radial segments.
- Automatic budget reduction: requested 500 profile samples and 256 radial segments under a 12,000 polygon ceiling produced 7,872 polygons.
- Exporter-internal checks passed for edge incidence, consistent winding, finite coordinates, and nonzero polygon areas.
- Full legacy test matrix and external VRML viewer were not run.
