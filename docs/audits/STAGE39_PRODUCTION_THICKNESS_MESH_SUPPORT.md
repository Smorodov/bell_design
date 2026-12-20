# Stage39 — production through-thickness mesh support

## Purpose

Stage38 showed that the first ten modes on its diagnostic bell geometry changed only slightly between five and six Q4 layers. It did not establish general mesh independence. Stage39 therefore adds a safe production path for choosing the number of meridional Q4 layers without changing the default of existing runs.

## Mesh layout

`BellMeshConfig::thicknessLayers` controls the number of Q4 elements between the existing outer and inner profile stations. The generator creates `thicknessLayers + 1` rows by linear interpolation between corresponding profile points. The outer and inner geometry profiles remain unchanged.

`BellMeshData::outer_boundary_node_indices` and `inner_boundary_node_indices` are zero-based positions in `nodes`. They identify the physical boundary rows explicitly. This removes the old implicit assumption that the inner boundary always begins at `outer_profile.size()`.

## Consumers updated

- `InternalModalSolver`: outer modal traces and axisymmetric acoustic surface integrals use the explicit outer boundary map.
- `evaluate_cylindrical_bell_modes`: Fourier modal traces for both physical surfaces use the explicit maps.
- `synth-contact` and `synth-clapper`: `--thickness-layers N` configures both the geometry mesh and the cylindrical vector-FEM mesh consistently. Accepted CLI range is 1–16.
- Legacy manually assembled meshes with no maps retain the historical two-row interpretation as a compatibility fallback.

## Compatibility and limits

The default remains one layer. This is deliberate: Stage38 examined one geometry at a fixed profile resolution, and its result cannot justify silently changing every optimizer run. Multilayer Q4 displacement elements also do not, by themselves, prove that shear locking is absent; shell/assumed-strain formulations remain candidates if independent validation shows a persistent bias.

## Validation performed

The focused Release build completed for `inner_surface_modal_export_contract`, `thickness_mesh_convergence`, `cylindrical_internal_solver_compare`, and `inner_normal_offset_contract`.

Selected CTest results:

- `inner_normal_offset_contract` — passed
- `thickness_mesh_convergence` — passed
- `cylindrical_internal_solver_compare` — passed
- `inner_surface_modal_export_contract` — passed with a three-layer production mesh and explicit inner/outer modal trace checks

All four selected tests passed. This is not a full CTest run, and no Windows/MSYS2 run was performed in this stage.

## Remaining validation before changing the default

1. Run the same production geometry at multiple profile resolutions and through-thickness layer counts; track mode families/subspaces rather than sorted indices alone.
2. Generate an independent 3D CalculiX C3D8 reference with multiple elements through the wall and matched material/geometry/boundary conditions.
3. Compare the first relevant mode families, modal masses, and boundary traces before enabling multilayer meshes by default in optimizer workflows.
