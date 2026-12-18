# Stage 23 — VRML 2.0 3D model generator

## Purpose and scope

Stage 23 adds a standalone export path from a geometry JSON profile to a VRML 2.0 (`.wrl`) closed bell-shell model. It reuses the existing `BellGenerator` meridional geometry, but builds its own visualization surface mesh. It does not modify the acoustic objective, optimizer candidate selection, FEM formulation, modal truncation, or synthesis behavior.

The exporter supports circular profiles (`ellipticity = 1`) and elliptical cross-sections (`0.70 <= ellipticity < 1`). The ellipse is applied as `y = q * r * sin(theta)`, while `x = r * cos(theta)`. Source geometry dimensions are millimeters; exported coordinates are meters.

## Command

```text
bell export-wrl [geometry.json] [--output bell.wrl] [--max-polygons 200000]
                [--profile-samples 256] [--radial-segments 128]
```

Example from the project root:

```text
bell export-wrl bells/best_geometry.json --output bell.wrl --max-polygons 200000
```

`--profile-samples` controls meridional profile resolution; `--radial-segments` controls angular resolution. If their product would exceed the requested polygon budget, the exporter reduces the sampling dimensions deterministically. The accepted polygon budget is 120–200,000. The default is 200,000.

The exported shell contains the outside wall, inside wall, and a closed mouth rim. Axis endpoints are represented by single vertices rather than zero-radius rings, preventing degenerate fan faces. Before writing, the exporter checks finite coordinates, nonzero face areas, exactly two incident faces per edge, and opposite edge directions across adjacent faces. VRML `IndexedFaceSet` uses quads where possible and triangles at the two axis tips.

## Geometry API separation

`BellGenerator::buildProfilesOnly()` validates and builds the meridional outer/inner profiles without assembling the acoustic FEM mesh or applying its element-aspect-ratio limits. This separation is intentional: a dense display mesh is not an acoustic FEM mesh, and visual tessellation density must not be rejected merely because it is unsuitable for the existing FEM discretization.

## Limitations

- The WRL file is a visualization/reference surface, not a certified foundry, machining, or production-CAD solid.
- No clapper, mounting hardware, striker, or decorative details are generated.
- No external VRML viewer interoperability test is claimed in this stage; output is VRML 2.0 text and is checked internally for closed, consistently oriented two-manifold topology and polygon budget.
- The exporter does not alter or reinterpret the acoustic model.

## Verification

`vrml_export_contract` checks circular and elliptical geometry export, VRML header/index output, deterministic reporting, and automatic reduction under a smaller polygon budget. The command-line build and representative 200k/12k polygon-budget exports were also exercised during Stage 23.


## Windows command file

The project root contains `export_model.cmd`. Run it without arguments to export `bells/best_geometry.json` as `models/best_geometry.wrl`. If `build\bell.exe` is absent, the script invokes `build.cmd` first. Optional positional arguments: input geometry JSON, output WRL path, and polygon limit (maximum 200000). Example:

```bat
export_model.cmd bells\best_geometry.json models\western_440.wrl 200000
```


## Per-case model output (current workflow)

The six profile/frequency launchers export each model beside that case's generated audio. For example, `run_orthodox_880.cmd` writes the optimized geometry to `runs/orthodox_880Hz/best_geometry.json`, audio files to `runs/orthodox_880Hz/audio/`, and the model to `runs/orthodox_880Hz/model/orthodox_880Hz.wrl`. The export command receives that exact run-local optimized geometry file. It does not read `bells/best_geometry.json`. This keeps Western/Orthodox profiles and different target frequencies isolated and prevents a model from being accidentally generated from a stale generic geometry.
