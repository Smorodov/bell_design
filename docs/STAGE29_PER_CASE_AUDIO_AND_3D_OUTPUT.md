# Stage 29 — per-case audio and 3D model output

## Decision

Every profile/frequency case owns one result directory. Generated audio and the 3D model are sibling outputs of the same optimized geometry:

```text
runs/
  orthodox_880Hz/
    evolution.json
    targets.json
    best_geometry.json
    audio/
      orthodox_880Hz_modal.wav
      orthodox_880Hz_contact.wav
    model/
      orthodox_880Hz.wrl
```

The same convention applies to Western cases and other supported target frequencies.

## Geometry source contract

The launcher runs optimization in the case directory. Once optimization has produced `best_geometry.json`, it passes that exact file to both audio synthesis commands and to `export-wrl`:

```text
bell export-wrl best_geometry.json --output model/orthodox_880Hz.wrl
```

The per-case export must not use the generic starter file `bells/best_geometry.json`, a geometry from another profile, or a previous run. This guarantees that the 3D model represents the geometry associated with the audio in the same case directory.

## Failure behavior

The launcher checks that the optimized geometry exists before generating outputs. It then checks that the modal WAV and WRL file were created. A failed model export stops the case rather than reporting a complete run with missing 3D output. Localized contact synthesis remains a separate, more expensive step and retains its existing error behavior.

## Scope

This stage changes output organization and the demo launcher only. It does not change the optimizer, geometry representation, target profiles, acoustic solver, or VRML mesh generation. The generic `export_model.cmd` remains available for manual one-off exports; the profile/frequency launchers use the case-local optimized geometry explicitly.

## Validation

- `bell` Release build: passed.
- VRML export smoke test from the generic starter geometry: passed; 65,408 polygons, 65,282 vertices.
- `vrml_export_contract`: passed.
- Full optimization for Orthodox 880 Hz and full Windows batch execution were not run as part of this stage. The source path used by the launcher is verified statically: `best_geometry.json` in the active case directory is the input to `export-wrl`.
