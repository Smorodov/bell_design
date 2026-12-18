# Stage28 — Versioned configuration contract

## Scope

This stage establishes one shared mechanism for validating the version marker
of project JSON configuration files. It does not merge unrelated payload schemas.

## Version policy

| Document family | Current version |
|---|---:|
| Acoustic target profiles | 2 |
| Evolution/optimization settings | 1 |
| Synthesis settings | 1 |

All bundled files in these families carry the appropriate integer version.
The common validator rejects absent, non-numeric, fractional, zero/negative,
and unsupported versions.

## Error handling

A missing `synthesis.json` retains the existing built-in defaults. If the file
is present but malformed or has an unsupported schema version, synthesis exits
with an error rather than silently ignoring the user's configuration.

## Units recorded in the project guide

Geometry dimensions are millimetres; normalized radii are dimensionless.
Target anchor frequencies and synthesis frequency limits are hertz. Synthesis
sample rate is samples/second and time parameters are seconds.

## Validation

`config_schema_contract` checks valid version 1 and rejects missing, fractional,
string, zero, unsupported, and non-object schema documents. Target-profile loader
contract tests continue to exercise target schema version 2.
