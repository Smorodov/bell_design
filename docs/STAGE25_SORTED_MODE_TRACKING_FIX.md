# Stage 25 — sorted-index modal objective tracking correction

Date: 2026-12-17

## Problem found from the orthodox/880 Hz run log

The run declares its frequency anchor as `sorted mode 1` and the target profile schema uses `selector: "sorted_index"`. The objective reads target modes directly by their array indices.

However, `evaluateCandidate()` called `trackModalFamilies(modal_reference_, raw_data)`. That routine could reorder `raw_data.modes` by shape similarity. As a result, index 0/1/2/... could stop meaning ascending frequency rank even though the target profile still interpreted those indices as sorted ranks. This is a correctness bug, not merely a cosmetic warning: it can cause the optimizer to compare the target ratios against different modal frequencies.

The supplied log also shows repeated warnings for near-degenerate pairs, with minimum shape similarities commonly around 0.56–0.74. For such pairs individual eigenvectors can rotate within a nearly degenerate eigenspace, so a one-to-one shape assignment is not always physically well-defined.

## Changes

1. `frequency_profile` now runs modal-family tracking on a copy of the solver result. The tracked copy is diagnostic only; the original frequency-ranked `raw_data` remains untouched for the target objective and frequency scaling.
2. `trackModalFamilies()` now checks ambiguity before committing a permutation. If a near-degenerate pair has weak individual shape correspondence, the candidate remains in its original solver order.
3. The optimizer diagnostic explicitly says that sorted frequency order is retained for `sorted_index` targets.
4. Added a regression case for a near-degenerate pair whose individual shapes are rotated. The test requires an ambiguity report and verifies that the input order is unchanged.

## Validation

Passed:

- `modal_family_tracking`
- `meridian_endpoint_tangency_contract`
- `vrml_export_contract`
- `cylindrical_modal_family_tracking`
- Reduced orthodox/880 Hz optimization smoke run: population 8, generations 2; optimizer exited successfully and produced a best geometry.

Not run:

- Full orthodox/880 Hz production run (50 individuals × 50 generations).
- Full project test suite.
- Windows batch-script execution.

## Interpretation

This change restores the contract between `sorted_index` targets and the frequency-sorted modal array. Modal-family tracking remains available as a diagnostic for crossings and near-degenerate families, but it no longer silently changes target semantics.

It does not claim to solve every modal continuation problem. If future target profiles need to follow physical modal families across crossings rather than sorted frequency ranks, that should be an explicit target selector/schema and objective mode, with pair/subspace continuation handled as a separate objective contract.
