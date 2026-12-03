# Missingness, fallback and physical signal research

Use the existing `develop` worktree. Read the pinned predecessor inputs from `local/classification-geometry-reliability`. Write fresh results to `local/classification-missingness-physical`. Dataset manifests retain absolute paths to the original Maps, Models and SQLite snapshots. The repository tracks the small protocols and the hash inventory separately from those inputs.

Set one active OpenMP nesting level and one thread per BLAS or Accelerate numerical pool. Run each workload to completion before starting the next. The developer runners take a worker count between one and four.

```sh
export OMP_THREAD_LIMIT=4 OMP_NUM_THREADS=1 OMP_MAX_ACTIVE_LEVELS=1 OMP_DYNAMIC=FALSE
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cmake --build build/release --parallel 4
ctest --test-dir build/release -j 1 --output-on-failure
```

## Development evidence

1. Replay the historical `--apoferritin-multiscale-stress` runner. Compare the atom-level prediction CSV and preprocessing JSONL with the predecessor files before changing research policies. Pass those replay files to `classification_paired_evidence.py OUTPUT PREDICTIONS...`. The paired compensation file keeps the previous same-condition subtraction beside the estimate recomputed on atom identities qualified in both conditions.
2. Replace only the runner mode with `--missingness-stress` for the seven archived conditions. For controlled masks use `--missingness-controlled` with the clean TD0 dataset, audit ledger and historical V3 policy. Use the fixed seeds and mask rates in `missingness_policy_manifest.json`.
3. Pass `missingness_query_predictions.csv` to `classification_missingness_summary.py OUTPUT PREDICTIONS...`. Retain the companion mask, support and timing files. CM0 verifies agreement in the labels and raw votes of all three integrated policies.
4. Pass the same input files to `classification_geometry_fallback.py OUTPUT PREDICTIONS...`. The branch in each output row identifies the source of the final prediction. The attribution table uses the full supported-class denominator for each parent.

## Physical signal

Run the neutral generating model through the same blinded JCE workflow, then classify the saved qualified results. Use a fresh fit directory to avoid mixing databases. PR0 has one identical generated Map per parent across its four label permutations.

```sh
classification_signal_study FIT_DIRECTORY 4 REVISION --physical-elemental
classification_signal_representation FIT_DIRECTORY RESULT_DIRECTORY 4 REVISION --physical-elemental-classification
python3 resources/tools/developer/classification_physical_summary.py FIT_DIRECTORY RESULT_DIRECTORY SUMMARY_DIRECTORY
```

The two distances relative to the true response are norm ratios. The residual norm and the fitted norm need not sum to the true norm. Oracle and estimated peeling use the same available original-grid rows. Oracle removes the known generating contribution of every neighbour from the stored observations.

## Freeze and fixed inference

With the clean TD0 training dataset, run `--missingness-freeze TD0_AUDIT HISTORICAL_FREEZE GS_025_COHORT GS_05_COHORT`. The manifest saves the actual training identities as inclusive serial ranges, the class priors, and the exact fitted preprocessing values for clean, GS-D1 and GS-D2. A frozen inference run verifies these values before loading query data.

Use `--missingness-external TD0_AUDIT HISTORICAL_FREEZE NEW_FREEZE EXTERNAL_DATA EXTERNAL_AUDIT DESIGN [REPLAY_COHORT]` for known diagnostic replays. `DESIGN` is `clean`, `clean-reference`, `GS-D1` or `GS-D2`. The two stress designs use the matching frozen development replay. The clean reference uses the representative clean training population to match GS-D1. For V5 append its source lock after the replay cohort argument. Pass `none` in that position for clean V5 inference.

Run `classification_geometry_fallback.py` on the resulting atom-level prediction files, then `classification_missingness_external_summary.py summary FALLBACK_DIRECTORY SUMMARY_DIRECTORY`. The `compare-legacy` subcommand checks V4 query identities and predictions against the historical frozen replay files.
