# Geometry and signal reliability research

The tools write research artifacts under `local/classification-geometry-reliability`. The surrounding historical directories are inputs. Use the existing `develop` checkout and write artifacts to a fresh study directory for unrelated runs.

## Pinned and paired real-data runs

1. Recreate the eight-source clean audit with `classification_apoferritin_cohort.py`. Use the existing database mapping and original deposited Models and volumes.
2. Run `classification_geometry_baseline.py DATA_DIRECTORY RESEARCH_BASELINE` with that audit in `RESEARCH_BASELINE/apoferritin`. It also reads the starting Git inventory and pinned historical artifacts.
3. Run `classification_geometry_stress.py GEOMETRY_REPLAY DATA_DIRECTORY RESEARCH_BASELINE GEOMETRY_OUTPUT REVISION --jobs 4`. Its ordered plan starts at 0.025 Å, seed 20261201, followed by 0.05 and 0.10 Å. `--conditions 3` limits the sweep to this first seed. A replay can be reused only when its fixed-Map, perturbed Model, selected targets and known Joint identity reconcile.
4. Evaluate each completed cohort with the existing `classification_signal_representation TRAINING_DATASET RESULT_DIRECTORY JOBS REVISION --apoferritin-multiscale-stress TRAINING_AUDIT FROZEN_V3 REPLAY_COHORT`.
5. Run `classification_geometry_stress_summary.py GEOMETRY_OUTPUT RESEARCH_BASELINE`. It computes supported-class end-to-end BA and paired accuracy, including target rows with unavailable predictions.

The historical integration policy reranks its fixed Geometry candidate set after checking that the entire set has the needed signal fields. A missing training source can therefore affect the prediction coverage of other groups. The parallel matched-training contrast rebuilds both the Geometry model and the candidate set on the exact signal-eligible training identities. Both comparisons use the original feature definitions and the original deterministic KNN tie rules. The same fixed-Map and target accounting applies when a perturbed Model is verified but has no usable Joint snapshot.

Every workload uses at most four workers. Explicit jobs values should remain free to exercise the requested number of workers. Use one active OpenMP nesting level and cap BLAS and Accelerate to one thread.

```sh
export OMP_THREAD_LIMIT=4 OMP_NUM_THREADS=1 OMP_MAX_ACTIVE_LEVELS=1 OMP_DYNAMIC=FALSE
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
```

## Matched-fit fixture

Run `classification_signal_study OUTPUT JOBS REVISION --matched-fit` in a fresh output directory. The generator writes its protocol before fitting. Then run `classification_signal_representation OUTPUT RESULT_DIRECTORY JOBS REVISION --matched-fit-classification` and `classification_matched_fit_summary.py OUTPUT RESULT_DIRECTORY`. The physical-pair table verifies nonlinear response and parameter differences directly on the paired original solver support. The reference-floor sensitivity uses the frozen protocol's scales and the existing S1 machinery.

## Reliability and frozen transfer

Use `--geometry-reliability-apoferritin AUDIT FROZEN_V3` for the eight-source clean queries or `--geometry-reliability-simulation` for M1 and matched-fit queries. Run `classification_geometry_reliability.py OUTPUT PREDICTIONS...` to verify full-population BA attribution across the five fixed bins and the geometry-unavailable bin.

The external source lock pins the public Model and primary Map fingerprints before predictions. The freeze runner saves both the all-eight clean matrix and the matched four-parent GS-D1 and GS-D2 matrices at 0.025 and 0.05 Å. `--apoferritin-external` evaluates the clean matrix. `--geometry-reliability-gs-d1` and `--geometry-reliability-gs-d2` require the frozen replay cohort as the final argument. `--geometry-reliability-clean-reference` applies the matched clean training population for the compensation reference. Retain the previous v1/v2/v3 manifests for exact historical replay.

For V4, stage the files from the committed source lock and use a separate qualification directory for clean, 0.025 Å, and 0.05 Å. Run the same qualification command for each condition using the committed source lock as the inventory and an empty JSON object as the existing-runs index. Use the default seed 20261201.

```sh
python3 resources/tools/developer/classification_apoferritin_external.py \
  GEOMETRY_REPLAY DEPOSITION_DIRECTORY V4_SOURCE_LOCK EMPTY_RUN_INDEX OUTPUT \
  --jobs 4 --coordinate-sigma SIGMA
```

Pass the resulting dataset manifest and external validation ledger to the frozen runner. Use the matching development replay cohort in each GS-D1 and GS-D2 invocation. Run `classification_geometry_external.py summary RESULT_DIRECTORY FROZEN_POLICY v4 DESIGN --sigma SIGMA` for source, family, element, and reliability results. Then run `classification_geometry_external.py compare CLEAN_REFERENCE_DIRECTORY STRESS_DIRECTORY STRESS_DIRECTORY/frozen_signal_compensation.csv` for matched-query actual gains and compensation, including unavailable signals in the end-to-end denominator. `classification_geometry_external.py known-stress` prepares the separate previously evaluated fixed-map transfers.
