# Apoferritin transfer study

The training cohort is defined in [the source manifest](apoferritin_training_manifest.json). The [experimental-group audit](apoferritin_experimental_group_audit.json) records acquisition relationships. All sources have biological family `apoferritin`. For internal validation, set the existing dataset manifest's `validation_group` to the audited experimental parent. The existing grouping routine also joins equal Map families and individual Model or Map fingerprints. Grouped folds keep all linked sources together.

The study uses the selected non-H Output inventory and the strict real-map resolution interval (0 < d < 2.0) Å. Audit the deposited FSC 0.143 value for each pair before evaluation. Synthetic datasets keep their own simulation contracts. Production fitting and qualification operate through the existing workflow.

## Local execution

Use the repository's Release developer tools. Run fitting and evaluation sequentially, with at most four workers and single-threaded numerical libraries. For a new persisted original, use the production command wrapper below. The clean replay uses the supplied Model unchanged.

```sh
export OMP_THREAD_LIMIT=4 OMP_NUM_THREADS=1 OMP_MAX_ACTIVE_LEVELS=1 OMP_DYNAMIC=FALSE
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
build/release/bin/classification_geometry_replay \
  "$model" "$map" "$chains" "$database" "$key" "$unused_cif" 0 20261201 "$source_index" 4 0
```

Save a local JSON object keyed by PDB ID. Each value has `database` and `model_key`. Point reused entries to their original read-only database and verify both fingerprints, selected chains, fitting contract and certified population. Store large Maps, SQLite files and per-atom outputs in the ignored local directory.

```sh
out=local/classification-apoferritin-transfer
python3 resources/tools/developer/classification_apoferritin_cohort.py \
  "$data_directory" "$local_database_mapping" "$out/source-audit"
build/release/bin/classification_signal_representation \
  "$out/source-audit/classification_dataset_manifest.json" "$out/apoferritin-grouped-validation" \
  4 "$(git rev-parse HEAD)" --apoferritin-baseline "$out/source-audit/apoferritin_training_manifest.json"
```

The source audit verifies on-disk inputs against the persisted snapshot, including production normalization, selected chains and Joint contracts. The evaluator selects by experimental-group-average end-to-end balanced accuracy. The fold and class-support files show group membership and CNO／CNOS availability. Count in-scope targets with qualification failures in the denominator. A group with zero qualified rows remains in the outer evaluation.
