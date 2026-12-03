# Replaying the JCE-prioritized fixed study

The baseline closure and the selection are committed evidence. The v2 freeze binds both and records each fitted state. The acceptance tool verifies committed freeze bytes and reconstructs the exact ranking from the original confusion counts. The larger prediction, candidate, feature and SQLite inputs remain in the historical and current local study directories. Their identities are recorded in the manifests.

Run from the existing repository root. Keep all jobs serial across replay commands and cap each run at four workers.

```bash
export OMP_THREAD_LIMIT=4 OMP_NUM_THREADS=1 OMP_MAX_ACTIVE_LEVELS=1 OMP_DYNAMIC=FALSE
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
study=local/classification-fixed-unsharpened
out=local/classification-jce-priority/replay
prior=docs/developer/classification-fixed-unsharpened
docs=docs/developer/classification-jce-priority
developer=resources/tools/developer
exe=build/release/bin/classification_signal_representation
dataset="$prior/fixed_unsharpened_dataset_manifest.json"
inventory="$study/source-registry/fixed_unsharpened_target_inventory.csv"
features="$study/joint-evidence"
joint="$features/fixed_unsharpened_joint_inventory.json"
baseline="$prior/fixed_unsharpened_baseline_policy_manifest.json"
historical=apoferritin_identifiability_frozen_policy_manifest.json
original="$study/baseline-screening/fixed_baseline_query_predictions.jsonl"
revision=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["revision"])' "$baseline")
closure="$docs/jce_priority_baseline_manifest.json"
selection="$docs/fixed_jce_priority_selection.json"
manifest="$docs/fixed_unsharpened_frozen_policy_v2_manifest.json"

for jobs in 1 2 4; do
    replay="$out/workers-$jobs"
    "$exe" "$dataset" "$replay/baseline" "$jobs" "$revision" \
        --fixed-baseline-candidates "$features" "$historical" "$baseline"
    "$exe" "$dataset" "$replay/folds" "$jobs" "$revision" \
        --fixed-folds "$features" "$historical" "$baseline"
    predictions="$replay/baseline/fixed_baseline_query_predictions.jsonl"
    cmp "$predictions" "$original"
    cmp "$replay/baseline/fixed_baseline_geometry_candidates.jsonl" \
        "$out/workers-1/baseline/fixed_baseline_geometry_candidates.jsonl"
    cmp "$replay/folds/apoferritin_reconstruction_predictions.jsonl" \
        "$study/reconstruction-validation/apoferritin_reconstruction_predictions.jsonl"
    cmp "$replay/folds/apoferritin_reconstruction_fold_manifest.json" \
        "$prior/apoferritin_reconstruction_fold_manifest.json"
    cmp "$replay/folds/apoferritin_reconstruction_fitted_states.jsonl" \
        "$out/workers-1/folds/apoferritin_reconstruction_fitted_states.jsonl"
    python3 "$developer/classification_fixed_jce_acceptance.py" "$dataset" "$inventory" \
        "$joint" "$baseline" "$predictions" "$closure" "$selection" "$manifest" "$replay/acceptance"
    cmp "$docs/fixed_jce_priority_acceptance_gate.json" "$replay/acceptance/fixed_jce_priority_acceptance_gate.json"
done

python3 "$developer/classification_fixed_evidence.py" \
    "$dataset" "$inventory" "$joint" "$baseline" "$original" "$out/evidence"
python3 "$developer/classification_fixed_selection.py" \
    "$dataset" "$inventory" "$joint" "$baseline" "$original" "$closure" "$out/selection"
cmp "$selection" "$out/selection/fixed_jce_priority_selection.json"

python3 "$developer/classification_fixed_jce_final.py" verify \
    "$dataset" "$inventory" "$joint" "$baseline" "$original" "$closure" "$selection" "$manifest"
```

`--fixed-baseline-candidates` adds a JSONL sidecar. For each task, policy B4/B5, source and serial, the sidecar records the canonical qualified Geometry candidate identities and squared distances before reranking, together with the candidate failure state. The first k eligible neighbors are the matched Geometry vote input. Legacy prediction JSONL retains its original format and bytes. Timing files are execution metadata.

Use `--fixed-targets` and `--fixed-evidence JOINT_PLAN` for input verification against the locked source bytes and qualified Joint snapshots. Compare feature rows and statistics byte for byte. In the regenerated Joint inventory, `qualification_seconds` and `total_seconds` measure the new execution. Selection and acceptance use the original inventory whose digest was bound before the historical baseline replay. [Historical data contracts](../classification-fixed-unsharpened/) · [Research report](../../../classification_jce_priority_report.md)
