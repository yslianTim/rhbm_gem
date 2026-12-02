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

For the relative and bounded representation matrices, repeat the same command with `--apoferritin-relative` and `--apoferritin-bounded` and use distinct output folders. The controlled run accepts a saved simulation directory containing the existing SQLite, truth CSV, parameter recovery CSV and run-fingerprint JSONL. Use `--apoferritin-simulation [EXTRA_SIMULATIONS]` and separate 1-, 2-, and 4-worker runs for thread checks.

For S1, prepare one qualified fixed-Map replay per experimental parent with `sigma=0.025`, seed `20261201` and the original selected chains. Use `--apoferritin-scaling AUDITED_COHORT PERTURBATION_EVIDENCE`. Keep the strict version-one `classification_dataset_manifest.json` for shifted runs alongside the evidence. The evidence JSON carries a `perturbations` array of replay records with the persisted key, original Model fingerprint, seed, and sigma. The runner verifies the original Model and Map association and aligns accepted outputs by source and atom serial. The active training fold supplies the paired reference and fitted transformation.

Run `--apoferritin-freeze AUDITED_COHORT` with the training manifest and its own output directory. Save the resulting policy manifest on `develop` before running the external study. Retrieve the committed manifest with `git show` for prediction. The external runner accepts the same training input followed by `--apoferritin-external AUDITED_COHORT FROZEN_POLICY EXTERNAL_MANIFEST EXTERNAL_AUDIT`. The policy enforces the training manifest SHA, persisted Joint run identifiers and exact refitted standalone preprocessing state. External families use their own label-free Joint contributor medians.

Version two also checks every fitted block used for candidate generation or weighted distance. Geometry-only policies need only the geometry search state. To preserve the selected parameters of a version-one policy, run `--apoferritin-close-policy AUDITED_COHORT PREVIOUS_POLICY` into a separate output directory. This writes `apoferritin_block_preprocessing_policy.json` with the parent policy fingerprint. Both versions can be replayed.

Use `--apoferritin-same-k AUDITED_COHORT PREVIOUS_POLICY` to compare Y0, Y1, Y2, and Y5 at k=3, 15, and 51 with identity transformation and S0. The runner writes fold preprocessing, raw votes, half-count-smoothed truth scores, per-column squared distances, and neighbor source and group counts. Place the results in `evidence-closure/same-k`, then run `classification_element_evidence.py` with the evidence directory, training audit, locked historical source inventory, and historical audit. The evidence directory also needs the version-one policy as `previous-policy.json`, its version-two counterpart, and the version-one replay in `replay-previous-policy`.

Run `classification_element_audit.py PREVIOUS_OUTPUT NEW_OUTPUT` to summarize the saved predictions and create `homologous_site_mapping.csv`. Use the same training dataset input and a separate output directory for each development mode.

- `--apoferritin-neighbor-audit AUDITED_COHORT PREVIOUS_POLICY` saves true-class availability and per-class distances on group-held-out queries.
- `--apoferritin-balanced AUDITED_COHORT PREVIOUS_POLICY HOMOLOGOUS_SITES` evaluates prior correction, group-weighted voting, and three equal-size subsamples. The site exclusion preserves the original fitted preprocessing.
- `--apoferritin-observed AUDITED_COHORT PREVIOUS_POLICY` records paired original-grid observed and fitted fractions. Use `--observed-simulation` with a saved simulation directory in place of the training dataset manifest to compute the synthetic controls and oracle comparison.
- `--apoferritin-integrated AUDITED_COHORT PREVIOUS_POLICY` evaluates weighted and geometry-conditioned KNN against same-k geometry with the same voting prior.
- `--apoferritin-geometry-stress AUDITED_COHORT PREVIOUS_POLICY PERTURBATION_EVIDENCE` reads the pinned 0.025 Å real stress replays. Use `--observed-geometry-stress SHIFTED_SIMULATION` with the clean synthetic replay directory as its input to study the same fixed conditional policy under synthetic perturbations.

Freeze the version-three research policy with `--apoferritin-research-freeze AUDITED_COHORT V2_POLICY INTEGRATED_SELECTION BALANCED_RESULTS`. Pass the version-two block state, the D-APF `integrated_signal_selected_parameters.json`, and the D-APF `balanced_knn_group_results.csv`. Commit the manifest and the independent source inventory before the first version-three external prediction. Pass the committed manifest through `--apoferritin-external`. The separately frozen `--apoferritin-external-same-k` diagnostics are for the historical V1/V2 inventory.

The retrospective `--apoferritin-neighbor-audit-external AUDITED_COHORT PREVIOUS_POLICY EXTERNAL_MANIFEST EXTERNAL_AUDIT [HOMOLOGOUS_SITES]` evaluates historical V1/V2 targets against the fixed D-APF population. Both neighbor audit modes report class distances and vote margins. Supply the training site mapping to include mapped-neighbor and unique-site counts. Run `classification_element_audit.py PREVIOUS_OUTPUT AUDIT_OUTPUT --neighbors-only` for k=15 and k=51 summaries by group, outcome, and margin. Use `classification_transfer_confirmation.py RESULTS historical|v3 COMMITTED_POLICY AUDITED_INVENTORY` for the full family-average and paired transfer tables.

Use `classification_apoferritin_external.py` to prepare the audited validation input through the existing production workflow. The case-sensitive chain IDs in the [external source inventory](non_apoferritin_validation_manifest.json) use the production label-asym convention. V1 and V2 are aggregated by `classification_apoferritin_external_summary.py`, with equal weight per available protein family and supported-class denominators.

A fitting command can stop before it saves a SQLite run. The audited input directory and verified Model fingerprint let the external runner import that Model and preserve its selected non-H targets. These targets are eligible for independent geometry when geometry exists. Signal, Joint medians and Joint-dependent features are unavailable. Both persisted qualification failures and Model-only sources remain in end-to-end denominators.
