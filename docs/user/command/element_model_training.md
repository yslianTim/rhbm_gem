# Element Model Training

`element_model_training` fits a CNO open-set artifact from certified [Joint snapshots](potential_joint.md) with verified annotations. It fits Robust MAD scalers on five geometry features (four distances and weighted angular cosine dispersion), three integrated own-signal features and the [1–2 Å Robust Shell Contrast](element_prediction.md). Prediction uses 15 uniform votes from the globally nearest nine-dimensional references and full-class Integrated 1-NN rejection. Training needs a complete nine-feature vector for each reference and at least 15 references, including C, N, and O.

```json
{
  "model_version": "my-cno-v1",
  "voting_policy": "uniform",
  "datasets": [
    {"database": "a.sqlite", "model_key": "a", "source_id": "A", "family": "family-a"},
    {"database": "b.sqlite", "model_key": "b", "source_id": "B", "family": "family-b"}
  ],
  "calibration": {
    "method": "leave-one-reconstruction-out",
    "alpha": 0.02
  }
}
```

For a Joint database, the trainer reads the original annotated model from the recorded path. Supply the optional `model_file` field in a dataset to relocate the same bytes. The trainer verifies the source digest, geometry, hydrogen mask, atom order and Output selection. A [potential_rhbm](potential_rhbm.md) result or a complete read-only v28 archive supplies its own annotations.

For an [RHBM v30 dataset](potential_rhbm.md#reading-rhbm-results), include the matching `joint_database`. Omit this field for direct Joint input and older standalone files. When supplied, `snapshot_sha256` must match the entire file named by `database`. The RHBM record separately verifies the parent key, run and payload.

```json
{"database": "rhbm.sqlite", "joint_database": "joint.sqlite", "model_key": "a", "source_id": "A"}
```

Paths are relative to the manifest. The optional `family` field records provenance only. Each `source_id` defaults to the model key. Optional `atom_ids` and `map_processing` specify the target selection and map provenance. Optional `snapshot_sha256`, `joint_run_id`, and `reference_count` fields verify the saved snapshot and eligible CNO population.

Supply at least two distinct reconstructions, each with qualified C, N and O atoms. Source IDs, Joint run IDs and map fingerprints must be unique, even for disjoint target selections. Multiple reconstructions may belong to one family. To migrate, remove the legacy calibration weighting field and retrain using the manifest above. The loader accepts format 13 only. Retrain format 12 and older models from snapshots containing complete original 2 Å grids for all Output atoms. Each source uses the union of all non-hydrogen Output shells for both the median and median absolute deviation (MAD), including non-CNO atoms regardless of `atom_ids`.

Each source supplies its own Joint signal medians. Training fits one Robust MAD scaler and the empirical priors on all qualified references. For each training atom, leave-one-reconstruction-out (LORO) calibration finds the nearest same-element reference in a different reconstruction. It uses the squared nine-dimensional distance. Pool all scores of each element with equal mass per atom. With the required α = 0.02, the cutoff is the observed score at one-based rank ⌈49n/50⌉ among its n sorted scores, including ties. Prediction uses all training references.

The [official manifest](../../../resources/models/element_prediction_training.json) uses 28 Apoferritin and six β-galactosidase reconstructions. It pins the original v28 database digests. A newly generated database needs its own digest and Joint run ID. The manifest's `v7_provenance` entries preserve historical snapshot and run identifiers for comparison. The top-level fields of each dataset identify the required input.

```sh
RHBM-GEM element_model_training --training-manifest model.json -o fitted -j 4
RHBM-GEM element_prediction -d query.sqlite -k query \
    --element-model-file fitted/custom_element_model.json --evaluate-labels -o results
```

Training reads the inputs in read-only mode and creates the format 13 `custom_element_model.json` once per output directory. The `calibration_scores.json` sidecar contains the sorted C, N and O scores for each source and the model payload SHA-256. The same manifest works with `RunCommand(ElementModelTrainingRequest)` in C++ and Python.
