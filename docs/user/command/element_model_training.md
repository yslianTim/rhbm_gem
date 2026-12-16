# Element Model Training

`element_model_training` fits a CNO open-set artifact from labeled SQLite v28 snapshots. It fits Robust MAD scalers on the two Local Geometry Features and three Integrated Own Signal Features. Prediction uses 15 uniform votes from the globally nearest five-dimensional references and full-class Integrated 1-NN rejection. Training needs a complete five-feature vector for each reference and at least 15 references, including C, N, and O.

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
    "alpha": 0.05,
    "weighting": "protein-family-balanced"
  }
}
```

Paths are relative to the manifest. Each entry requires a nonempty `family`. Its `source_id` defaults to the model key. Optional `atom_ids` and `map_processing` specify the target selection and map provenance. Optional `snapshot_sha256`, `joint_run_id`, and `reference_count` fields verify the saved snapshot and eligible CNO population.

Supply at least two distinct reconstructions, each with qualified C, N and O atoms. Source IDs, Joint run IDs and map fingerprints must be unique, even for disjoint target selections. Multiple reconstructions may belong to one family. To migrate a format 6 model, move all qualified sources from `calibration.integrated` into `datasets`, assign families, replace the calibration settings as shown above and retrain. The loader accepts format 8 only.

Each source supplies its own Joint signal medians. Training fits one Robust MAD scaler and the empirical priors on all qualified references. For each training atom, leave-one-reconstruction-out (LORO) calibration finds the nearest same-element reference in a different reconstruction. It uses the squared five-dimensional distance. Each family receives equal mass, divided equally among its reconstructions and then among each reconstruction's atoms of that element. The cutoff is the first observed score whose cumulative mass reaches 95%. Prediction uses all training references.

The [official manifest](../../../resources/models/element_prediction_training.json) uses 28 Apoferritin and six β-galactosidase reconstructions. The two families each contribute half of each calibration distribution. The manifest's `v7_provenance` entries preserve historical snapshot and run identifiers for comparison. The top-level fields of each dataset identify the required input.

```sh
RHBM-GEM element_model_training --training-manifest model.json -o fitted -j 4
RHBM-GEM element_prediction -d query.sqlite -k query \
    --element-model-file fitted/custom_element_model.json --evaluate-labels -o results
```

Training reads the inputs in read-only mode and creates the format 8 `custom_element_model.json` once per output directory. The `calibration_scores.json` sidecar contains the sorted C, N and O scores for each source and the model payload SHA-256. The same manifest works with `RunCommand(ElementModelTrainingRequest)` in C++ and Python.
