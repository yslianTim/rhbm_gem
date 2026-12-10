# Element Model Training

`element_model_training` fits a CNO open-set artifact from labeled SQLite v28 snapshots. It fits Robust MAD scalers on the two Local Geometry Features and three Integrated Own Signal Features. Prediction uses 30 Geometry candidates, 15 uniform Integrated voting neighbors, and full-class Integrated 1-NN rejection. Training needs a complete five-feature vector for each reference and at least 30 references, including C, N, and O.

```json
{
  "model_version": "my-cno-v1",
  "voting_policy": "uniform",
  "datasets": [
    {"database": "reference.sqlite", "model_key": "reference", "source_id": "ref"}
  ],
  "calibration": {
    "alpha": 0.05,
    "weighting": "protein-family-balanced",
    "integrated": [
      {"database": "cal-a.sqlite", "model_key": "a", "source_id": "cal-a", "family": "family-a"},
      {"database": "cal-b.sqlite", "model_key": "b", "source_id": "cal-b", "family": "family-b"}
    ]
  }
}
```

Paths are relative to the manifest. Each entry can declare `atom_ids` and `map_processing`. Optional `snapshot_sha256`, `joint_run_id`, and `reference_count` fields verify the saved snapshot and eligible CNO population.

Each calibration source must be a distinct reconstruction outside the reference set, with finite Integrated distances and positive support in each CNO class. Signal normalization uses each source's own Joint run statistics. All sources use the frozen reference MAD scaler. With `protein-family-balanced` weighting, `alpha` is fixed at 0.05. Each family receives equal mass, divided equally among its reconstructions. The cutoff for each class is the smallest observed score at which the weighted empirical CDF reaches 95%.

To train a single-source format 5 model, omit `weighting` and supply one source in `integrated`. This form accepts a shared `alpha` in `[0, 1)` and uses the observed order statistic at `ceil((1 - alpha) * support)` for each class. To reproduce the bundled model, use the [official manifest](../../../resources/models/element_prediction_training.json) and its qualified snapshots.

```sh
RHBM-GEM element_model_training --training-manifest model.json -o fitted -j 4
RHBM-GEM element_prediction -d query.sqlite -k query \
    --element-model-file fitted/custom_element_model.json --evaluate-labels -o results
```

Training reads the inputs in read-only mode and creates `custom_element_model.json` once per output directory. Family-balanced training produces format 6 and a `calibration_scores.json` sidecar with the sorted C, N and O scores for each source and the model payload SHA-256. Compatible format 4 and 5 artifacts remain available for custom prediction. The same manifest works with `RunCommand(ElementModelTrainingRequest)` in C++ and Python.
