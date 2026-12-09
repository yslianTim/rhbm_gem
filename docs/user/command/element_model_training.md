# Element Model Training

`element_model_training` fits a format 5 CNO open-set artifact from labeled SQLite v28 snapshots. It fits Robust MAD scalers on the two Local Geometry Features and three Integrated Own Signal Features. Prediction uses 30 Geometry candidates, 15 uniform Integrated voting neighbors, and full-class Integrated 1-NN rejection. Training needs a complete five-feature vector for each reference and at least 30 references, including C, N, and O.

```json
{
  "model_version": "my-cno-v1",
  "voting_policy": "uniform",
  "datasets": [
    {"database": "reference.sqlite", "model_key": "reference", "source_id": "ref"}
  ],
  "calibration": {
    "alpha": 0.05,
    "integrated": [
      {"database": "integrated-calibration.sqlite", "model_key": "integrated", "source_id": "cal-i"}
    ]
  }
}
```

Paths are relative to the manifest. Each entry can declare `atom_ids` and `map_processing`. Optional `snapshot_sha256`, `joint_run_id`, and `reference_count` fields verify the saved snapshot and eligible CNO population.

Supply exactly one calibration reconstruction independent of the reference reconstructions. Calibration needs finite Integrated distances and positive support in each CNO class. The numeric common `alpha` is in `[0, 1)`. Each class uses the observed score at rank `ceil((1 - alpha) * support)`. The example value is for a custom model. To reproduce the bundled model, use the [official manifest](../../../resources/models/element_prediction_training.json) and its qualified snapshots.

```sh
RHBM-GEM element_model_training --training-manifest model.json -o fitted -j 4
RHBM-GEM element_prediction -d query.sqlite -k query \
    --element-model-file fitted/custom_element_model.json --evaluate-labels -o results
```

Training reads the inputs in read-only mode. Publication creates `custom_element_model.json` once per output directory. Its fitted preprocessing, references, priors and cutoffs are all derived from the manifest inputs. The current command produces only format 5. Compatible format 4 models remain available for custom prediction. The same command is available through `RunCommand(ElementModelTrainingRequest)` in both C++ and Python, using the same manifest.
