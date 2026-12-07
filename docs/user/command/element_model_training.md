# Element Model Training

`element_model_training` fits a format 4 CNO open-set artifact from labeled SQLite v28 snapshots. The Geometry View uses the two Local Geometry Features. The Integrated View combines them with the three Integrated Own Signal Features into a five-dimensional vector. Training fits frozen Robust MAD scalers directly on all five reference features and uses them to calibrate both rejection views. Prediction uses 30 Geometry candidates and 15 Integrated voting neighbors. References require a complete Integrated View and at least 15 references per CNO class, for a minimum of 45 in total.

```json
{
  "model_version": "my-cno-v1",
  "datasets": [
    {"database": "reference.sqlite", "model_key": "reference", "source_id": "ref"}
  ],
  "calibration": {
    "integrated": [
      {"database": "integrated-calibration.sqlite", "model_key": "integrated", "source_id": "cal-i"}
    ],
    "geometry": [
      {"database": "geometry-calibration.sqlite", "model_key": "geometry", "source_id": "cal-g"}
    ]
  }
}
```

Paths are relative to the manifest. Each entry can declare `atom_ids` and `map_processing`. A calibration reconstruction must be distinct from every reference reconstruction and may appear at most once per view. Geometry calibration requires valid Local Geometry Features. Integrated calibration and production prediction both require valid Local Geometry Features and Integrated Own Signal Features. Both calibration views need finite scores and positive support for each CNO class. A small calibration population can place an empirical cutoff at the maximum observed score.

```sh
RHBM-GEM element_model_training --training-manifest model.json -o fitted -j 4
RHBM-GEM element_prediction -d query.sqlite -k query \
    --element-model-file fitted/custom_element_model.json --evaluate-labels -o results
```

Training reads the inputs in read-only mode. Publication creates `custom_element_model.json` once per output directory. Its fitted preprocessing, references, priors and cutoffs are all derived from the manifest inputs. Retrain with the current command when a custom model uses an earlier artifact format or a different `geometry_candidates` setting. The same command is available through `RunCommand(ElementModelTrainingRequest)` in both C++ and Python, using the same manifest.
