# element_model_training

Fit a CNOS element model from labeled SQLite v28 snapshots saved by
`potential_analysis`. The inputs are opened read-only. Supply at least 51
qualified training atoms across all four classes.

Create a JSON manifest with a model version and one or more datasets.

```json
{
  "model_version": "element-custom-v1",
  "datasets": [
    {"database": "6z6u.sqlite", "model_key": "6Z6U"},
    {"database": "7a6a.sqlite", "model_key": "7A6A", "atom_ids": "7a6a_targets.txt"}
  ]
}
```

Paths are relative to the manifest directory unless absolute. The optional
`source_id` provides a unique dataset identity and defaults to `model_key`.
`atom_ids` optionally narrows the training targets to the listed non-hydrogen
Output serials, one canonical serial per line. Geometry context and Joint
normalization still use the complete saved populations for each reconstruction.

```sh
RHBM-GEM element_model_training --training-manifest training.json -o ./models -j 4 -v 3
```

Training uses Output atoms with C, N, O or S labels and both qualified signal
and geometry. Width-bound Joint points are eligible. Buffer and Fixed Halo
atoms are outside the training target population. The log lists exclusions by
reason, the fitted class counts and the artifact SHA-256. The command saves
`custom_element_model.json` in the output directory and requires a free path
for that filename.

Evaluate the fitted model with a labeled snapshot independent of training.

```sh
RHBM-GEM element_prediction -d validation.sqlite -k validation --assume-cnos \
    --element-model-file ./models/custom_element_model.json --evaluate-labels -o ./results -j 4 -v 3
```

The same training command is available as `RunCommand(ElementModelTrainingRequest)`
in C++ and Python. Set `training_manifest`, `output_dir`, `job_count` and
`verbosity` on the request.
