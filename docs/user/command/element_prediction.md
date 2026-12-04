# Element Prediction

`element_prediction` predicts carbon, nitrogen or oxygen from the Geometry and Joint Component Estimator (JCE) Own Signal features saved in a SQLite v28 analysis snapshot. The default model is `atom-cno-open-set-v1`. The command reads the analysis database in read-only mode.

```sh
RHBM-GEM element_prediction -d joint.sqlite -k example \
    --evaluate-labels -o results -j 4
```

The default target scope is all stored non-hydrogen Output atoms. Pass `--atom-ids FILE` to select targets by canonical atom serial, one per line. Geometry and Joint normalization use the full context saved in the snapshot. Pass `--element-model-file FILE` to use a compatible v3 model from [element_model_training](element_model_training.md).

| Status | Meaning |
|---|---|
| `predicted` | The original KNN candidate passed both class-specific cutoffs. |
| `unknown` | Every CNO class failed at least one cutoff. |
| `ambiguous` | A class outside the original candidate passed both cutoffs. The candidate failed. |
| `unavailable` | Geometry or JCE Own Signal was unavailable. |

`--evaluate-labels` prints per-element recall, precision, one-vs-rest balanced accuracy and one-vs-rest accuracy. The Other row groups valid non-hydrogen ground-truth elements outside CNO. An Unknown result on an Other atom counts as a true positive. Known Effective Accuracy uses all CNO targets, including abstentions. The log also reports coverage, rejection rates, Ambiguous and Unavailable counts, and S Unknown Recall when sulfur is present.

## Outputs

The command writes `<model-key>_element_prediction.csv` and `<model-key>_element_prediction_metadata.json`. The CSV includes the atom serial, chain, residue and atom name, the original candidate, the final element when predicted, the status, and the compatible class set. A comma-separated set is CSV-quoted and follows C, N, O order. Nonconformity, compatibility, vote proportions and prior-adjusted scores are present for Integrated rows. Compatibility values describe distance relative to the fitted cutoffs.

The sidecar records model and input identity, the rejection policy and calibration provenance, class and status totals, timings, and the CSV SHA-256. Output publication verifies paths and stages both files before replacement.

## C++ and Python

Populate `rhbm_gem::core::ElementPredictionRequest` in C++ and pass it to `RunCommand`. The Python request uses the same fields and defaults.

```python
import rhbm_gem_module as rg

request = rg.ElementPredictionRequest()
request.database_path = "joint.sqlite"
request.model_key_tag = "example"
request.evaluate_labels = True
request.output_dir = "results"
result = rg.RunCommand(request)
```
