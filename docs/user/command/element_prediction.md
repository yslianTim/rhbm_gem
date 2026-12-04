# element_prediction

Predict C, N, O or S for atoms in an existing RHBM-GEM analysis. Run
`potential_analysis` first to obtain a saved SQLite v28 model and compatible
Joint estimates. The classifier reads that database and writes prediction files
to the output folder. The saved atom labels and Joint estimates are unchanged.

## Run the command

Use the key under which `potential_analysis` saved your model. The bundled
`atom-classification-v1` model is selected automatically.

```sh
RHBM-GEM element_prediction \
    -d analysis.sqlite \
    -k example \
    --assume-cnos \
    -o ./results \
    -j 4 \
    -v 3
```

`--assume-cnos` authorizes the closed-set assumption that every requested target
belongs to one of the four supported classes. By default it applies to every
non-hydrogen atom in the saved Output selection. If that selection includes
metals or other elements outside the intended scope, supply `--atom-ids targets.txt`.
Put one canonical deposited atom serial per line, with no header or duplicates.
Every listed atom must belong to the saved non-hydrogen Output selection. The
complete finite non-hydrogen model still supplies the geometry context and the
full accepted run supplies the Joint statistics.

Use `--element-model-file ./models/custom_element_model.json` to load a fitted
model from [element_model_training](/docs/user/command/element_model_training.md).
If that file is missing or incompatible, the command exits with an error.

## Evaluate known labels

Add `--evaluate-labels` when the saved labels are suitable as ground truth.
The command computes performance after prediction and logs the results at
`-v 3`. With `--atom-ids`, it evaluates only the requested serials.

- **Count** is the number of evaluated atoms with that reference element.
- **Recall, precision, balanced accuracy and accuracy** are computed for each
  element against the other three. Both integrated and geometry-fallback
  predictions contribute.
- **Overall accuracy** is the correct fraction of evaluated predictions.
  **Overall balanced accuracy** is the mean of the four element recalls.
- **Coverage** is the fraction of requested CNOS-labeled atoms with a
  prediction. **Effective accuracy** divides correct predictions by all
  requested CNOS-labeled atoms, including unavailable predictions.

The report counts excluded labels outside CNOS and displays undefined
statistics as `N/A`. Evaluation leaves the prediction CSV byte-for-byte identical.
The log and metadata warn when requested targets overlap a training inventory,
when query and training share a reconstruction or structure, or when available
provenance cannot establish their independence.

## Read the results

The command writes `<model-key>_element_prediction.csv` and
`<model-key>_element_prediction_metadata.json`. Unsafe filename characters in the
key are percent-encoded. The CSV contains one row per requested atom in serial
order, with the serial, chain, residue sequence and atom name for identification.

| Result | Meaning |
| --- | --- |
| `integrated` | The decision uses Geometry and qualified Own Signal from the saved Joint run. |
| `geometry-fallback` | Qualified Signal is legitimately unavailable. The frozen full Geometry model supplies the prediction. |
| `unavailable` | Geometry is unavailable, so the predicted element and scores are blank. |

`geometry_available`, `signal_available`, `failure_reason` and
`signal_unavailable_reason` describe availability. The `vote_*` columns are raw
voting proportions. The `score_*` columns are uncalibrated prior-adjusted
decision scores.

The JSON sidecar records the fitted model version, SHA-256, source and reference
count, the saved model and Joint run identity, available provenance, result
counts, worker count and timing.
It also contains the CSV SHA-256 so the two files can be checked as a pair.
The command publishes the sidecar last. An invalid model, malformed or
inconsistent Joint evidence, or a target outside the saved Output selection
causes a command error. The database is opened read-only and the command does
not reread the original map.

## Scope and limitations

The bundled model was verified on fixed high-resolution experimental cryo-EM
reconstructions below 2.0 Å with user-designated unsharpened maps. Map
processing history may be unavailable at runtime. The evidence establishes
reproduction on those data. Performance on sharpened maps, lower-resolution
maps and other elements is unknown. Sulfur precision on the fixed evaluation
set was 71.43% (105 true positives and 42 false positives).

## C++ and Python

For C++, populate `rhbm_gem::core::ElementPredictionRequest` and call
`rhbm_gem::core::RunCommand`. For Python, use the same request through the
optional bindings.

```python
import rhbm_gem_module as rg

request = rg.ElementPredictionRequest()
request.database_path = "analysis.sqlite"
request.model_key_tag = "example"
request.assume_cnos = True
request.element_model_file = "models/custom_element_model.json"
request.evaluate_labels = True
request.output_dir = "results"
request.job_count = 4
result = rg.RunCommand(request)
```
