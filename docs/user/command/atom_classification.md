# atom_classification

Predict C, N, O or S for atoms in an existing RHBM-GEM analysis. Run
`potential_analysis` first to obtain a saved SQLite v28 model and compatible
Joint estimates. The classifier reads that database and writes prediction files
to the output folder. The saved atom labels and Joint estimates are unchanged.

## Run the command

Use the key under which `potential_analysis` saved your model. The bundled
`atom-classification-v1` model is selected automatically.

```sh
RHBM-GEM atom_classification \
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

## Read the results

The command writes `<model-key>_atom_classification.csv` and
`<model-key>_atom_classification_metadata.json`. Unsafe filename characters in the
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

The JSON sidecar records the model version and SHA-256, the saved model and Joint
run identity, available provenance, result counts, worker count and timing.
It also contains the CSV SHA-256 so the two files can be checked as a pair.
The command publishes the sidecar last. An invalid model, malformed or
inconsistent Joint evidence, or a target outside the saved Output selection
causes a command error. The database is opened read-only and the command does
not reread the original map.

## Scope and limitations

The model was verified on fixed high-resolution experimental cryo-EM
reconstructions below 2.0 Å with user-designated unsharpened maps. Map
processing history may be unavailable at runtime. The evidence establishes
reproduction on those data. Performance on sharpened maps, lower-resolution
maps and other elements is unknown. Sulfur precision on the fixed evaluation
set was 71.43% (105 true positives and 42 false positives).

## C++ and Python

For C++, populate `rhbm_gem::core::AtomClassificationRequest` and call
`rhbm_gem::core::RunCommand`. For Python, use the same request through the
optional bindings.

```python
import rhbm_gem_module as rg

request = rg.AtomClassificationRequest()
request.database_path = "analysis.sqlite"
request.model_key_tag = "example"
request.assume_cnos = True
request.output_dir = "results"
request.job_count = 4
result = rg.RunCommand(request)
```
