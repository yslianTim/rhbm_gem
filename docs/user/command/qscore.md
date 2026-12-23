# qscore

Use a certified [potential_joint](potential_joint.md) result and its original
map to score the selected non-hydrogen Output atoms. You can run this command
without the original annotated model or any [potential_rhbm](potential_rhbm.md)
results.

```sh
RHBM-GEM qscore -d joint.sqlite -k sample --output-database qscore.sqlite
```

The command opens the Joint database read-only. It uses the saved selection,
geometry, hydrogen mask and normalization settings. The full map supplies the
reference Gaussian and interpolation values beyond the saved grid. If the map
moved, use `-m/--map` to locate the same file. A different map requires a new
Joint run.

```sh
RHBM-GEM qscore -d joint.sqlite -k sample --output-database qscore.sqlite -m moved/input.map
```

## Results

Use a separate SQLite file for QScores. A successful rerun replaces the
results for that key. Other keys remain available.

| Score | Observations | Reference |
| --- | --- | --- |
| Standard | Map samples at the atom center and on spherical shells | Standard Gaussian |
| Joint-Peeled, Standard reference | Same samples with neighboring contributions subtracted | Standard Gaussian |
| Joint-Peeled, Joint reference | Same peeled samples | Target's fitted Joint profile |

The last two scores are available as a pair. Missing Halo donors can prevent
a pair from being computed while leaving Standard scores and other atoms'
comparisons available. A valid zero counts as a score. If a Standard score
is missing, the overall Standard average is unavailable.

Exit 0 means the command saved results and diagnostics. Check the
`qscore_run` availability counts and `qscore_atom` records for individual
scores and reasons. Exit 1 indicates invalid input, a verification failure
or a storage error. See the [database contract](../../developer/commands/qscore.md)
for field names.

For residue plots, use a ROOT-enabled build and [potential_display](potential_display.md)
with matching Joint or RHBM data and verified annotations.

```sh
RHBM-GEM potential_display -d rhbm.sqlite --joint-database joint.sqlite -k sample --painter signal \
  --qscore-database qscore.sqlite -o plots
```

## Python

```python
import rhbm_gem_module as rg

scores = rg.QScoreRequest()
scores.database_path = "joint.sqlite"
scores.model_key_tag = "sample"
scores.output_database = "qscore.sqlite"
result = rg.RunCommand(scores)
if result.succeeded:
    print(result.outcome)  # QSCORE_COMPLETED, QSCORE_PARTIAL or QSCORE_UNAVAILABLE
else:
    print(result.issues)
```
