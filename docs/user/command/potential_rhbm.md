# potential_rhbm

Use this command for original-grid peeling, fixed-charge Local fits,
and group priors and posteriors after [potential_joint](potential_joint.md).
Run [qscore](qscore.md) independently if you need QScores.

```sh
RHBM-GEM potential_joint -a model.cif -m input.map -d joint.sqlite -k sample --select-chain A &&
RHBM-GEM potential_rhbm -d joint.sqlite -k sample --output-database rhbm.sqlite
```

Supply a certified Joint source with `-d` and its key with `-k`. The output
database must be a different file. It uses the same key. Each invocation
starts from the saved Joint points and records an independent RHBM run.
The source stays read-only. RHBM uses the grid values saved by Joint and
never accesses the original map or its simulation record. It cannot detect
a changed map. Run Joint again to analyze a new map or selection.

RHBM verifies the original annotated model against its recorded digest.
If the file moved, supply its new path with `-a`.

```sh
RHBM-GEM potential_rhbm -d joint.sqlite -k sample --output-database rhbm.sqlite \
  -a relocated/model.cif
```

The command rejects a different annotated file even when coordinates match.
Remove `-m/--map` from older RHBM invocations. Use it with `qscore` to
relocate the map.

| Exit | Meaning |
| --- | --- |
| 0 | Completed. Check each Local fit and group for its individual eligibility and reason. |
| 1 | Missing or invalid input, unqualified parent, integrity failure or storage error. |
| 4 | A required External Halo has no eligible donor. Reconstruction diagnostics were saved. Peeling, Local and groups were skipped. |

When a previous successful result exists, exit 4 leaves it available under
the key, paired with the Joint run that produced it. Inspect the new attempt
in `model_rhbm_run` by its run ID.

## Reading RHBM results

Keep both databases. RHBM SQLite v30 stores annotations, reconstruction,
Peeling, Local and group results. The matching Joint database supplies
the fitted points, Initial samples and original voxel values. Together they
restore the saved analysis without the model file, map or simulation record.

Pass `--joint-database PATH` to [potential_display](potential_display.md)
or [element_prediction](element_prediction.md).
For [training](element_model_training.md), set `joint_database` in each
RHBM dataset. A moved or copied Joint file works, and you can add other keys
to it. **Preserve the original run before replacing its key.** A missing,
damaged or different run stops the read even if its key matches.

To plot results from multiple Joint files with a ROOT-enabled build, supply one
`--joint-database-for KEY=PATH` per requested key in place of the common path.
All pairs must validate before output starts.

```sh
RHBM-GEM potential_display -d rhbm.sqlite -k sample other --painter signal -o plots \
  --joint-database-for sample=joint.sqlite --joint-database-for other=second.sqlite
```

Omit both parent options for direct Joint input. The reader rejects standalone
v29 RHBM files and v28 archives. To regenerate results, run `potential_rhbm`
from a certified v29 Joint key and write to a new file. For a v28 source,
first run [potential_joint](potential_joint.md) again from the original model
and map.

If a reader reports an obsolete `H4'` atom key of 32, rerun `potential_rhbm`
with the same Joint key and original mmCIF, writing to a new RHBM database.
Earlier builds assigned 32 to both `H2'` and `H4'`, so one component entry
may be missing. Editing the stored key cannot recover that entry. The original
Joint database and its paired QScores remain usable.

## Python

```python
import rhbm_gem_module as rg

joint = rg.PotentialJointRequest()
joint.model_file_path = "model.cif"
joint.map_file_path = "input.map"
joint.database_path = "joint.sqlite"
joint.saved_key_tag = "sample"
joint.selected_chain_ids = ["A"]
result = rg.RunCommand(joint)
if result.succeeded and result.outcome == rg.CommandOutcome.JOINT_QUALIFIED:
    rhbm = rg.PotentialRhbmRequest()
    rhbm.database_path = joint.database_path
    rhbm.model_key_tag = joint.saved_key_tag
    rhbm.output_database = "rhbm.sqlite"
    result = rg.RunCommand(rhbm)
    print(result.succeeded, result.outcome)
```
