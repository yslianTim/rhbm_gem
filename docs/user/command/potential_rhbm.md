# potential_rhbm

Use this command for QScores, original-grid peeling, fixed-charge Local fits,
and group priors and posteriors. The former `potential_analysis` command has
been split into [potential_joint](potential_joint.md) and `potential_rhbm`.

```sh
RHBM-GEM potential_joint -a model.cif -m input.map -d joint.sqlite -k sample --select-chain A &&
RHBM-GEM potential_rhbm -d joint.sqlite -k sample --output-database rhbm.sqlite &&
RHBM-GEM result_dump -d rhbm.sqlite -k sample --printer gaus -o results
```

Supply a certified Joint source with `-d` and its key with `-k`. The output
database must be a different file. It uses the same key. Each invocation
starts from the saved Joint points and records an independent RHBM run.
The source stays read-only.

If the original files moved, supply their new paths. For a Joint fit made
from a manifest, supply the original annotated mmCIF here.

```sh
RHBM-GEM potential_rhbm -d joint.sqlite -k sample --output-database rhbm.sqlite \
  -a relocated/model.cif -m relocated/input.map
```

Both files must match the recorded digests. Changing the selected chains,
map, geometry, hydrogen flags or normalization requires a fresh Joint run.
The command rejects a different annotated file even when coordinates match.

| Exit | Meaning |
| --- | --- |
| 0 | Completed. Check each Local fit and group for its individual eligibility and reason. |
| 1 | Missing or invalid input, unqualified parent, integrity failure or storage error. |
| 4 | A required External Halo has no eligible donor. Reconstruction diagnostics were saved. Peeling, Local and groups were skipped. |

When a previous successful result exists, exit 4 leaves it available under
the key. Inspect the new attempt in `model_rhbm_run` by its run ID. If the
only missing donors were for extra QScore neighbors, the corresponding
comparisons can be unavailable while other results remain usable.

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
