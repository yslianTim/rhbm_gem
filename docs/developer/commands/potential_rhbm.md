# potential_rhbm

[PotentialRhbmCommand.cpp](../../../src/core/command/PotentialRhbmCommand.cpp)
accepts a [Joint](potential_joint.md) database, key and separate output file.
The optional `model_file_path` relocates the original annotated structure.
The request has no map, solver, normalization, simulation or chain selection
settings. Use [qscore](qscore.md) separately for map sampling.

```cpp
rhbm_gem::core::PotentialRhbmRequest request;
request.database_path = "joint.sqlite";
request.model_key_tag = "sample";
request.output_database = "rhbm.sqlite";
const auto result = rhbm_gem::core::RunCommand(request);
```

The command reads a qualified Joint-only record in a read transaction. It
checks the accepted component points, run and roles, then verifies and reloads
the original annotations in source order. `BuildJointProblem` enumerates the
2.5 Å support using saved grid geometry and all non-hydrogen atoms. It uses
the stored Original observations including rows excluded from fitting.
The Original and Fitting row identities, contributor mappings, Buffer
selection, support digest and observation scale must match the snapshot.
This path never reads or normalizes the original map, accesses the simulation
record or binds a live map revision. It skips InitialStage and the Joint solver.

RHBM evaluates the [downstream stages](../joint-stage-integration.md#contributor-reconstruction)
using saved grid points within 2 Å of each Output atom for peeling and Local verification.
Group initialization follows Local fitting and uses only Output atoms
in source order. Buffer points can contribute to peeling and donor estimates.
A group without eligible inference retains its diagnostics.

`SaveRhbm` publishes a [paired v30 record](../architecture/dataobject-io-architecture.md#rhbm-publication)
with the parent key, run ID, Joint payload digest and source file digest.
It reads the combined model back before commit. The CLI maps `RhbmCompleted` to exit code 0
and `RhbmReconstructionUnavailable` to exit code 4. An unavailable run
creates a separate failure record and preserves the last successful result.
Both outcomes can have `succeeded == true`. Input and storage failures
give CLI exit code 1.

## Consuming a v30 result

Use `DataRepository::LoadModel(key, joint_path)` or supply `joint_database`
in `ResultDumpRequest`, `PotentialDisplayRequest` or `ElementPredictionRequest`.
For export or display across different parents, set `joint_databases` to a
mapping from each requested key to its file and leave `joint_database` empty.
These C++ and Python fields correspond to `--joint-database PATH` and
`--joint-database-for KEY=PATH`. Standalone v29 files use the original
single-file calls. Preserve each parent Joint run for as long as its
derived result is needed.

## v28 import

Open v28 archives with `DataRepository::Access::ReadOnly`. A qualified
archive with a verified run ID can be imported into a new database using
`rhbm_gem::core::ImportLegacyJoint` in `CommandSystem.hpp`, or in Python:

```python
import rhbm_gem_module as rg
rg.import_legacy_joint("old.sqlite", "sample", "joint.sqlite",
                       model="model.cif", map="input.map")
```

The last two arguments are optional path overrides. The importer recovers
source order and the full original observation domain from the verified
files. It checks the archived mappings, observations and points, preserves
the run ID, and excludes previous downstream results. Missing evidence
prevents conversion. The old file and its training manifest remain unchanged.
Calculate a new database SHA-256 for any manifest referring to the new file.
