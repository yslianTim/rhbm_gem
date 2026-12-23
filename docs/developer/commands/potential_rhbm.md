# potential_rhbm

[PotentialRhbmCommand.cpp](../../../src/core/command/PotentialRhbmCommand.cpp)
accepts a [Joint](potential_joint.md) database, key and separate output file.
The optional `model_file_path` and `map_file_path` relocate the original
input files. The request has no solver, normalization, simulation or chain
selection settings.

```cpp
rhbm_gem::core::PotentialRhbmRequest request;
request.database_path = "joint.sqlite";
request.model_key_tag = "sample";
request.output_database = "rhbm.sqlite";
const auto result = rhbm_gem::core::RunCommand(request);
```

The command reads a qualified Joint-only record in a read transaction. It
checks the accepted component points, run and roles, reloads the original
annotations in source order, verifies the map digest and normalizes once.
`BuildJointProblem` reconstructs the domains to compare the original and
fitting row identities, contributor mappings, Buffer selection, support
digest, observed values and fixed scale. A discrepancy stops the run.
The continuation calls neither InitialStage nor the Joint solver.

RHBM binds its own model to the verified map revision, computes the standard
QScore reference and evaluates the [downstream stages](../joint-stage-integration.md#contributor-reconstruction).
Group initialization follows Local fitting and uses only Output atoms
in source order. Buffer points can contribute to peeling and donor estimates.
A group without eligible inference retains its diagnostics.

`SaveRhbm` stores the source document verbatim and associates the new run
with the parent ID and source database digest. It verifies the result by
reading it back before commit. The CLI maps `RhbmCompleted` to exit code 0
and `RhbmReconstructionUnavailable` to exit code 4. An unavailable run
creates a separate failure record and preserves the last successful result.
Both outcomes can have `succeeded == true`. Input and storage failures
give CLI exit code 1.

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
