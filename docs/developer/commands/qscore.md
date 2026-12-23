# qscore

[QScoreCommand.cpp](../../../src/core/command/QScoreCommand.cpp) opens a
qualified v29 [Joint](potential_joint.md) key read-only and publishes a
separate SQLite database. It requires neither annotations nor an RHBM run.

```cpp
rhbm_gem::core::QScoreRequest request;
request.database_path = "joint.sqlite";
request.model_key_tag = "sample";
request.output_database = "qscore.sqlite";
const auto result = rhbm_gem::core::RunCommand(request);
```

The optional `map_file_path` relocates the original map. The command checks
its SHA-256, dimensions, origin, spacing and normalization against the
snapshot. Experimental maps use the original normalization policy once.
Simulated maps reuse the saved settings. The rebuilt support, Original
observations, scale and domain mappings must match.

## Computation

The full map provides the Standard reference and trilinear interpolation
for spherical samples. `ComputeStandardQScores` sets the reference before
computing scores and accumulates the average in Output order. An out-of-map
sample makes the Standard score and overall average unavailable.

The command attaches [contributor reconstruction](../joint-stage-integration.md#contributor-reconstruction)
to the working snapshot. `BuildPostJointQScores` subtracts neighbor profiles
at the sample positions. It compares the peeled responses with both the
Standard Gaussian and the target's Joint A/τ/C profile. Each pair shares one
availability status and reason. Missing donors affect only comparisons that
need them. The workflow skips Initial and Joint fitting, grid peeling, Local
and Grouping.

## Database contract

[QScoreStorage.cpp](../../../src/data/io/QScoreStorage.cpp) uses a dedicated
SQLite schema with `user_version=1`. One transaction replaces a key and
validates its readback before commit. A failure preserves the previous key.

- `qscore_run` holds one row per `key_tag`. It includes `qscore_run_id`,
  `parent_joint_run_id`, source, parent, map and payload digests, contract
  and software versions, reference height and offset, `standard_average_qscore`,
  `output_count`, `standard_available_count`, `paired_available_count` and
  Original-domain donor evidence in `reconstruction_json`.
- `qscore_atom` holds one row per Output atom, keyed by `qscore_run_id` and
  `serial_id`. SQL NULL represents a missing `standard_qscore` or average.
  `post_joint_qscore_json` records the source, component, reference, status,
  reason, sample and contributor counts, extra Halo donors and `scores`.
  This array contains the Standard-reference and Joint-reference comparisons
  in that order. An unavailable pair uses JSON null.

The full source file digest `source_sha256` records provenance.
`parent_sha256` covers the little-endian binary64 Original observations
in row order followed by the verbatim Joint JSON. With RHBM v30 the
[paired reader](../architecture/dataobject-io-architecture.md#paired-read)
gets these bytes from the verified Joint source. This QScore digest is
distinct from RHBM's parent digest, which also protects Initial samples. The signal painter verifies the key, parent run,
snapshot digest, map digest, Output coverage, reconstruction and payload
before combining results in memory. A failed explicit match stops display.

## Command results

The following saved outcomes have `succeeded == true` and CLI exit 0.
Input, integrity and storage failures give exit 1.

| C++ outcome | Python outcome | Coverage |
| --- | --- | --- |
| `QScoreCompleted` | `QSCORE_COMPLETED` | All three scores available for every Output atom |
| `QScorePartial` | `QSCORE_PARTIAL` | Some scores available and others missing |
| `QScoreUnavailable` | `QSCORE_UNAVAILABLE` | No scores available |
