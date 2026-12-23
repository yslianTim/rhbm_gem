# DataObject I/O Architecture

`DataRepository` stores model records, Joint snapshots and RHBM results by key.
The full map stays in an MRC or CCP4 file. Joint records retain the normalized
values needed to read the Original grid without the map.

## File codecs

| Object | Read | Write |
| --- | --- | --- |
| `ModelObject` | `.pdb`, `.cif`, `.mmcif`, `.mcif` | `.pdb`, `.cif` |
| `MapObject` | `.mrc`, `.map`, `.ccp4` | `.mrc`, `.map`, `.ccp4` |

Extension dispatch is case-insensitive. MRC uses its stored floating-point
origin. CCP4 derives origin from integer start indices and grid spacing. Both
codecs decode float32 mode-2 voxels into the runtime's contiguous double map.

Use `ReadModel` and `WriteModel` for annotated structures, and `ReadMap` and
`WriteMap` for maps. The Joint command uses `ReadJointGeometry`. For ambiguous
mmCIF conformers, use `WriteJointGeometryManifest` on the annotated source
first. The manifest retains the original model path, fingerprint and row
selection. Consumers verify the original annotated file before using labels.

## Persistence contract

| SQLite | Purpose | Stage JSON | Joint JSON | RHBM run |
| --- | --- | --- | --- | --- |
| 30 | Paired RHBM | Derived v1 | Read from Joint v29 | 2 |
| 29 | Model, Joint, earlier standalone RHBM | 13 | 29 | 1 for existing RHBM |
| 28 | Read-only archive | 12 | 28 | Embedded reconstruction |

An empty database with `PRAGMA user_version=0` and no user schema objects
initializes as v29 by default. `DataRepository::Access::RhbmOutput` creates
v30 or opens an existing v30 output. Older databases stay in their original
formats. Opening a database checks the table set, ordered columns,
primary keys, selection flags and child references. Extra schema objects and
unsupported versions fail validation. The solver contract is versioned
separately from the storage formats.

`model_object.record_kind` determines which payloads a key owns.

| Kind | Write API | Stored data |
| --- | --- | --- |
| `model` | `SaveModel` | General annotated model, selections, Stage data and optional in-memory analysis |
| `joint` | `SaveJoint` | Geometry, Original observations, Initial evidence, Joint result and atom views |
| `rhbm` | `SaveRhbm` | Annotated structure, parent identity, run-specific reconstruction, compact Peeling, Local and group results |

Use `LoadModel(key, joint_path)` for v30 and `LoadModel(key)` for earlier
formats. Query `RecordKind(key)` before requesting data specific to one kind.
A general model with an analysis attachment does not qualify as an independent
Joint source. `SaveModel` rejects published Joint
and RHBM snapshots, even under a new key. A save can replace only a key of
the same kind.

## Joint publication

`model_joint_geometry` stores source ordinal, serial, position, hydrogen mask
and Output selection. Unselected atoms remain available as neighbors. Joint
keys have no rows in `model_atom`, `model_chain_map`, `model_component`,
`model_component_atom`, `model_component_bond` or `model_bond`. Uncomputed
standard QScores, their average and the reference parameters load as NaN.
The annotated model and RHBM paths use `model_atom.source_ordinal` to restore
source order and group membership order. They store `model_atom.residue`
independently of the component ID to preserve PDB residues when the segment
ID is blank.

`model_joint_result` holds the root `joint_run_id`, input and geometry
fingerprints, solver provenance, row mappings, component states and evidence.
Only qualified Output and Buffer points are published from accepted component
states. External Halo identities have no estimates. A failed solve keeps its
diagnostics. A missing reconstruction on a Joint key means it has not run.

`model_joint_observation` stores one normalized double per Original row,
including excluded fitting rows. Each BLOB starts at `first_row` and holds
up to 65,536 little-endian binary64 values. Readers validate contiguous
ranges, row identity and payload SHA-256.

`model_stage_result` stores all interpolated Initial samples in `raw`, including
unselected samples. Each record preserves `y`, `distance`, `selected` and
`position`. Interpolation can sample outside the Original grid union.
The Joint key's `model_object.payload_sha256` covers the Original observations,
Joint and Stage documents, and resolution.

## RHBM publication

Open the parent with `DataRepository::Access::ReadOnly`. Verify the annotated
structure, restore the Output selection and validate both support domains
from the saved Original grid. Write into a different database, using the same key.

```cpp
DataRepository parent(source_path, DataRepository::Access::ReadOnly);
auto joint = parent.LoadModel(key);
// After source validation and RHBM processing on an annotated copy
DataRepository output(output_path, DataRepository::Access::RhbmOutput);
output.SaveRhbm(annotated_result, key, rhbm_run_id, source_sha256, source_path);
```

SQLite v30 omits `model_joint_geometry`, `model_joint_result` and
`model_joint_observation`. Its `model_stage_result` uses a derived v1 document
with groups and Output records keyed by atom serial. Each atom has `id`,
`peeling`, `post_joint_local` and `posterior`. Each Peeling sample stores
`original_row`, `squared_distance`, `response` and `reason`. The response and
failure reason belong to that specific Output. The original squared distance
preserves the support calculation's rounding, which can differ from a
distance computed from the published coordinates.

`model_rhbm_run` links each `rhbm_run_id` to the key, `parent_joint_run_id`,
`parent_payload_sha256`, `source_sha256`, version, status, reason and
reconstruction JSON. The writer verifies the full source file digest
`source_sha256` at publication. The per-key parent digest pins the exact
Joint payload. `model_object.rhbm_run_id` identifies the published attempt.
Its RHBM payload digest protects the link, annotations and derived results.
An `unavailable` attempt records its own parent and diagnostics while
preserving any previous success and the parent of that success.

### Paired read

```cpp
DataRepository results(output_path, DataRepository::Access::ReadOnly);
auto combined = results.LoadModel(key, source_path);
```

The reader opens the supplied parent read-only. It checks the Joint key,
qualification, run and verified payload digest. The recorded whole-file digest
is provenance, so adding another key or moving the file leaves the pair usable.
Replacing the same key breaks the link. Archive the matching Joint version
before rerunning it. For training, a manifest's `snapshot_sha256` still
applies to the full file referenced by `database`.

The loader checks atomic serials, order, positions, selection and hydrogen
mask against Joint. It restores the Initial and Joint entries by serial and
attaches the RHBM reconstruction. For each Peeling row it recovers `grid`
from `row_ids`, `raw_response` from the Original observations and `position`
from grid geometry. It validates the combined model without reopening the map
or model file or rerunning a fit.

Joint and RHBM writes validate the saved record by reading it back inside the
transaction. A failed write or readback rolls back the publication. On load,
the repository verifies the atom views against the root run and component
states. RHBM adds verification of reconstruction donors, group members and
stored annotations.

## QScore publication

New RHBM files store SQL NULL for `standard_qscore`, `standard_average_qscore`,
`reference_height` and `reference_offset`. Derived v1 omits `post_joint_qscore`.
Earlier RHBM files with embedded scores remain readable. The independent
[QScore database](../commands/qscore.md#database-contract) uses its own
schema and stores no duplicate geometry, Joint document or grid. To combine
scores with a matching Joint or RHBM key, use the signal painter with
`--qscore-database`.

## Reading and importing v28

Open an archive with `DataRepository(path, DataRepository::Access::ReadOnly)`.
Its kind is `Legacy`. The reader uses the archived reconstruction's run ID
when available and leaves absent Original observations empty.

Use the C++ API in `<rhbm_gem/core/CommandSystem.hpp>` to copy a verified,
qualified endpoint into a new file.

```cpp
rhbm_gem::core::ImportLegacyJoint(v28_path, key, new_path, optional_model, optional_map);
```

The last two paths may be omitted when the original files are still at
their recorded locations. Python exposes `import_legacy_joint` with the same
arguments. Import checks source fingerprints, geometry, roles, row mappings,
normalization and available observations. It restores source order and
Original values without solving, preserves the run ID and leaves downstream
results in the archive. An unverifiable record stays in the archive. Generate
a new training manifest digest for the new database.

## Implementation and tests

- `src/data/io/DataRepository.cpp` checks schema versions and coordinates transactions.
- `src/data/io/sqlite/ModelObjectStorage.cpp` implements the record-specific SQL and integrity checks.
- `src/data/io/detail/` contains the version constants and JSON codecs.
- `tests/data/DataObjectSchemaLifecycle_test.cpp` and `DataObjectSchemaValidation_test.cpp` cover schema creation and rejection.
- `tests/data/DataObjectPersistence_test.cpp` covers model and JSON round-trips, archive reads and tampered payloads.

See [Joint Stage Integration](../joint-stage-integration.md#persistence)
for Joint and downstream payload validation.
