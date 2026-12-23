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

| Layer | Current version | Read-only archive |
| --- | --- | --- |
| SQLite | 29 | 28 |
| Stage Result JSON | 13 | 12 |
| Joint Result JSON | 29 | 28 |
| RHBM run | 1 | Embedded reconstruction |

An empty database with `PRAGMA user_version=0` and no user schema objects
initializes as v29. Opening a database checks the table set, ordered columns,
primary keys, selection flags and child references. Extra schema objects and
unsupported versions fail validation. The solver contract is versioned
separately from the storage formats.

`model_object.record_kind` determines which payloads a key owns.

| Kind | Write API | Stored data |
| --- | --- | --- |
| `model` | `SaveModel` | General annotated model, selections, Stage data and optional in-memory analysis |
| `joint` | `SaveJoint` | Geometry, Original observations, Initial evidence, Joint result and atom views |
| `rhbm` | `SaveRhbm` | Annotated structure, copy of the parent Joint document, Original observations, run-specific reconstruction, Peeling, Local and group results |

All kinds use `LoadModel(key)`. Query `RecordKind(key)` before requesting data
specific to one kind. A general model with an analysis attachment does not
qualify as an independent Joint source. `SaveModel` rejects published Joint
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
`position`. RHBM Peeling records separately retain the voxel value as
`raw_response` and the derived peeled value as `response`.

## RHBM publication

Open the parent with `DataRepository::Access::ReadOnly`. Verify the annotated
structure, restore the Output selection and validate both support domains
from the saved Original grid. Write into a different database, using the same key.

```cpp
DataRepository parent(source_path, DataRepository::Access::ReadOnly);
auto joint = parent.LoadModel(key);
// After source validation and RHBM processing on an annotated copy
DataRepository output(output_path);
output.SaveRhbm(annotated_result, key, rhbm_run_id, source_sha256, source_path);
```

`source_sha256` identifies the complete parent database. The writer verifies
it and copies the parent Joint JSON verbatim. `model_rhbm_run` links a unique
`rhbm_run_id` to the key, `parent_joint_run_id`, source digest, contract version,
status, reason and reconstruction JSON. `model_object.rhbm_run_id` identifies
the published attempt. A reconstruction failure records an `unavailable`
attempt and preserves a prior successful publication. Query the run ID from
the current invocation to distinguish that failure from a previous success.

Joint and RHBM writes validate the saved record by reading it back inside the
transaction. A failed write or readback rolls back the publication. On load,
the repository verifies the atom views against the root run and component
states. RHBM adds verification of reconstruction donors, group members and
stored annotations.

## QScore publication

New RHBM files store SQL NULL for `standard_qscore`, `standard_average_qscore`,
`reference_height` and `reference_offset`, and JSON null for `post_joint_qscore`.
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
