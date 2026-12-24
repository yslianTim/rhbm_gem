# potential_joint

## Registration and Implementation Files

The command membership entry lives in
the internal command catalog in
[`src/core/command/detail/CommandCatalog.hpp`](/src/core/command/detail/CommandCatalog.hpp).

Public request and entrypoint:

- [`include/rhbm_gem/core/CommandSystem.hpp`](/include/rhbm_gem/core/CommandSystem.hpp)

Internal schema and wiring:

- [`src/core/command/detail/CommandCatalog.hpp`](/src/core/command/detail/CommandCatalog.hpp)
- [`src/core/command/CommandSystem.cpp`](/src/core/command/CommandSystem.cpp)
- [`src/python/CommandSystemBindings.cpp`](/src/python/CommandSystemBindings.cpp)

Concrete implementation:

- [`src/core/command/PotentialJointCommand.cpp`](/src/core/command/PotentialJointCommand.cpp)
- [`src/core/sampling/MapSampler.cpp`](/src/core/sampling/MapSampler.cpp)

## Unsharpened Map Selection Policy

Use a depositor map explicitly documented as unsharpened, including a primary
map documented as raw and unsharpened. When that source is unavailable, use the
EMDB Volume Analysis (VA) Raw Map. Verify the archive accession, processing
description, file fingerprint and map–model alignment before fitting. An
Additional Map with unspecified processing can be used to reproduce a historical
baseline. New training sources require documented processing.

Run Initial Stage and Width Calibration on the selected input. Proceed with a
qualified VA Raw Map. If structured Width Calibration evidence shows that
too few Output targets supplied qualified widths, the command warns that the
map may have insufficient local signal for Gaussian estimation. The warning
reports the observed donor count and coverage. It applies to experimental maps
with successful normalization and at least 20 targets. A filename ending in
`_LPF` suppresses the recommendation to repeat the preprocessing.

Confirm provenance and map–model alignment before trying a derivative.
Low donor coverage alone cannot identify the cause. Use local or half-map
diagnostics when available. The [optional user tool](/docs/user/command/potential_joint.md)
takes the EMDB nominal resolution and writes a sibling `_LPF` map. Retain the
raw file and processing fingerprints, then run the usual command on the
derivative. Normalization, JCE certification, fit quality checks and Element
Prediction acceptance follow their existing contracts.

For 8RQB, the validated alternative is a radial raised-cosine response on the
native Fourier grid. Use the reported resolution of 1.09 Å and set
`s_c = 1/1.09` cycles/Å. The response is 1 through `0.9 s_c`, tapers as
`0.5 + 0.5 cos(π (s − 0.9 s_c) / (0.2 s_c))` over the transition band and
is 0 from `1.1 s_c` onward. The transform preserves the DC component and grid
geometry. Supply the derivative through the usual map input for
`potential_joint`. [EMDB map record](https://www.ebi.ac.uk/emdb/EMD-19436)

## Joint component workflow

`PotentialJointRequest` accepts the common request fields and the following inputs.

| C++ and Python field | CLI | Meaning |
| --- | --- | --- |
| `database_path` | `-d, --database` | Joint destination |
| `saved_key_tag` | `-k, --save-key` | Result key, default `model` |
| `model_file_path` | `-a, --model` | Original PDB or mmCIF model |
| `map_file_path` | `-m, --map` | Original map |
| `selected_chain_ids` | `--select-chain` | Case-sensitive Output chains in a comma-separated list |
| `simulation_flag` | `--simulation` | Verify the simulation record and skip experimental normalization |

Simulation mode requires the adjacent [v2 generation record](map_simulation.md#generation-record-schema-version-2)
at `<map>.simulation.json`. Joint verifies `output.map_sha256` and
`source.model_sha256` against the input map and original model. The settings
must specify angstroms and no normalization. The finite, positive
`settings.blurring_width` must occur in `settings.blurring_width_list`.
Joint saves it in `model_object.map_resolution` for downstream use.

`ReadJointGeometry` resolves mmCIF
[alternate conformations](../../user/command/potential_joint.md#alternate-conformations)
using the same rules as `ReadModel`. The importer consults atom and residue
names only to match alternate rows. It keeps serials, positions, the hydrogen
mask and chain IDs for Output selection. Chemical annotations stay outside JCE.

The command trims and deduplicates chain IDs and rejects unknown or empty
tokens. Empty API lists select every non-hydrogen atom. Source order determines
Output order. The geometry view supplies the serial-sorted contributor
population and neighbor positions for deterministic sampling.

`RunJointWorkflow` builds the Original and Fitting domains, initializes only
atom-local state and runs `FitJointComponentsInitializedWithProgress`.
`job_count` controls initialization with at most four workers. See
[Runtime](../joint-component-runtime.md) and [Numerics](../joint-component-numerics.md).
`PublishJointStage` assigns the root run ID, records the map grid and support
fingerprint, and retains all Original rows. Only qualified runs publish points.
`BuildJointStageEstimates` maps each accepted component's `state.ac` and
`state.tau` by its layout. External Halos have a role and no point.

`DataRepository::SaveJoint` writes SQLite v29, Joint JSON v29 and Stage JSON
v13. The database retains source order, selections, full-precision Original
observations, native initial estimates, raw samples and published points.
Read the [diagnostic JSON](../../user/command/potential_joint.md#outcomes)
from `model_joint_result.result_json` using the saved key.
Keep the database to resume processing. The JSON alone lacks the original
observations and structure.

```cpp
rhbm_gem::core::PotentialJointRequest joint;
joint.model_file_path = "model.cif";
joint.map_file_path = "input.map";
joint.database_path = "joint.sqlite";
joint.saved_key_tag = "sample";
joint.selected_chain_ids = {"A"};
const auto result = rhbm_gem::core::RunCommand(joint);
```

A saved diagnostic can have `succeeded == true`. Compare `outcome` with
`JointQualified`, `JointInitializationFailed` or `JointNotConverged` by name.
Their CLI exit codes are 0, 2 and 3 respectively. Invalid input or an
execution failure gives CLI exit code 1. The [RHBM contract](potential_rhbm.md)
describes continuation from stored grid values. The
[QScore contract](qscore.md) describes independent scoring with the original map.
