# Potential Analysis Command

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

- [`src/core/command/PotentialAnalysisCommand.cpp`](/src/core/command/PotentialAnalysisCommand.cpp)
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
diagnostics when available. The [optional user tool](/docs/user/command/potential_analysis.md)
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
`potential_analysis`. [EMDB map record](https://www.ebi.ac.uk/emdb/EMD-19436)

## Request Surface

`PotentialAnalysisRequest` is a plain DTO that inherits shared fields from `CommandRequestBase`.

| Request field | CLI flags |
| --- | --- |
| `job_count` | `-j, --jobs` |
| `verbosity` | `-v, --verbose` |
| `output_dir` | `-o, --folder` |
| `database_path` | `-d, --database` |
| `model_file_path` | `-a, --model` |
| `map_file_path` | `-m, --map` |
| `selected_chain_ids` | `--select-chain` |
| `simulation_flag` | `--simulation` |
| `simulated_map_resolution` | `-r, --sim-resolution` |
| `saved_key_tag` | `-k, --save-key` |

The CLI, C++, and Python use Joint Components. The job count controls InitialStage
initialization and is capped at four workers.

## Execution Contract

`rhbm_gem::core::RunCommand(PotentialAnalysisRequest{...})` returns `CommandResult`.

Expected result contract:

- `result.succeeded == true` when execution completes and saves its result,
  including a Joint diagnostic result whose fitting did not qualify
- `result.succeeded == false` when normalization, validation, preflight, or execution stops the command
- `result.outcome` is `JointInitializationFailed` when the saved initialization is invalid,
  `JointNotConverged` when fitting did not qualify (including unavailable
  calibration after valid initialization), `JointDownstreamUnavailable` when
  Joint qualified but contributor reconstruction is unavailable, or `JointQualified`
  when Joint qualifies and contributor reconstruction does not block downstream work
- `result.issues` reports public validation diagnostics as option/message pairs

The CLI uses the following exit codes:

| Exit | Meaning |
| ---: | --- |
| 0 | Qualified Joint result |
| 1 | Execution or persistence failure |
| 2 | Joint initialization failure was saved |
| 3 | Joint numerical non-convergence was saved |
| 4 | Joint qualified, but downstream contributor reconstruction was unavailable |

Thus an automation can distinguish saved diagnostics and unavailable downstream
outputs from a qualified Joint estimate without treating every saved file as a
successful fit.

## Command Behavior

The anonymous-namespace `NormalizeAndValidateRequest(...)` phase handles field validation:

- validates required model and map paths
- trims and deduplicates selected chain IDs and rejects empty IDs
- rejects invalid scalar inputs that this command cannot safely recover from
- rejects an empty `saved_key_tag`

`ValidatePreparedRequest(...)` performs semantic checks after normalization:

- `--simulation` requires positive simulated resolution
- loads the model once, verifies requested chain IDs and requires at least one
  non-hydrogen target before map preprocessing or fitting

`ExecutePreparedRequest(...)`:

- reuses the validated model, loads the map through `ReadMap(...)`, and verifies
  both input files against their preparation fingerprints
- optionally switches the model object into simulation mode
- skips map normalization for simulation requests and always attempts it for
  other requests
- computes the standard Q-score and its average over the selected non-hydrogen
  atoms. Unscored atoms have a NULL standard Q-score in SQLite. The full model
  supplies neighbors for Q-score sampling and Halo contributors for fitting
- delegates sampling to `MapSampler`, whose default uses deterministic
  Fibonacci points
- excludes hydrogen from all potential-fitting targets, neighbor masks and
  contributor sets
- calibrates the Target width bound and runs the Joint solver and endpoint checks
- reconstructs neighbor profiles and runs Original-grid peeling, Post-Joint Local
  fitting, and Group Fitting when downstream inputs qualify
- persists the prepared model through `DataRepository::SaveModel(...)`
- writes to the repository using `request.saved_key_tag` as the persisted key
- clears transient fit states after persistence
- returns a numerical `CommandOutcome` after persistence so the API and CLI
  distinguish saved diagnostics from a qualified Joint result

`CommandRunner` creates `output_dir` during filesystem preflight when needed.

## Target chains and fixed policies

With no chain selection, all non-hydrogen atoms in the complete model are
targets, including side-chain atoms and chains that share an entity with other
chains. `--select-chain` narrows the target set while preserving the full
`ModelObject`. Chain IDs are compared case-sensitively using
`AtomObject::GetChainID()`, which for mmCIF input prefers `label_asym_id` and
falls back to `auth_asym_id`. Unknown IDs, empty CSV tokens and selections with
no non-hydrogen targets fail before Q-score preprocessing and fitting. Repeated
IDs are deduplicated; token whitespace is trimmed.

Direct C++ calls to `RunPotentialFittingWorkflow` remove hydrogen only from the
currently selected targets, preserving the caller's non-hydrogen subset. They
do not select previously unselected atoms, and fail clearly if no non-hydrogen
target remains. Hydrogen is excluded from the sample masks, Joint support,
and Original-grid peeling contributor set.

C++ callers can assign `request.selected_chain_ids = {"A", "B", "C"}`;
Python callers can assign `request.selected_chain_ids = ["A", "B", "C"]`.
An empty vector or list selects every non-hydrogen atom in the model.

Selected chains define Targets and their voxel
observations. Other non-hydrogen atoms remain eligible as halo contributors
when their support overlaps those observations. Chain selection does not crop
the contributor model or change the target/halo distinction.

Simulation maps skip normalization. Every non-simulation map is normalized by
its standard deviation when that operation succeeds; no mean is subtracted. A
zero-SD map records `requested: true`, `applied: false`, and `divisor: 1`.
Map Simulation is a separate workflow; `MapSimulationRequest::exclude_hydrogen`
continues to control whether hydrogen contributes to a simulated map.

```sh
# Default: Joint Components for all non-hydrogen atoms in all chains
RHBM-GEM potential_analysis \
    --model model.cif \
    --map map.mrc

# One target chain
RHBM-GEM potential_analysis \
    --model model.cif \
    --map map.mrc \
    --select-chain A

# Several target chains
RHBM-GEM potential_analysis \
    --model model.cif \
    --map map.mrc \
    --select-chain A,B,C
```

## Fixed fitting policies

[Production Fitting](../production-fitting.md) describes the workflow from
InitialStage initialization through downstream fitting.

## Tests to Update When Behavior Changes

- [`tests/core/command/CommandScenarios_test.cpp`](/tests/core/command/CommandScenarios_test.cpp)
- [`tests/core/contract/CommandExecutionContract_test.cpp`](/tests/core/contract/CommandExecutionContract_test.cpp)
- [`tests/core/contract/CommandCatalog_test.cpp`](/tests/core/contract/CommandCatalog_test.cpp)
- [`tests/integration/CommandApiPipeline_test.cpp`](/tests/integration/CommandApiPipeline_test.cpp)
- [`tests/integration/python_bindings_runtime_smoke.py`](/tests/integration/python_bindings_runtime_smoke.py)

## Joint component workflow

See [Runtime](../joint-component-runtime.md) for Buffer Expansion, the fitting
problem and endpoint qualification, [Numerics](../joint-component-numerics.md)
for the block solver, and [Stage Integration](../joint-stage-integration.md)
for downstream data and result availability.

```cpp
rhbm_gem::core::PotentialAnalysisRequest request;
request.model_file_path = "model.cif";
request.map_file_path = "map.mrc";
request.selected_chain_ids = {"A"};
request.database_path = "joint.sqlite"; // SQLite schema v28
request.saved_key_tag = "example";
auto completed = rhbm_gem::core::RunCommand(request);
```

`result_dump --printer joint` writes one Joint JSON and one atom CSV. The CSV
columns are `AtomID,ComponentID,A,tau,C,StateAvailable,SearchCompleted,StopReason,RuntimeConvergence,SelectionRole,Parameterization,ContributionGroupID,TargetRuntimeConvergence,PointQuality`.
`ContributionGroupID` remains an empty compatibility column in the current
CSV layout. No singleton contribution file is written. Available unqualified
Target states remain distinguishable from unavailable point estimates through
convergence and point-quality columns.

The [data I/O architecture](../architecture/dataobject-io-architecture.md)
defines which database and JSON versions the persistence entrypoints accept.
Joint workflow test groups are indexed in the [test guide](../../../tests/README.md#joint-component-regression).


## Saved reconstruction

Each certified Fitting Target uses its own Joint point for its neighbor
contribution. An External Halo uses the A/tau/C medians of up to four
nearest certified Fitting Targets with interior widths and Adequate Local
Conditioning. Own-charge correction and the QScore Joint reference use the
Output Target's original Joint estimate. Zero donors allow normal Peeling
when all Original-domain contributors have Joint points. A required External
Halo median with zero donors is recorded as unavailable, with CLI exit 4
and the Joint endpoint preserved. Extra-domain Halos use the same donor pool
and report their availability through QScore.
Saved Original-grid pairs reflect this reconstruction and retain the L1
Component Occupancy ratio definition used by `atom_feature_embedding`. SQLite v28
requires a fresh analysis for databases from previous schemas.
