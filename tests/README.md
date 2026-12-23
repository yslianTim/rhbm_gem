# Test Organization Guide

## Optional user tool tests

Run `python3 -B tests/resources/test_low_pass_filter.py` with the optional
Python dependencies described in the [user scripts guide](/resources/README.md#user-scripts).
This suite exercises Fourier transfer, MRC geometry and file publication.

This project uses a two-axis test organization model:

1. **Directory domain**: where tests live.
2. **CTest intent labels**: what behavior they verify.

## Directory Matrix

| Directory | Domain | Typical focus |
| --- | --- | --- |
| `tests/core/command/` | `core` | Command workflows, option handling, command-level validation |
| `tests/core/contract/` | `core` | Command catalog/metadata/surface contracts and docs sync checks |
| `tests/core/classifier/` | `core` | Fitted model, prediction feature preparation and inference |
| `tests/core/features/` | `core` | Shared Joint signal and model response calculations |
| `tests/data/` | `data` | Data public-surface guards, file I/O/runtime behavior, and schema/persistence validation |
| `tests/utils/math/` | `utils` | Numeric/statistical/geometry helper algorithms |
| `tests/utils/domain/` | `utils` | Domain helpers (string/logging/file-path/chemistry-related helpers) |
| `tests/utils/hrl/` | `utils` | HRL-specific algorithm and transform tests |
| `tests/integration/` | `integration` | Python binding smoke/validation scripts and end-to-end command pipeline checks |
| `tests/fixtures/` | fixture | Shared fixture files used by C++ and Python tests |

## Label Vocabulary

Required CTest labels:

- `domain:core`
- `domain:data`
- `domain:utils`
- `domain:integration`
- `intent:contract`
- `intent:command`
- `intent:validation`
- `intent:io`
- `intent:schema`
- `intent:algorithm`
- `intent:bindings`

## Common Commands

Build all test targets:

```bash
cmake --build build --target tests_all --parallel 4
```

Build output note:

- Default grouped C++ tests are compiled into a single executable: `build/bin/RHBM-GEM-TEST`
- `ctest` exposes grouped entries such as `rhbm_tests_core_command` and `rhbm_tests_data_schema`
- Those grouped CTest entries run filtered subsets from the same `RHBM-GEM-TEST` binary

`rhbm_tests_classification` and `rhbm_tests_core_features` run in every build
with tests enabled.

`rhbm_gem_collect_gtest_patterns()` extracts suite names from each group's source
list, and `add_rhbm_gtest_group()` registers the resulting filter. `TEST`, `TEST_F`,
and value-parameterized `TEST_P` use `*SuiteName.*` (including instantiation
prefixes). `TYPED_TEST` uses `*SuiteName/*.*` to include the type instance suffix.
Existing group labels and OpenMP environments apply to these subsets.

With `BUILD_TESTING=ON`, a Python interpreter is required for the standard-library
registration guard. `gtest_registration_coverage` reads the current build's CTest
JSON commands, including manually registered GoogleTest groups such as
`joint_persistence_contract_test`. It asks GoogleTest to list the full registry
and each group's filtered registry, then fails if any enabled test is uncovered.
GoogleTest handles positive and negative filter patterns; no test bodies run.
Missing executables, unavailable registrations, empty listings, and malformed
listings also fail. Type/value parameter comments are excluded from test names.

Disabled GoogleTests are listed and counted separately because they do not run
by default; disabled CTest groups cannot supply coverage. Duplicate coverage is
reported without failing: the Data Schema / Joint persistence contract overlap
is intentional, while other overlaps are marked unexpected for review.

Run the coverage guard and its deterministic positive/negative fixtures:

```bash
ctest --test-dir build/release -R '^gtest_registration_coverage$' --output-on-failure -V
ctest --test-dir build/release -R '^gtest_registration_coverage_self_test$' --output-on-failure
```

Run all tests:

```bash
ctest --test-dir build --output-on-failure --parallel 4
```

Run by domain:

```bash
ctest --test-dir build -L domain:data --output-on-failure --parallel 4
```

Run by intent:

```bash
ctest --test-dir build -L intent:algorithm --output-on-failure --parallel 4
```

Run repository guards and install consumer smoke (lint lane):

```bash
cmake --build build --target lint_repo --parallel 4
```

## Joint component regression

The Joint component sources under `tests/core/joint_component/` are split into
`rhbm_tests_joint_component_contract`,
`rhbm_tests_joint_component_workflow`, and
`rhbm_tests_joint_component_numerical`. These run from the ordinary
`RHBM-GEM-TEST` executable. They retain deterministic checks for observation
and support domains, component construction, width calibration, bounded A/C
and Active-set LM solves, Gauss–Seidel BCD acceptance and convergence, local
conditioning and target point quality, geometry-local Halo medians, Original-domain
Peeling, persistence, and workflow behavior.

Run the Joint groups:

```bash
ctest --test-dir build -L 'joint:(contract|workflow|numerical)' --parallel 4 --output-on-failure
```

[Runtime](../docs/developer/joint-component-runtime.md),
[Numerics](../docs/developer/joint-component-numerics.md) and
[Stage Integration](../docs/developer/joint-stage-integration.md) describe the
contracts covered by these tests. Full CTest covers convergence,
conditioning, strict local certificates, projected width KKT, endpoint/replay,
rank/near-singular recovery, persistence, Halo/peeling and workflow behavior.
The Eigen scope test group sets its required two-thread environment.

### Split workflow checks

Keep a full v28 run from `f4481daf`, a v29 RHBM run with embedded QScores
from `0a23ff25`, or a v29 RHBM run without scores from `c0e02d35`.
Use identical input bytes, selection,
compiler flags, floating-point environment and worker count for each comparison.
Run the checks separately for `-j 1` and `-j 4`.

```bash
python3 tests/integration/compare_joint_split.py sample old.sqlite joint.sqlite rhbm.sqlite --qscore qscore.sqlite
python3 tests/integration/validate_sensitivity_9kay.py path/to/9KAY-output
```

Omit both derived databases for a Joint-only comparison. Use `--qscore`
when the baseline embeds scores and the new command stores them separately.
Omit it when comparing two runs with the same scoring layout. The comparator checks
component A, τ, C and log τ as binary64 values, then checks sampling, solver
evidence and atom views. The optional `--captures old.bin new.bin` also checks
pre-publication hook output. For each point in component order, write
`serial role component_id local_index ` in ASCII with a trailing space,
four native doubles in the order above, and a newline. The role is 1 for
Output and 2 for Buffer. Capture immediately after `CaptureJointAnalysisResult`.

For v30 RHBM, supply the exact parent Joint run. The comparison restores
the omitted Peeling grid indices, original values and coordinates from that
parent before checking samples. The full comparison includes reconstruction,
Local and group results, and any supplied QScores. For reproducible group
posteriors, supply the same test-only
random seed to both group trainers. Production group training draws a random
sample. See the [split verification report](../docs/developer/joint-split-validation.md).

The fixture `potential_analysis_multichain.cif` retains its historical name
to test multichain selection across the migration.

## Adding New Tests

### General placement

- Place new tests in the matching domain directory.
- For `tests/core/command/`, prefer extending the existing grouped files:
- `CommandRunnerLifecycle_test.cpp` for runner lifecycle/preflight behavior.
- `CommandValidationHelpers_test.cpp` for reusable helper semantics.
- `CommandScenarios_test.cpp` for command-specific validation rules, workflows, and output side effects.
- Only create a new command `*_test.cpp` when you are introducing a new testing responsibility.
- For `tests/data/`, prefer extending the responsibility-based files:
- `DataPublicHeaders_test.cpp` for public header surface guards.
- `DataObjectFileIO_test.cpp` for file I/O and map-axis import behavior.
- `DataObjectImportRegression_test.cpp` for CIF/MMCIF parser regression matrices.
- `DataObjectMapBehavior_test.cpp` for `MapObject` runtime behavior.
- `DataObjectModelAnalysis_test.cpp` for selection, local entry, and group rebuild behavior.
- `DataObjectAssemblySpatialQuery_test.cpp` for model assembly, derived state, and neighbor queries.
- `RHBMTypes_test.cpp` and `LocalPotentialSeries_test.cpp` for analysis value math and local potential series derivations.
- `DataObjectPersistence_test.cpp`, `DataObjectSchemaLifecycle_test.cpp`, and `DataObjectSchemaValidation_test.cpp` for database persistence/schema behavior.
- For `tests/core/painter/`, keep painter-private behavior and ingestion contract tests near the internal painter implementation.
- Place new fixture files under `tests/fixtures/`.
- Use `tests/support/` for shared test-only seams and reusable helpers/assertions.
- Add the source to the correct grouped target in `tests/CMakeLists.txt`.
- Rebuild `tests_all` and run `gtest_registration_coverage` after adding tests;
  verify zero missing tests and review any unexpected duplicate coverage.
- Ensure the target has the correct `domain:*` and `intent:*` labels.
- Prefer searchable suite names (for example `DataObjectSchemaMigrationTest`) over generic names.

## Joint validation workflow

The default CTest suite includes current Joint result persistence, unsupported
format rejection, and CLI workflow smoke coverage. Python binding smoke tests
also exercise the production workflow with a synthetic map generated from
`tests/fixtures/test_model.cif`. There is no optional Joint research or
benchmark CTest lane.
