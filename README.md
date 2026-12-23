# Robust Hierarchical Linear (Bayesian) Model for Gaussian Estimation of cryo-EM Maps (RHBM-GEM)

RHBM-GEM provides a robust hierarchical Bayesian framework to extract atom-specific signal features (amplitude and width) from cryo-EM maps, explicitly accounting for noise and contamination via Gaussian modeling.

Read the manuscript of method here: [https://doi.org/10.1101/2025.07.10.664269](https://doi.org/10.1101/2025.07.10.664269).

## Documentation

For the full documentation map, start at [`docs/README.md`](/docs/README.md).

### User Documentation

- Set up your environment and install RHBM-GEM.
- Verify the Python bindings.
- Run the supported example workflows.
- [Predict C, N or O](/docs/user/command/element_prediction.md) with the bundled model. After Robust MAD scaling, the model finds the 15 nearest references in a nine-dimensional feature space and can abstain.
- Start with [`docs/user/README.md`](/docs/user/README.md) and [`docs/user/getting-started.md`](/docs/user/getting-started.md).

### Developer Documentation

- Change the repository and follow project conventions.
- Extend commands, data I/O, or other internal components.
- Validate build configurations and prepare releases.
- Start with [`docs/developer/README.md`](/docs/developer/README.md) and [`docs/developer/build-and-configuration.md`](/docs/developer/build-and-configuration.md).

## Examples

Browse runnable examples and helper assets in [`resources/README.md`](/resources/README.md).

## Joint component workflow

To migrate from `potential_analysis`, run
[`potential_joint`](docs/user/command/potential_joint.md) once to certify
A, τ and C for the selected non-hydrogen Output atoms and any Buffer target.
Element prediction and Joint export can use the resulting database directly.
Two independent commands read the certified Joint database in read-only mode.
Run either one or both in any order.

- [`qscore`](docs/user/command/qscore.md) uses the original map and saved geometry for Standard and Joint-Peeled QScores.
- [`potential_rhbm`](docs/user/command/potential_rhbm.md) uses the annotated model and saved grid for Halo reconstruction, peeling, local fitting and group inference.

```sh
RHBM-GEM potential_joint -a model.cif -m map.mrc -d joint.sqlite -k example &&
RHBM-GEM result_dump --printer joint -d joint.sqlite -k example -o results &&
RHBM-GEM element_prediction -d joint.sqlite -k example -o results &&
RHBM-GEM qscore -d joint.sqlite -k example --output-database qscore.sqlite &&
RHBM-GEM potential_rhbm -d joint.sqlite -k example --output-database rhbm.sqlite &&
RHBM-GEM result_dump --printer gaus -d rhbm.sqlite --joint-database joint.sqlite -k example -o results
```

Each command writes a separate database. If inputs move, use `qscore -m` for
the original map and `potential_rhbm -a` for the original model.
For ambiguous mmCIF input, first run
`RHBM-GEM-geometry model.cif model.geometry.json` and pass the JSON file to
`potential_joint -a`.

All three commands return 1 for an input, integrity or storage error. Joint returns
0 for a certified fit, 2 for saved initialization failure and 3 for saved
nonconvergence. RHBM returns 0 on completion or 4 when required Halo donors are
unavailable. QScore returns 0 when it saves the scores and diagnostics, even
if some or all scores are unavailable. C++ and Python expose both
`CommandResult.succeeded` and `outcome`.

Keep `joint.sqlite` with `rhbm.sqlite`. RHBM SQLite v30 stores annotations and
derived results. Reading a result requires its original Joint v29 key and run.
Back up the Joint database before replacing a key, or use a new key for a new fit.

Each command accepts only its current database format. To replace an old
standalone RHBM file, run `potential_rhbm` from a certified v29 Joint key
and write to a new file. If the source is v28, first rerun `potential_joint`
from the original model and map.
See the [Joint](docs/developer/commands/potential_joint.md),
[QScore](docs/developer/commands/qscore.md) and
[RHBM](docs/developer/commands/potential_rhbm.md) contracts for API examples.

## License, Citation, and Third-Party Notices

- Project-owned source code, build scripts, examples, and documentation in this repository are licensed under the MIT License (see [`LICENSE`](/LICENSE)).
- Third-party licenses and attribution summary: see [`THIRD_PARTY_NOTICES.md`](/THIRD_PARTY_NOTICES.md).
- If you use this work in research, cite the manuscript linked above; software license terms and scholarly citation expectations are separate.
- Release and compliance guidance for maintainers: [`docs/developer/release-compliance.md`](/docs/developer/release-compliance.md).
