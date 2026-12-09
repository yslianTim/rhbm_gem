# Resources Directory

This directory groups non-core project assets under a single top-level path.

Ownership rules:

- Keep runnable examples, reusable templates, and helper tooling here.
- Keep repository-reading guides, architecture notes, and process documentation under [`docs/README.md`](/docs/README.md).
- Do not add [`docs/`](/docs/); if content is primarily read rather than executed, it belongs in [`docs/`](/docs/).

- User-facing examples live under [`resources/examples/`](/resources/examples/).
- User execution templates live under [`resources/tools/user/`](/resources/tools/user/).
- Developer workflow automation lives under [`resources/tools/developer/`](/resources/tools/developer/).

## Built-in Element Prediction Model

The build and install rules publish `element_prediction_v5.json` under `share/RHBM_GEM/models`. The bundled model is `atom-cno-open-set-v5` with 30 Geometry candidates, 15 Integrated voting neighbors and Integrated-only rejection. The installed `element_prediction_v4.json` remains available for legacy dual-view prediction through `--element-model-file`. [Model contract and reproduction guide](/docs/developer/element-prediction.md)

## User Examples

- [`resources/examples/cli/00_quickstart.sh`](/resources/examples/cli/00_quickstart.sh): CLI quickstart with executable auto-discovery for macOS/Linux.
- [`resources/examples/cli/01_end_to_end_from_three_examples.sh`](/resources/examples/cli/01_end_to_end_from_three_examples.sh): CLI end-to-end example for three downloaded structures.
- [`resources/examples/python/00_quickstart.py`](/resources/examples/python/00_quickstart.py): Python quickstart that downloads one example model/map pair and runs analysis plus result dump through the bindings.
- [`resources/examples/python/01_end_to_end_from_three_examples.py`](/resources/examples/python/01_end_to_end_from_three_examples.py): Python end-to-end example for three downloaded structures.

## User Scripts

- [`resources/tools/user/run_local_template.sh`](/resources/tools/user/run_local_template.sh): baseline local execution template for `potential_analysis`.
- [`resources/tools/user/low_pass_filter.py`](/resources/tools/user/low_pass_filter.py)
  applies the resolution-matched radial raised-cosine filter to an EMDB VA Raw Map.
  Run `python3 resources/tools/user/low_pass_filter.py <map-file> <resolution>` from
  the repository. The resolution is the EMDB nominal value in angstroms. The
  transition spans ±10% of its reciprocal frequency.

  This standalone tool uses Python 3.11 or newer, NumPy 2 or newer and
  `mrcfile`. Install the optional packages in your Python environment with
  `python3 -m pip install 'numpy>=2' mrcfile`. The regression suite was run
  with Python 3.15.2, NumPy 2.5.4 and `mrcfile` 1.5.4.

  The supported inputs are uncompressed little-endian float32 MRC mode 2
  volumes (`.map`, `.mrc`, or `.ccp4`) on a full, orthogonal, periodic grid.
  Axis permutations, anisotropic voxel spacing and extended header bytes are
  preserved. Use full volumes with space group 0 or 1. The sibling `_LPF` file
  keeps the extension. Publication requires a directory that supports hard
  links and preserves existing files. A stem already ending in `_LPF` is
  rejected. Keep the terminal summary for fingerprints and processing settings.
  [Potential Analysis guide](/docs/user/command/potential_analysis.md)

## Developer Scripts

- [`resources/tools/developer/command_scaffold.py`](/resources/tools/developer/command_scaffold.py): generate a new command/binding/test/doc scaffold.
  - add `--wire` to also update `CommandSystem.hpp`, `CommandSystem.cpp`, and the command source CMake list.
  - add `--wire --strict` to fail-fast if command-registry update fails.
- [`resources/tools/developer/run_clang_tidy_check.sh`](/resources/tools/developer/run_clang_tidy_check.sh): run clang-tidy for painter/parser source files (check-only),
  and optionally compare warning counts with [`resources/tools/developer/clang_tidy_baseline.json`](/resources/tools/developer/clang_tidy_baseline.json).
- [`resources/tools/developer/check_clang_tidy_baseline.py`](/resources/tools/developer/check_clang_tidy_baseline.py): compare/update clang-tidy warning baseline.
- [`resources/tools/developer/run_ctest_with_classification.sh`](/resources/tools/developer/run_ctest_with_classification.sh): run ctest and print contract/runtime failure split on failure.
- [`resources/tools/developer/classify_ctest_failures.py`](/resources/tools/developer/classify_ctest_failures.py): classify failed CTest entries by `intent:*` labels.
