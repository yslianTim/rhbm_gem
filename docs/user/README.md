# User Documentation

Start here if you want to set up your environment, install RHBM-GEM, and run it without digging through developer-facing design notes.

## Recommended Reading Order

1. Read [`docs/user/getting-started.md`](/docs/user/getting-started.md) to set up your environment, install the project, verify the Python bindings, and troubleshoot common setup issues.
2. Run [`resources/examples/cli/00_quickstart.sh`](/resources/examples/cli/00_quickstart.sh) for a short CLI onboarding example on macOS or Linux.
3. Run [`resources/examples/python/00_quickstart.py`](/resources/examples/python/00_quickstart.py) for a short Python quickstart example after installation.
4. Run [`resources/examples/python/01_end_to_end_from_three_examples.py`](/resources/examples/python/01_end_to_end_from_three_examples.py) for the full example workflow with three downloaded example inputs through the Python bindings.
5. Use [`element_prediction`](/docs/user/command/element_prediction.md) to predict C, N or O from a saved Joint analysis.
6. Use [`element_model_training`](/docs/user/command/element_model_training.md) to fit a custom CNO open-set model from labeled training snapshots. Protein family identifiers are optional.
7. Use [`potential_display`](/docs/user/command/potential_display.md) to plot Joint-stage signals and Grouping diagnostics.

If you need to change project internals, extend commands, or understand the repository architecture, switch to [`docs/developer/README.md`](/docs/developer/README.md).

See [potential_joint](command/potential_joint.md) for map selection, optional
low-pass preprocessing and certified estimates. Continue with
[potential_rhbm](command/potential_rhbm.md) for group inference or
[qscore](command/qscore.md) for Standard and Joint-Peeled QScores.
[result_dump](command/result_dump.md) exports Joint and RHBM results.
