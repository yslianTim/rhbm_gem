# User Documentation

Start here if you want to set up your environment, install RHBM-GEM, and run it without digging through developer-facing design notes.

## Recommended Reading Order

1. Read [`docs/user/getting-started.md`](/docs/user/getting-started.md) to set up your environment, install the project, verify the Python bindings, and troubleshoot common setup issues.
2. Run [`resources/examples/cli/00_quickstart.sh`](/resources/examples/cli/00_quickstart.sh) for a short CLI onboarding example on macOS or Linux.
3. Run [`resources/examples/python/00_quickstart.py`](/resources/examples/python/00_quickstart.py) for a short Python quickstart example after installation.
4. Run [`resources/examples/python/01_end_to_end_from_three_examples.py`](/resources/examples/python/01_end_to_end_from_three_examples.py) for the full example workflow with three downloaded example inputs through the Python bindings.
5. Use [`atom_classification`](/docs/user/command/atom_classification.md) to predict C, N, O or S from a saved Joint analysis.
6. Use [`docs/user/command/umap_embedding.md`](/docs/user/command/umap_embedding.md) to load a saved SQLite model and calculate two UMAP coordinates per selected atom.

If you need to change project internals, extend commands, or understand the repository architecture, switch to [`docs/developer/README.md`](/docs/developer/README.md).
