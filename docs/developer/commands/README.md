# Command Documentation

Use this directory for command-specific developer notes.

- Keep workflow-wide guidance in [`docs/developer/adding-a-command.md`](/docs/developer/adding-a-command.md).
- Add one page per command under `docs/developer/commands/` when a command needs design notes, caveats, or maintenance guidance beyond the shared checklist.
- [`potential_rhbm`](potential_rhbm.md) covers the read-only parent contract and downstream publication.
- [`qscore`](qscore.md) covers map verification, Standard and Joint-Peeled comparisons and the separate QScore database.
- [`docs/developer/commands/potential_joint.md`](/docs/developer/commands/potential_joint.md) is the current deep-dive example for a command that combines file-backed input, command-local preprocessing, and database persistence.
- [`element_prediction`](/docs/developer/element-prediction.md) documents the fitted model and the read-only prediction workflow.
- The scaffold at [`resources/tools/developer/command_scaffold.py`](/resources/tools/developer/command_scaffold.py) writes new command-note stubs into this directory.
- Keep runnable examples under [`resources/README.md`](/resources/README.md); this directory is for narrative developer documentation only.

- [`map_simulation.md`](/docs/developer/commands/map_simulation.md) describes deterministic charge lookup, map generation, and the automatic simulation JSON record.
