# Result Dump

Use `result_dump` to export saved results without changing the source database. Pass one or more keys with `-k` and an output directory with `-o`.

```sh
RHBM-GEM result_dump -d joint.sqlite -k example --printer joint -o results
RHBM-GEM result_dump -d rhbm.sqlite --joint-database joint.sqlite -k example --printer atom_out -o results
```

For [RHBM v30](potential_rhbm.md#reading-rhbm-results), supply the Joint parent for every key. Use `--joint-database PATH` for a shared parent or repeat `--joint-database-for KEY=PATH` for different parents. The corresponding C++ and Python fields are `ResultDumpRequest.joint_database` and `ResultDumpRequest.joint_databases`. Omit them for Joint and older standalone files.

| Printer | Inputs and output |
|---|---|
| `joint` | A [Joint](potential_joint.md) or [RHBM](potential_rhbm.md) database. Writes `joint_result_<key>.json` and `joint_atoms_<key>.csv`. |
| `atom_pos` | Selected atom coordinates. Labels come from the verified model when available. |
| `map` | Positive grid values in the selected atoms' bounding box with a 3 Å margin. Supply the map with `-m`. |
| `gaus` | Individual estimates from a qualified Joint run. The additional group file requires RHBM group results. |
| `atom_out` | Outliers from RHBM group results. |

For an unqualified run, use `--printer joint` for diagnostics or `--printer atom_pos` for coordinates.

In the Joint CSV, the `A`, `tau` and `C` columns contain certified Output and Buffer points. External Halo rows and unqualified runs leave these columns empty. `HaloReconstructionNotRun` indicates that no reconstruction was attempted. `HaloReconstructionUnavailable` indicates an attempted reconstruction without eligible donors. A successful RHBM reconstruction records its method and values in the separate `ReconstructionSource`, `ReconstructionA`, `ReconstructionTau` and `ReconstructionC` columns.

Retain the input databases for prediction and postprocessing. The JSON and CSV exports omit the binary voxel array.
