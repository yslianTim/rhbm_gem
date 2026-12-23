# Joint and RHBM verification

## Scope

The reference was a separate checkout of `f4481daf` with a test hook immediately
after `CaptureJointAnalysisResult`. The split build retained the sensitivity
report changes in `84525e2c`. Both used Apple arm64, Apple Clang 21.0.0,
Eigen 5.0.1, Release `-O3 -DNDEBUG`, OpenMP, no ROOT and the same inputs.
The bitwise results apply to this environment. See the
[comparison instructions](../../tests/README.md#split-workflow-checks).

All cases used chain A and experimental map normalization. The geometry
inventory found non-A alternate conformers in 15 of 42 local mmCIF files.
The affected entries were 22FX, 39JJ, 6S61, 6Z6U, 7A4M, 7R5O, 7VD8, 8EMQ,
8EN7, 8J5A, 8RQB, 8TO5, 9EVX, 9GXM and 9JQD. The full importer created a
geometry manifest for 9EVX before Joint ran. The other three regression
models used their original mmCIF files.

The four-worker runs, sensitivity sweep and resource measurements preceded
the final PDB checks and the addition of a separate residue column to
annotated v29 records. The column preserves PDB residue labels while keeping
the original grouping keys. The Joint geometry and observations use separate
tables.

## Chain A comparisons

| Model | Raw map | Output and Buffer points | Original rows | Fitting rows | Groups |
| --- | --- | ---: | ---: | ---: | ---: |
| 9KAY | EMD-62216 | 1,258 | 172,839 | 162,445 | 167 |
| 7UUR | EMD-26801 | 4,038 | 136,138 | 117,855 | 178 |
| 8DQV | EMD-27661 | 4,038 | 599,390 | 516,511 | 178 |
| 9EVX | EMD-50019 | 2,623 | 282,360 | 204,769 | 168 |

At both `-j 1` and `-j 4`, all 11,957 certified points matched the original
run with the same worker count, by serial, role, component and local index.
The comparison covers A, τ, C and log τ, atom
views, native samples, initialization, selection, both row mappings, search
and certification evidence. Repeating the original 9KAY run also produced
identical point bytes. For each case, the post-solve hook bytes matched the
SQLite readback. RHBM copied the Joint document verbatim and the SHA-256 of
the parent database still matched the digest taken before postprocessing.

The RHBM comparison includes reconstruction and donors, reference and
standard QScores, Post-Joint QScores, Peeling, Local, groups and posteriors.
The first `-j 1` 7UUR pair chose different group training samples. Its group α was
0.3 in the original and 0.2 in the split run. With both test trainers seeded
at 314159, all 178 groups matched. The three other pairs matched in the
initial comparison. At `-j 4`, the 7UUR, 8DQV and 9EVX pairs used the same
test seed for group training. The 9KAY pair used the production defaults.
All four comparisons passed. A separate unseeded 9KAY timing pair chose
α = 0.2 in v28 and 0.1 in RHBM. These runs had identical Joint points and
different group posteriors. Replaying both trainers with seed 314159 on that
pair matched all 167 groups. Production group training retains its random
sampling.

The final `-j 1` rerun used fresh databases for all four cases. All point
bytes and parent digests passed again. The 8DQV and 9EVX group results
matched with the production defaults. The 9KAY and 7UUR posteriors differed
under independent sampling and matched with seed 314159 for both test
trainers. The v28 imports and classifier comparisons below were repeated
with the final schema.

## Element prediction

For all 11,953 Output atoms, the binary64 geometry and signal values and
all nine classifier inputs from `DecodeElementFeatures` matched across the
original executable, unannotated Joint records and RHBM records. This check
used hexadecimal floating-point output from `PrepareClassificationFeatures`.
The remaining four certified points were Buffer atoms.

The 9KAY baseline prediction CSV matched the v14 fixture from the v28
archive, the imported v29 Joint database, the native Joint result and
the RHBM result. Read-only import of all four archives preserved their file
digests, run IDs and component states. The resulting geometry rows, masks,
support fingerprints and observation BLOBs matched native Joint runs.

The [9KAY release validator](../../tests/integration/validate_sensitivity_9kay.py)
passed for seeds 188 through 192. All 51 predictions matched the frozen CSV
digests and all 66 summary rows passed. Conditional and end-to-end R were
both 0.920631495. All 51 runs were available under both donor policies.

## Build and integration

Two fresh Release builds passed all 29 CTest entries each. One enabled ROOT
and experimental commands. The other disabled both. The regression build
with experimental commands enabled and ROOT disabled also passed all 29
entries. The installed C++ consumer, Python workflow, CLI and geometry
importer passed for both fresh builds. The repository guards and all
10 optional map filter tests passed. The integration tests check that RHBM
makes zero calls to InitialStage and the solver. They cover relabeling,
failed qualification, source mismatch, file relocation, transaction rollback
and unavailable reconstruction after a previous successful publication.

## 9KAY resource measurements

The table gives the median of three paired `-j 1` runs on the same map.
Each run created fresh databases. The old command and the two split
commands ran sequentially. Coordinate sensitivity ran concurrently and
the first pair overlapped a build. Treat these as local costs, with
variation from system load and filesystem caching.

| Command | Wall time (s) | Peak RSS (MiB) | Database (MiB) | Disk read (MiB) | Disk written (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: |
| v28 full | 79.89 | 1,243.52 | 111.32 | 219.07 | 111.59 |
| Joint | 75.08 | 845.30 | 45.70 | 220.93 | 45.84 |
| RHBM | 9.12 | 1,493.30 | 112.75 | 219.01 | 113.07 |
| Both split commands | 84.20 | 1,493.30 | 158.45 | 439.94 | 158.91 |

Wall time uses a monotonic clock. RSS uses `wait4`. Disk counters use
macOS `proc_pid_rusage` and depend on cache state. Each paired total uses
the larger peak RSS and the sums of the other measurements before taking
the median. Joint alone reduced elapsed time and storage. Running both
steps took 4.31 seconds longer than the v28 median and retained two files.

The 172,839 Original observations used 1,382,712 bytes in three binary
chunks. Joint publication including transactional readback took 0.98 s.
The RHBM map check, reread and normalization took 2.25 s, support rebuild
and comparison took 0.26 s, and publication including readback took 2.67 s.
The debug log at `-v 4` reports these phases.

An isolated `-j 4` check used four initialization workers. A single pair
measured 76.22 s and 1,658.06 MiB peak RSS for v28, 72.95 s and 846.47 MiB
for Joint, and 8.97 s and 1,521.58 MiB for RHBM. The two commands together
took 81.92 s. Their combined disk counters were 437.95 MiB read and
158.91 MiB written, compared with 219.07 MiB read and 111.59 MiB written
for the old run. Database sizes matched the single-worker measurements.

The full `-j 1` coordinate sensitivity command took 4,945.57 s with a
1,130.58 MiB peak RSS. It read the existing Joint database and published
525,090 bytes of reports without writing databases for perturbations.
The last five-second sample of the main process recorded 720.16 MiB read
and 0.33 MiB written. Those counters exclude child processes, including
the Python helper that writes temporary coordinate files and the plot.
