# Element prediction

`element_prediction` predicts the closed classes C, N, O and S from a read-only
SQLite v28 snapshot. The default fitted model has 12,426 references from
eight Apoferritin reconstructions. The caller explicitly authorizes the class
scope. The existing non-hydrogen mask and persisted Output identities define
eligible targets. Atom names and residues are carried into result identifiers.
Query element labels never participate in preprocessing, neighbor search,
voting or selection within the non-hydrogen scope.

## Feature preparation

`PrepareClassificationFeatures` joins persisted Output targets to the model by
canonical serial. It builds the geometry tree from all finite non-hydrogen
coordinates, including unselected chains and elements outside CNOS.
`FindLocalGeometry` supplies F1 in the order sum of other-atom distances within
2 Å, then nearest other-atom distance.

The Joint adapter checks selection and contributor roles, normalization and
solver provenance, qualification evidence and run identity. For accepted
Output targets it cross-checks the published points against the accepted
components. `JointSignalFeatures` uses the accepted component state and
the canonical 1 Å sphere integration. The Gaussian and signed charge integrals
are `I_G` and `I_C`. With `M = I_G + abs(I_C)`, Y5 has the order
`M / median(M)`, `τ / median(τ)`, `I_C / M`. The complete accepted Output
and Buffer population supplies the run-local medians. Width-bound points are
eligible and Fixed Halo is excluded from both medians. The signed charge,
finite-value, zero-denominator, midpoint and underflow behavior are preserved.

## Model and inference

`FittedClassificationModel` validates the versioned JSON contract for both
bundled and custom files. The bundled loader verifies the compiled SHA-256
before parsing and checks the official inventory and class counts. The custom
loader checks the inventory, derives class counts and verifies empirical priors.
The SHA-256 in prediction metadata identifies the exact bytes parsed.
There are distinct full Geometry, qualified
Geometry and integrated states. Each has its own scaler, priors and matrix.
All three matrices map to the same strictly ordered accession and serial
inventory. The active integrated layout is the compact projection of
indices 0, 1, 4, 5 and 6.

The file stores IEEE-754 binary64 as 16 hexadecimal digits per value, retaining
the sign of zero. Reference coordinates are standardized and unweighted.
Inference preserves the frozen Boost.JSON decimal decoding at the feature
boundary. It applies the magnitude asinh anchor and binary64 MAD parameters
from the appropriate fitted state. These parameters come from the model and
the run-local physical medians come from the query snapshot.

`ElementClassifier` searches the qualified Geometry population exactly for the
nearest 51, then reranks those candidates by weighted squared distance in the
integrated state. Each coordinate gap is multiplied by its packed scale before
squaring. Geometry has weight 1 and Signal weight 0.1. Ranking ties use reference
accession and serial. Fifteen uniform votes use log-domain empirical prior
correction with α = 0.5. Equal scores use class order.

The full Geometry state uses the same 15 votes and α = 0.5 for the frozen
availability reasons `query-signal-unavailable`, `missing-geometry-candidate`,
`insufficient-eligible-geometry-candidates` and `missing-training-class`.
The bundled model itself requires all classes and complete reference storage.
Missing Geometry produces an unavailable row. Invalid fitted state,
incompatible Joint provenance and numerical integrity failures terminate the
command before publication.

Parallel prediction partitions query rows while preserving canonical order.
The immutable reference data is shared and each row has its own candidate
workspace. Timings for concurrent inference stages sum worker time. CSV and
JSON are staged together, with the checksum-bearing sidecar published last.

## Training and evaluation

`ClassificationModelTrainer` prepares features separately for each SQLite
snapshot and pools only labeled Output atoms with both F1 and Y5. It orders the
reference population by source ID and serial. It fits the magnitude asinh
anchor from the median relative magnitude, then fits MAD scalers in binary64
and estimates empirical class priors. The three states share the qualified
reference inventory. The artifact stores the source selection, Joint run
identity, available model and map fingerprints, and qualification counts.
Format v2 adds an explicit MAD activity bit for constant training columns.
Inactive columns contribute zero after scaling. Format v1 remains readable.

`ClassificationEvaluation` builds its confusion matrix only from valid CNOS
reference labels paired with valid predictions. Coverage and effective
accuracy use all requested CNOS-labeled atoms as their denominator. The command
reads the labels only after classification and reports undefined ratios as
`N/A`. During evaluation, training source provenance and reference serials
identify shared structures and overlapping targets.

## Official training and independent validation inventories

Use the unsharpened experimental maps listed below. The chain selection applies
when generating each SQLite snapshot with `potential_analysis`. It defines the
Joint Output population and normalization, which matters when reusing an
existing snapshot.

| Role | PDB | EMDB | Output chains |
| --- | --- | --- | --- |
| Official apoferritin training | 8RQB | EMD-19436 | A, CB |
| Official apoferritin training | 7A6A | EMD-11668 | A, EB |
| Official apoferritin training | 6Z6U | EMD-11103 | A, YA |
| Official apoferritin training | 7A6B | EMD-11669 | A, EB |
| Official apoferritin training | 6Z9E | EMD-11121 | A, FB |
| Official apoferritin training | 6Z9F | EMD-11122 | A, EB |
| Official apoferritin training | 7KOD | EMD-22972 | A, Y |
| Official apoferritin training | 7VD8 | EMD-31910 | A, PM |
| Protein validation | 8DQV | EMD-27661 | A, B, U, V |
| Protein validation | 9EVX | EMD-50019 | A, B |
| Protein validation | 6CVM | EMD-7770 | A, Y |

Verify saved model and map SHA-256 values and Output chain selections before
reusing snapshots. Train only on the eight apoferritin sources. Evaluate the
resulting artifact and bundled model on the three protein snapshots with
`element_prediction --evaluate-labels`. Record the artifact digest, coverage
and per-class scores alongside multiclass accuracy and balanced accuracy.

## Resource layout and correctness checks

The model is installed under `share/RHBM_GEM/models/element_prediction_v1.json`
by default. Build-tree executables use the same relative layout. Resource
lookup starts at the executable or linked library, so the install prefix can
move as a unit. Each prediction only requires the fitted model and query
snapshot. The model records PDB and EMDB accession attribution, selected
training chains and input fingerprints. Cite the original depositors when
using results from these data. [wwPDB usage policy](https://www.wwpdb.org/about/usage-policies)
[EMDB data usage](https://www.ebi.ac.uk/emdb/faq)

The classifier and shared feature tests cover F1 and signed Joint integration,
artifact validation, the frozen input encoding, exact distances and tie handling,
the integrated and full Geometry branches, worker consistency, scope
authorization, database read-only behavior and result publication. The
production migration matched 22,637 previously fixed CNOS predictions on
8DQV, 9EVX and 6CVM with 100% integrated coverage. The minimum balanced accuracy
was 97.73% and the minimum accuracy was 98.64%. These measures describe the
benchmark used during policy selection. Sulfur precision was 71.43% on that
benchmark. The [user guide](/docs/user/command/element_prediction.md) describes
the supported scope and output.
