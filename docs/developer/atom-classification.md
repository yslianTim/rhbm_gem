# Atom classification contract

The production command `atom_classification` applies the frozen B5 model to
persisted Joint analysis. The command opens the analysis database read-only and
publishes predictions in CSV with JSON provenance. Class order is C, N, O, S.
The caller authorizes the closed-set assumption with `--assume-cnos` and can
restrict the persisted non-hydrogen Output scope by canonical atom serial.
Target labels, atom names, and residues have no role in prediction. Hydrogen
exclusion uses the existing Model scope.

F1 takes the sum of other-atom distances within 2 Å and the nearest other-atom
distance from the full finite non-hydrogen coordinate context. The Joint signal
uses the canonical 1 Å sphere integration for the Gaussian and signed charge
contributions. With `M = I_G + abs(I_C)`, Y5 consists of `M / median(M)`,
`τ / median(τ)`, and `I_C / M`. The valid, complete accepted Output and
Buffer population supplies the medians for the entire run. Width-bound points
remain eligible. Fixed Halo contributes only to the persisted Joint context.

Each frozen state owns its preprocessing and references. The qualified F1 state
selects exactly 51 candidates. The integrated F1 and Y5 state ranks these using
the frozen packed scales at active layout indices 0, 1, 4, 5, 6. Metric weights
are 1 for geometry and 0.1 for signal. Distance ties use accession and canonical
serial order. The nearest 15 vote uniformly, with log-domain empirical prior
adjustment at α = 0.5. Score ties use class order. The scores express the
decision rule and carry no calibration guarantee.

The full F1 state supplies the same-k, same-α geometry fallback for
`query-signal-unavailable`, `missing-geometry-candidate`,
`insufficient-eligible-geometry-candidates`, or `missing-training-class`.
Invalid fitted state and inconsistent Joint evidence fail validation. A
target with unavailable geometry remains in the result with an unavailable
status.

The portable artifact ships all 12,426 rows from the eight frozen TD-U8
reconstructions. Migration acceptance uses the fixed VD-U3 snapshots and the
locked 22,637 validation serials. Evaluation joins reference labels after
inference. The migration gate compares feature values, neighborhoods, votes,
scores, branches, predictions, and exact confusion counts.
