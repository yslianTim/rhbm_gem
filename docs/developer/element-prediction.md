# Element Prediction

## Feature and inference contract

`PrepareClassificationFeatures` assembles F1 Geometry from the full finite non-hydrogen model and Y5 Own Signal from the stored accepted Joint result. Eligible Output and Buffer atoms contribute to the existing Joint normalization, regardless of classification label. Prediction targets are the requested stored non-hydrogen Output serials. Ground-truth labels are read by evaluation after inference. JCE and upstream source preparation may use element-specific physical inputs, and hydrogen eligibility is part of the shared feature contract.

`DecodeElementFeatures` applies the frozen decimal round-trip before dividing the Geometry distance sum by the fixed 2 Å radius. Nearest-neighbor distance stays in angstroms. The five features are the dimensionless sum, closest distance, relative integrated magnitude, relative width and signed integrated charge fraction. Training and inference share this decoding and use the fitted asinh magnitude anchor and MAD scalers.

`ElementClassifier` searches the two-dimensional Geometry index for 51 candidates and reranks the best 15 with equal-weight squared Euclidean distance in all five standardized coordinates. Votes are adjusted with the frozen empirical CNO prior raised to exponent 0.5. Reference ties follow accession and atom serial order. Voting ties follow C, N, O order.

## Rejection and score contracts

`OpenSetRejection` searches the complete standardized reference population for each class. Integrated nonconformity is the nearest squared distance. Geometry nonconformity is the mean of the 15 nearest squared distances, summed in ascending order. Both use the same fitted coordinate space as the classifier.

For class and view with sorted calibration values \(s_1,\ldots,s_n\), the cutoff is the observed order statistic \(s_{\lceil(1-\alpha)n\rceil}\). The Integrated view uses \(\alpha=0.035\) and the Geometry view uses \(\alpha=0.01\). A class is compatible when both nonconformities are at or below their cutoffs. The original candidate becomes Predicted if compatible. A nonempty compatible set without the candidate yields Ambiguous, and an empty set yields Unknown. Missing Geometry or Own Signal yields Unavailable.

The published compatibility for each class is the smaller view value \(t/(t+a)\), where \(a\) is the observed score and \(t\) the cutoff. The value for a zero score and zero cutoff is 0.5. The decision uses the raw score and cutoff so equality at the boundary is accepted. Compatibility is diagnostic and supplies the acceptance report’s AUROC and OSCR rankings. It has no probability or nominal coverage interpretation.

## Model artifact and reproducibility

`element_prediction_v3.json` is installed under `share/RHBM_GEM/models`. The artifact provides CNO class order, sorted identities and training provenance, one Integrated reference state with its Geometry projection, both view cutoffs and support, and calibration provenance. Scientific state is encoded as binary64 hexadecimal bits. The payload SHA-256 covers the parsed, compact serialized artifact excluding the digest field. The bundled model additionally has a pinned SHA-256 for the complete file. The loader requires model format 3 and feature contract `F1N-Y5-v1`.

To reproduce the model, run `element_model_training` with `model_version` set to `atom-cno-open-set-v1`. Use the eight reference reconstructions and separate calibration snapshots in the [acceptance evidence](element-prediction-acceptance.json). Use each listed accession as `source_id`, its matching saved model key, the full stored eligible Output scope and `map_processing: unsharpened` for every entry. Use 7N8O for Integrated calibration and 6V21 for Geometry calibration. The evidence records the Model, Map and SQLite fingerprints and run or reconstruction identities. The manifest format is described in the [training guide](../user/command/element_model_training.md).

## Reporting and acceptance

`ClassificationEvaluation` uses a 4 × 6 confusion matrix with ground truth C, N, O, Other and output C, N, O, Unknown, Ambiguous, Unavailable. The logger includes every legal ground-truth label in its denominator. The production CLI, public C++ request and Python binding all call the same command and classifier. Output metadata format 2 records model and CSV integrity, cutoffs, provenance, count and timing data.

The fixed Protein benchmark was used for policy selection and production acceptance. See the [qualification and acceptance report](element-prediction-acceptance.md) for dataset scope, candidate comparisons and the retained checks.
