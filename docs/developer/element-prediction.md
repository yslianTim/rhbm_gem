# Element Prediction

## Feature and inference contract

`PrepareClassificationFeatures` constructs two Local Geometry Features from the complete finite non-hydrogen atomic model and three Integrated Own Signal Features from the numerically certified JointStage point estimates `A`, `τ` and `C`. Eligible accepted Output and Buffer points supply the run-local medians. GroupingStage group estimates are outside this contract. Prediction targets are the requested stored non-hydrogen Output serials.

| Position | Feature | Definition |
|---|---|---|
| 1 | Normalized Neighbor Distance Sum | Sum of distances to other atoms within 2 Å, divided by 2 Å after frozen decimal decoding. |
| 2 | Closest Neighbor Distance | Distance to the closest other atom, in Å. |
| 3 | Relative Integrated Magnitude | `M / median(M)`, where `M = I_G + abs(I_C)`. |
| 4 | Relative Width | `τ / median(τ)`. |
| 5 | Signed Integrated Charge Fraction | `I_C / M`. |

`I_G` is the Gaussian integral and `I_C` is the signed charge-kernel integral, both over the 1 Å sphere centered on the atom. Training and inference use the same frozen decimal decoding and order for the five-dimensional vector. The model fits frozen Robust MAD scalers directly on all five decoded reference columns and reuses those scalers for calibration and inference. Each active column uses its reference median and 1.482602218505602 times its median absolute deviation. The binary64 implementation preserves median endpoints and exponent normalization, uses positive deviations when MAD is zero, and treats constant columns as inactive.

For experimental map fitting, JCE uses a common Gaussian and charge-kernel model for every non-hydrogen atom. The fitting objective has no non-hydrogen element-specific amplitude, width or charge priors or scattering-factor model. Non-hydrogen membership defines the estimation population, and atomic coordinates are structural inputs. The resulting Local Geometry Features can reflect chemical geometry imposed during structure refinement. `map_simulation` can use element-dependent physical models when generating a map. That is a separate operation from JCE fitting. Known element labels are used for supervised reference training, calibration and optional post-inference evaluation. Query features use non-hydrogen membership, coordinates and accepted point estimates.

`ElementClassifier` searches the two-dimensional Geometry View index for 30 candidates and retains 15 after reranking by equal-weight squared Euclidean distance in the five-dimensional Integrated View. Votes are adjusted with the frozen empirical CNO prior raised to exponent 0.5. Reference ties follow accession and atom serial order. Voting ties follow C, N, O order.

## Rejection and score contracts

`OpenSetRejection` searches the complete standardized reference population for each class. Integrated nonconformity is the nearest squared distance. Geometry nonconformity is the mean of the 15 nearest squared distances, summed in ascending order. Both use the same fitted coordinate space as the classifier.

For class and view with sorted calibration values \(s_1,\ldots,s_n\), the cutoff is the observed order statistic \(s_{\lceil(1-\alpha)n\rceil}\). The Integrated view uses \(\alpha=0.035\) and the Geometry view uses \(\alpha=0.01\). A class is compatible when both nonconformities are at or below their cutoffs. The original candidate becomes Predicted if compatible. A nonempty compatible set without the candidate yields Ambiguous, and an empty set yields Unknown. Missing Geometry or Own Signal yields Unavailable.

The published compatibility for each class is the smaller view value \(t/(t+a)\), where \(a\) is the observed score and \(t\) the cutoff. The value for a zero score and zero cutoff is 0.5. The decision uses the raw score and cutoff so equality at the boundary is accepted. Compatibility is diagnostic and supplies the acceptance report’s AUROC and OSCR rankings. It has no probability or nominal coverage interpretation.

## Model artifact and reproducibility

`element_prediction_v4.json` is installed under `share/RHBM_GEM/models`. The artifact provides CNO class order, sorted identities and training provenance, one Integrated reference state with its Geometry projection, both view cutoffs and support, and calibration provenance. Scientific state is encoded as binary64 hexadecimal bits. The payload SHA-256 covers the parsed, compact serialized artifact excluding the digest field. The bundled model additionally has a pinned SHA-256 for the complete file. Fitted artifacts use format 4 and feature contract `local-geometry-integrated-own-signal-mad-v1`. This contract fixes the feature definitions, frozen decimal decoding, ordering and MAD preprocessing. Models with an older format or a different `geometry_candidates` setting require retraining with the current `element_model_training` command. Each CNO class must have at least 15 references, so the minimum total is 45.

The bundled model uses seven qualified apoferritin reconstructions from 1.19 to
1.76 Å. Training requires a nominal EMDB resolution better than 2.0 Å,
documented depositor unsharpened or EMDB VA Raw Map provenance, complete
production JCE qualification, and every expected finite CNO reference.
Training uses the selected map without additional project filtering, sharpening,
masking or denoising.
[General JCE map selection policy](commands/potential_analysis.md#unsharpened-map-selection-policy)

Copy the [training manifest](../../resources/models/element_prediction_training.json)
to a working directory. Place the SQLite v28 snapshots in its relative
analysis directory. Use the map and model fingerprints, selected chains and
model keys in the [acceptance evidence](element-prediction-acceptance.json).
The snapshots use the complete stored non-hydrogen Output scope. Use 7N8O A,B
for Integrated calibration and 6V21 A,Y for Geometry calibration. Run
`element_model_training --training-manifest element_prediction_training.json -o fitted -j 4`
to regenerate the bundled model.

## Reporting and acceptance

`ClassificationEvaluation` uses a 4 × 6 confusion matrix with ground truth C, N, O, Other and output C, N, O, Unknown, Ambiguous, Unavailable. The logger includes every legal ground-truth label in its denominator. The production CLI, public C++ request and Python binding all call the same command and classifier.

Output metadata format 3 records model and CSV integrity, cutoffs, provenance, count and timing data. The `classifier` object identifies the feature groups as `local-geometry-with-normalized-distance-sum` and `integrated-jce-own-signal`. Its `feature_names` array lists the five feature identifiers in the order above. The top-level `feature_contract` field identifies the serialized contract of the fitted model.

The fixed protein benchmark was used for policy selection and production acceptance. 8TO5 supplies a separate phycobilisome transfer case outside the apoferritin reference family. See the [acceptance report](element-prediction-acceptance.md) for gates, counts, reproducibility and the scope of the transfer evidence.
