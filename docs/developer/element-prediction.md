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

`ElementClassifier` searches the two-dimensional Geometry View index for 30 candidates and retains 15 after reranking by equal-weight squared Euclidean distance in the five-dimensional Integrated View. The 15 neighbors vote with equal weights. Each class vote proportion is divided by its frozen empirical CNO prior raised to exponent 0.5. Reference ties follow accession and atom serial order. Voting ties follow C, N, O order.

## Rejection and score contracts

The bundled model uses **Integrated Class-conditional Weighted Empirical Quantile Rejection**. For each CNO class, its Integrated nonconformity is the minimum squared Euclidean distance over the complete same-class reference population in the frozen five-dimensional coordinate space. The Geometry candidate list is used for voting only.

Each calibration reconstruction supplies its own run-local signal medians before transformation by the frozen reference MAD scaler. For each class, assign each reconstruction equal mass within its family, and give each family equal mass in the mixture. A reconstruction in a family of size \(m\) among \(F\) families assigns each of its \(n_e\) class-\(e\) scores mass \(1/(F m n_e)\). The cutoff is the smallest observed score whose cumulative mass reaches \(19/20\) at common \(\alpha=0.05\). Exact integer mass comparison preserves a step at exactly 95%. Tied scores share the same CDF step. Each source must have positive support for all three classes.

The six β-galactosidase reconstructions each contribute 1/6 of the class-specific calibration mass.

| Class | 43LS | 8RI8 | 6X1Q | 6CVM | 9HKI | 6DRV | Cutoff |
|---|---:|---:|---:|---:|---:|---:|---:|
| C | 5,139 | 5,166 | 5,078 | 5,198 | 5,184 | 5,199 | 0.43205189081279716 |
| N | 1,437 | 1,443 | 1,412 | 1,450 | 1,450 | 1,454 | 0.7212343527700477 |
| O | 1,873 | 1,776 | 2,375 | 2,572 | 2,512 | 1,529 | 0.6750258225281478 |

An element is compatible if its observed distance is at or below its cutoff. A compatible voting candidate yields Predicted. A nonempty compatible set with an incompatible candidate yields Ambiguous. An empty set yields Unknown. Missing Geometry or Own Signal yields Unavailable. The class compatibility value \(q/(q+D)\) equals 0.5 when the cutoff and distance are both zero. AUROC ranks by maximum class compatibility. OSCR ranks by candidate-class compatibility. These values describe cutoff-relative distances and have no probability or nominal coverage interpretation.

## Model artifact and reproducibility

The default `atom-cno-open-set-v7` artifact is installed as `share/RHBM_GEM/models/element_prediction_v7.json`. Format 6 records the weighted-quantile method, family weighting policy, common α and three cutoffs. Its source provenance includes each family, class support and effective weight as `1 / weight_denominator`. It retains ordered identities, frozen MAD coordinates and priors, and uniform voting. Scientific values use hexadecimal binary64 encoding. The payload SHA-256 covers the compact serialization without the digest field. The bundled model additionally pins the complete file SHA-256. Custom training requires at least 30 references in total and representation of every CNO class.

Custom models use the same format 6 contract and load through `--element-model-file`. A single calibration source receives the full weight and uses the same 95% empirical CDF.

Training uses 28 qualified Apoferritin reconstructions and all 41,798 CNO references (24,770 C, 6,928 N, and 10,100 O). Their nominal EMDB resolutions span 1.09–2.08 Å. The population includes 24 original VA Raw Maps, two resolution-matched VA Raw LPF maps, and two depositor unsharpened maps. The resolution span describes the training data.

Prefer an author-provided unsharpened map, then VA Raw. Use qualified raw data as supplied. Resolution-matched LPF is used only when warranted by signal quality and followed by full JCE qualification. Apply it once and preserve the original maps. The training policy does not add sharpening, masking, or resampling. [JCE map selection policy](commands/potential_analysis.md#unsharpened-map-selection-policy)

Copy the [training manifest](../../resources/models/element_prediction_training.json) to a working directory, with the specified read-only SQLite v28 snapshots in its relative `analysis/` subdirectory. The manifest pins snapshot digests, Joint run IDs, and qualified support, including the corrected 22FX snapshot. Rebuild with `RHBM-GEM element_model_training --training-manifest element_prediction_training.json -o fitted -j 4`. Training also emits a sidecar of sorted per-source CNO calibration scores keyed to the artifact's payload digest. [Published calibration scores](../../resources/models/element_prediction_v7_calibration_scores.json) · [Training and validation provenance](element-prediction-acceptance.json)

## Reporting and acceptance

`ClassificationEvaluation` uses a 4 × 6 confusion matrix with ground truth C, N, O, Other and output C, N, O, Unknown, Ambiguous, Unavailable. After prediction, `--evaluate-labels` partitions the emitted targets using `AtomObject::IsMainChainAtom()`. The predicate recognizes protein and nucleic-acid backbone spots. Side-chain is the complement of Main-chain within the requested targets. All three tables use the same label exclusions and evaluator. The two subgroup matrices sum cell by cell to the overall matrix. Each subgroup's rates use its own denominators. The production CLI, public C++ request and Python binding all call the same command and classifier.

Output metadata format 4 records model and CSV integrity, cutoffs, provenance, count and timing data. The `classifier` object identifies the feature groups as `local-geometry-with-normalized-distance-sum` and `integrated-jce-own-signal`. Its `feature_names` array lists the five feature identifiers in the order above. The top-level `feature_contract` field identifies the serialized contract of the fitted model.

The v7 policy fixes α and the six-source β-galactosidase calibration before evaluation. The fixed VA Raw benchmarks are 8DQV and 7UUR from Huc hydrogenase and 9EVX from Photosystem II. Training uses Apoferritin. Calibration, validation and training use distinct protein families. Unknown false acceptance and per-element recall depend on the query population. [Acceptance results and dataset relationships](element-prediction-acceptance.md)
