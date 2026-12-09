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

The bundled model uses **Integrated Class-conditional Empirical Quantile Rejection** (整合特徵類別條件式經驗分位數拒絕法). For each CNO class, its Integrated nonconformity is the minimum squared Euclidean distance over the complete same-class reference population in the frozen five-dimensional coordinate space. The Geometry candidate list is used for voting only.

For each class, use the nearest same-class calibration distances sorted as \(d_1,\ldots,d_n\). The cutoff is the observed order statistic \(d_{\lceil(1-\alpha)n\rceil}\) with a one-based rank, a common binary64 \(0\leq\alpha<1\), and positive support in every class. Duplicate scores retain their rank positions. The official calibration source is the unsharpened 7N8O reconstruction, chains A and B, and the common α is **0.05543352657129569**.

| Class | 7N8O support | Rank | Cutoff |
|---|---:|---:|---:|
| C | 4,288 | 4,051 | 1.0423551502606312 |
| N | 1,087 | 1,027 | 1.2811968315141224 |
| O | 1,156 | 1,092 | 1.5731369749127964 |

An element is compatible if its observed distance is at or below its cutoff. A compatible voting candidate yields Predicted. A nonempty compatible set with an incompatible candidate yields Ambiguous. An empty set yields Unknown. Missing Geometry or Own Signal yields Unavailable. The class compatibility value \(q/(q+D)\) equals 0.5 when the cutoff and distance are both zero. AUROC ranks by maximum class compatibility. OSCR ranks by candidate-class compatibility. These values describe cutoff-relative distances and have no probability or nominal coverage interpretation.

## Model artifact and reproducibility

The default `atom-cno-open-set-v5` artifact is installed as `share/RHBM_GEM/models/element_prediction_v5.json`. Format 5 records the rejection method, common α, single calibration provenance entry, per-class supports and ranks, three cutoffs, uniform voting, ordered reference identities, and frozen MAD coordinates and priors. Scientific values use hexadecimal binary64 encoding. The payload SHA-256 covers the compact serialization without the digest field. The bundled model additionally pins the complete file SHA-256. Custom training requires at least 30 references in total and representation of every CNO class.

Format 4 remains loadable with `--element-model-file`, including the installed `element_prediction_v4.json`. Format 4 uses the legacy Dual-view Class-conditional Empirical Quantile Intersection and its original Geometry 15-NN mean-distance and Integrated 1-NN cutoffs. Format 5 training and prediction use only Integrated rejection.

Training uses 28 qualified Apoferritin reconstructions and all 41,798 CNO references (24,770 C, 6,928 N, and 10,100 O). Their nominal EMDB resolutions span 1.09–2.08 Å. The population includes 24 original VA Raw Maps, two resolution-matched VA Raw LPF maps, and two depositor unsharpened maps. The resolution span describes the training data.

Prefer an author-provided unsharpened map, then VA Raw. Use qualified raw data as supplied. Resolution-matched LPF is used only when warranted by signal quality and followed by full JCE qualification. Apply it once and preserve the original maps. The training policy does not add sharpening, masking, or resampling. [JCE map selection policy](commands/potential_analysis.md#unsharpened-map-selection-policy)

Copy the [training manifest](../../resources/models/element_prediction_training.json) to a working directory, with the specified read-only SQLite v28 snapshots in its relative `analysis/` subdirectory. The manifest pins snapshot digests, Joint run IDs, and qualified support, including the corrected 22FX snapshot. Rebuild with `RHBM-GEM element_model_training --training-manifest element_prediction_training.json -o fitted -j 4`. [Training and validation provenance](element-prediction-acceptance.json)

## Reporting and acceptance

`ClassificationEvaluation` uses a 4 × 6 confusion matrix with ground truth C, N, O, Other and output C, N, O, Unknown, Ambiguous, Unavailable. The logger includes every legal ground-truth label in its denominator. The production CLI, public C++ request and Python binding all call the same command and classifier.

Output metadata format 4 records model and CSV integrity, cutoffs, provenance, count and timing data. The `classifier` object identifies the feature groups as `local-geometry-with-normalized-distance-sum` and `integrated-jce-own-signal`. Its `feature_names` array lists the five feature identifiers in the order above. The legacy model retains output metadata format 3 and its Geometry rejection columns. The top-level `feature_contract` field identifies the serialized contract of the fitted model.

The common α was selected using 18 held-out Apoferritin reconstruction families and three cross-protein development sources (6DRV, 8B0X, 9E0J). The model was frozen before evaluation on the three fixed benchmarks (8DQV, 6CVM, 9EVX). 8TO5 is reported independently as a phycobilisome transfer case. Unknown false acceptance and per-element recall depend on the query population. See the [acceptance report](element-prediction-acceptance.md) for gates, counts, reproducibility and the scope of the transfer evidence.
