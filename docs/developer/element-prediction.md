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

`ElementClassifier` uses a single exact five-dimensional search over the entire reference population. It keeps the 15 lowest squared Euclidean distances, with equal weight on every standardized feature. The 15 neighbors vote with equal weights. Each class vote proportion is divided by its frozen empirical CNO prior raised to exponent 0.5. Reference ties follow accession and atom serial order. Voting ties follow C, N, O order.

## Rejection and score contracts

The bundled model uses **Integrated Class-conditional Weighted Empirical Quantile Rejection**. For each CNO class, its Integrated nonconformity is the minimum squared Euclidean distance over the complete same-class reference population in the frozen five-dimensional coordinate space. This search is independent of the 15 voting neighbors.

During training, each reconstruction supplies its own run-local signal medians. A single Robust MAD scaler fitted on all references defines the coordinates used for calibration and prediction. Leave-one-reconstruction-out (LORO) calibration scores each training atom once. For atom \(i\) of class \(y_i\) from reconstruction \(g_i\), the score is \(\min_{j:y_j=y_i,\,g_j\ne g_i} \sum_{k=1}^{5}(z_{ik}-z_{jk})^2\). The trainer partitions the frozen coordinates by reconstruction and class for an exact scan. Inference restores all references.

Only the calibration ECDF uses family weights. For each class, assign each reconstruction equal mass within its family, and give each family equal mass in the mixture. A reconstruction in a family of size \(m\) among \(F\) families assigns each of its \(n_e\) class-\(e\) scores mass \(1/(F m n_e)\). The cutoff is the smallest observed score whose cumulative mass reaches \(19/20\) at common \(\alpha=0.05\). Exact integer mass comparison preserves a step at exactly 95%. Tied scores share the same CDF step. Each source must have positive support for all three classes.

The bundled ECDF gives each Apoferritin reconstruction weight 1/56 and each β-galactosidase reconstruction weight 1/12. LORO excludes the query map while retaining related reconstructions. The shared scaler and these correlations preclude a guarantee of 95% coverage on new families.

| Class | Apoferritin | β-galactosidase | LORO scores | Cutoff |
|---|---:|---:|---:|---:|
| C | 24,770 | 30,964 | 55,734 | 0.12536494925533892 |
| N | 6,928 | 8,646 | 15,574 | 0.22341142454375382 |
| O | 10,100 | 12,637 | 22,737 | 0.263292174285965 |

An element is compatible if its observed distance is at or below its cutoff. A compatible voting candidate yields Predicted. A nonempty compatible set with an incompatible candidate yields Ambiguous. An empty set yields Unknown. Missing Geometry or Own Signal yields Unavailable. The class compatibility value \(q/(q+D)\) equals 0.5 when the cutoff and distance are both zero. AUROC ranks by maximum class compatibility. OSCR ranks by candidate-class compatibility. These values describe cutoff-relative distances and have no probability or nominal coverage interpretation.

## Model artifact and reproducibility

The default `atom-cno-open-set-v9` artifact is installed as `share/RHBM_GEM/models/element_prediction_v9.json`. Format 8 requires `dimensions=5`, `neighbors=15`, `candidate_pool=all-references` and `search=exact-squared-distance`. It records the weighted-quantile rejection method, `rejection.calibration_method` set to `leave-one-reconstruction-out`, family weighting, common α and three cutoffs. Each entry in `provenance.training_sources` supplies both reference and score provenance, including family, class support and weight as `1 / weight_denominator`. The loader matches per-source support to ordered reference identities and total score support to class counts. Fitted coordinates, MAD parameters and priors use hexadecimal binary64 encoding. The payload SHA-256 covers the compact serialization without the digest field. The bundled model additionally pins the complete file SHA-256.

Custom models load through `--element-model-file`. Retrain older formats with the [training command](../user/command/element_model_training.md). Training requires at least 15 qualified references across at least two distinct reconstructions. Every source must have a unique ID, Joint run and map SHA-256, a nonempty family and at least one qualified atom of each class.

The 34 reconstructions supply 94,045 references at nominal EMDB resolutions of 1.09–2.20 Å. The population includes 28 original VA Raw Maps, two resolution-matched VA Raw LPF maps and four depositor unsharpened maps.

Prefer an author-provided unsharpened map, then VA Raw. Use qualified raw data as supplied. Resolution-matched LPF is used only when warranted by signal quality and followed by full JCE qualification. Apply it once and preserve the original maps. The training policy does not add sharpening, masking, or resampling. [JCE map selection policy](commands/potential_analysis.md#unsharpened-map-selection-policy)

Copy the [training manifest](../../resources/models/element_prediction_training.json) to a working directory, with the specified read-only SQLite v28 snapshots in its relative `analysis/` subdirectory. The manifest pins snapshot digests, Joint run IDs, and qualified support, including the corrected 22FX snapshot. Rebuild with `RHBM-GEM element_model_training --training-manifest element_prediction_training.json -o fitted -j 4`. Training also emits a sidecar of sorted per-source CNO calibration scores keyed to the artifact's payload digest. [Published calibration scores](../../resources/models/element_prediction_v9_calibration_scores.json) · [Training and validation provenance](element-prediction-acceptance.json)

## Reporting and acceptance

`ClassificationEvaluation` uses a 4 × 6 confusion matrix with ground truth C, N, O, Other and output C, N, O, Unknown, Ambiguous, Unavailable. After prediction, `--evaluate-labels` partitions the emitted targets using `AtomObject::IsMainChainAtom()`. The predicate recognizes protein and nucleic-acid backbone spots. Side-chain is the complement of Main-chain within the requested targets. All three tables use the same label exclusions and evaluator. The two subgroup matrices sum cell by cell to the overall matrix. Each subgroup's rates use its own denominators. The production CLI, public C++ request and Python binding all call the same command and classifier.

Output metadata format 4 records model and CSV integrity, cutoffs, provenance, count and timing data. The integrated neighbor search time is recorded in `seconds.integrated_search_worker_sum`. The `classifier` object identifies the feature groups as `local-geometry-with-normalized-distance-sum` and `integrated-jce-own-signal`. Its `feature_names` array lists the five feature identifiers in the order above. The top-level `feature_contract` field identifies the serialized contract of the fitted model.

The v9 artifact was migrated from v8 by changing the voting search policy, version and digests. The references, identities, fitted state, priors, LORO distributions and rejection cutoffs are identical. The training manifest changes only the requested model version. The calibration score file changes only its payload link.

The v9 policy fixes the training population, LORO method and α before prediction. The fixed VA Raw regression benchmarks are 8DQV and 7UUR from Huc hydrogenase and 9EVX from Photosystem II. These families remain outside training. Repeated use for model comparison limits interpretation as a blind test. [Acceptance results and dataset relationships](element-prediction-acceptance.md)
