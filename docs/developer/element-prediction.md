# Element Prediction

## Feature and inference contract

`PrepareClassificationFeatures` prepares geometry and signal inputs separately. When both are available, `DecodeElementFeatures` combines them into a nine-dimensional vector. Positions 1–4 and 9 describe local geometry using all non-hydrogen atoms with finite coordinates. Positions 5–7 use the numerically certified JointStage point estimates `A`, `τ` and `C` for the atom's own signal. Position 8 uses original map observations for Output atoms.

Eligible accepted Output and Buffer points supply the own-signal medians. GroupingStage group estimates are outside this contract. Prediction targets are the requested stored non-hydrogen Output serials.

| Position | Feature | Definition |
|---|---|---|
| 1 | Normalized Neighbor Distance Sum | Sum of distances to other atoms within 2 Å, divided by 2 Å after frozen decimal decoding. |
| 2 | 4-NN Mean Distance | Arithmetic mean of the distances to the 4 nearest other atoms, in Å. |
| 3 | 3-NN Mean Distance | Arithmetic mean of the distances to the 3 nearest other atoms, in Å. |
| 4 | 2-NN Mean Distance | Arithmetic mean of the distances to the 2 nearest other atoms, in Å. |
| 5 | Relative Integrated Magnitude | `M / median(M)`, where `M = I_G + abs(I_C)`. |
| 6 | Relative Width | `τ / median(τ)`. |
| 7 | Signed Integrated Charge Fraction | `I_C / M`. |
| 8 | Robust Shell Contrast | `(local_median − union_median) / (1.4826 × union_MAD)` |
| 9 | Weighted Angular Cosine Dispersion | Weighted population variance of the cosines between pairs of neighbor directions. |

The shell contains the signed original `map_value` observations at `1 < r ≤ 2 Å` in the stored `original-grid-v3` grid, including samples without a peeled response. The local median uses the target atom’s shell. The union includes the shells of all stored non-hydrogen Output atoms, including non-CNO atoms, and counts each `global_grid_index` once. Buffer and External Halo atoms are excluded. Selecting target serials leaves the union unchanged.

The union MAD is the median absolute deviation of the unique voxel values from their union median. The median can be zero or negative. A zero or nonfinite scale, missing or incomplete 2 Å grids, conflicting voxel values or an empty union make the map signal unavailable for the entire run. An empty local shell or an unrepresentable contrast makes that target unavailable.

All five geometry features use the full finite non-hydrogen model and exclude the target by identity. The 2 Å cutoff applies only to the distance sum. Geometry is unavailable if the target has fewer than four neighbors or if any neighbor coincides with it. Training skips that reference and prediction reports `unavailable`.

For the ninth feature let `d₃` be the third-nearest distance and `h = 1 Å`. For each other atom at distance `rⱼ`, form a unit vector `uⱼ` from the target and compute

```text
tⱼ = clamp((rⱼ − d₃) / h + 0.5, 0, 1)
wⱼ = (1 + cos(π tⱼ)) / 2
cⱼₖ = clamp(uⱼ · uₖ, −1, 1)
bⱼₖ = wⱼ wₖ
μ = Σ bⱼₖ cⱼₖ / Σ bⱼₖ
W = Σ bⱼₖ (cⱼₖ − μ)² / Σ bⱼₖ
```

The sums cover unordered pairs `j < k`. All neighbors inside `d₃ + 0.5 Å` contribute, including ties at the third distance. Weights are one through `d₃ − 0.5 Å`, half at `d₃` and zero from `d₃ + 0.5 Å` outward. The implementation accumulates in serial order and centers the cosines before squaring. A zero variance is valid.

`I_G` is the Gaussian integral and `I_C` is the signed charge-kernel integral, both over the 1 Å sphere centered on the atom. Training and inference use the same frozen decimal decoding and order for the nine-dimensional vector. The model fits frozen Robust MAD scalers directly on all nine decoded reference columns and reuses those scalers for calibration and inference. Each active column uses its reference median and 1.482602218505602 times its median absolute deviation. The binary64 implementation preserves median endpoints and exponent normalization, uses positive deviations when MAD is zero, and treats constant columns as inactive.

For experimental map fitting, JCE uses a common Gaussian and charge-kernel model for every non-hydrogen atom. The fitting objective has no non-hydrogen element-specific amplitude, width or charge priors or scattering-factor model. Non-hydrogen membership defines the estimation population, and atomic coordinates are structural inputs. The resulting Local Geometry Features can reflect chemical geometry imposed during structure refinement. `map_simulation` can use element-dependent physical models when generating a map. That is a separate operation from JCE fitting. Known element labels are used for supervised reference training, calibration and optional post-inference evaluation. Query features use non-hydrogen membership, coordinates, accepted point estimates and original map observations.

`ElementClassifier` runs an exact nine-dimensional search over the entire reference population. It keeps the 15 lowest squared Euclidean distances, weighting all standardized features equally. Equal distances are resolved by source ID and then atom serial.

Each neighbor casts one vote. `AdjustKnnPriors` divides each class vote proportion by the square root of its frozen empirical prior and normalizes the three scores to sum to one. The highest adjusted score determines the candidate. Ties in adjusted scores follow C, N, O order.

## Rejection and score contracts

The bundled model uses **Integrated Class-conditional Pooled Empirical Quantile Rejection**. For each CNO class, its Integrated nonconformity is the minimum squared Euclidean distance over the complete same-class reference population in the frozen nine-dimensional coordinate space. This search is independent of the 15 voting neighbors.

During training, each reconstruction supplies its own run-local signal medians. A single Robust MAD scaler fitted on all references defines the coordinates used for calibration and prediction. Leave-one-reconstruction-out (LORO) calibration scores each training atom once. For atom \(i\) of class \(y_i\) from reconstruction \(g_i\), the score is \(\min_{j:y_j=y_i,\,g_j\ne g_i} \sum_{k=1}^{9}(z_{ik}-z_{jk})^2\). The trainer partitions the frozen coordinates by reconstruction and class for an exact scan. Inference restores all references.

Pool LORO scores separately for each element. Each atom contributes equal mass. At α = 0.02 the cutoff is the observed score of one-based rank ⌈49n/50⌉ in the sorted pool of n scores, without interpolation. Tied scores share the same ECDF step. Each source must have positive support for all three classes.

Larger sources contribute more scores. LORO excludes the query map while retaining related reconstructions. The shared scaler and these correlations preclude a guarantee of 98% coverage on new families.

| Class | Apoferritin | β-galactosidase | LORO scores | Cutoff |
|---|---:|---:|---:|---:|
| C | 24,770 | 30,964 | 55,734 | 0.7451541989539348 |
| N | 6,928 | 8,646 | 15,574 | 1.7406573355432657 |
| O | 10,100 | 12,637 | 22,737 | 1.9285056028947956 |

An element is compatible if its observed distance is at or below its cutoff. A compatible voting candidate yields Predicted. A nonempty compatible set with an incompatible candidate yields Ambiguous. An empty set yields Unknown. Missing geometry, own signal or map signal yields Unavailable. The class compatibility value \(q/(q+D)\) equals 0.5 when the cutoff and distance are both zero. AUROC ranks by maximum class compatibility. OSCR ranks by candidate-class compatibility. These values describe cutoff-relative distances and have no probability or nominal coverage interpretation.

## Model artifact and reproducibility

The default `atom-cno-open-set-v14` artifact is installed as `share/RHBM_GEM/models/element_prediction_v14.json`. Format 13 requires `dimensions=9`, `neighbors=15`, `candidate_pool=all-references` and `search=exact-squared-distance`. It records the empirical-quantile rejection method, `rejection.calibration_method` set to `leave-one-reconstruction-out`, common α and three cutoffs. Each entry in `provenance.training_sources` supplies both reference and score provenance, including class support and optional family metadata. The loader matches per-source support to ordered reference identities and total score support to class counts. Fitted coordinates, MAD parameters and priors use hexadecimal binary64 encoding. The payload SHA-256 covers the compact serialization without the digest field. The bundled model additionally pins the complete file SHA-256.

Custom models load through `--element-model-file`. Retrain older formats with the [training command](../user/command/element_model_training.md). Training requires at least 15 qualified references across at least two distinct reconstructions. Every source must have a unique ID, Joint run and map SHA-256, and at least one qualified atom of each class.

The 34 reconstructions supply 94,045 references at nominal EMDB resolutions of 1.09–2.20 Å. The population includes 28 original VA Raw Maps, two resolution-matched VA Raw LPF maps and four depositor unsharpened maps.

Prefer an author-provided unsharpened map, then VA Raw. Use qualified raw data as supplied. Resolution-matched LPF is used only when warranted by signal quality and followed by full JCE qualification. Apply it once and preserve the original maps. The training policy does not add sharpening, masking, or resampling. [JCE map selection policy](commands/potential_analysis.md#unsharpened-map-selection-policy)

Copy the [training manifest](../../resources/models/element_prediction_training.json) to a working directory, with the specified read-only SQLite v28 snapshots in its relative `analysis/` subdirectory. The manifest pins snapshot digests, Joint run IDs, and qualified support, including the corrected 22FX snapshot. Rebuild with `RHBM-GEM element_model_training --training-manifest element_prediction_training.json -o fitted -j 4`. Training also emits a sidecar of sorted per-source CNO calibration scores keyed to the artifact's payload digest. [Published calibration scores](../../resources/models/element_prediction_v14_calibration_scores.json) · [Training and validation provenance](element-prediction-acceptance.json)

## Reporting and acceptance

`ClassificationEvaluation` uses a 4 × 6 confusion matrix with ground truth C, N, O, Other and output C, N, O, Unknown, Ambiguous, Unavailable. After prediction, `--evaluate-labels` partitions the emitted targets using `AtomObject::IsMainChainAtom()`. The predicate recognizes protein and nucleic-acid backbone spots. Side-chain is the complement of Main-chain within the requested targets. All three tables use the same label exclusions and evaluator. The two subgroup matrices sum cell by cell to the overall matrix. Each subgroup's rates use its own denominators. Per-element metrics are undefined for classes with zero support. The overall Unknown precision still uses all Unknown decisions in the subgroup. The production CLI, public C++ request and Python binding all call the same command and classifier.

Output metadata format 4 records model and CSV integrity, cutoffs, provenance, count and timing data. The integrated neighbor search time is recorded in `seconds.integrated_search_worker_sum`. The `classifier` object identifies the feature groups as `normalized-distance-sum-neighbor-means-and-weighted-angular-cosine-dispersion`, `integrated-jce-own-signal` and `original-grid-v3`. The `joint_population` object records `original_map_union_median_1_2a` and the unscaled `original_map_union_mad_1_2a`. The final two features are `robust_shell_contrast_1_2a` and `weighted_angular_cosine_dispersion`. The classifier records `angular_weight_center` as `third-nearest-distance` and `angular_transition_width_angstrom` as 1. The `classifier.feature_names` array lists the nine feature identifiers in the order above. The top-level `feature_contract` field identifies the serialized contract of the fitted model.

The [acceptance report](element-prediction-acceptance.md) records 44 passes across 44 checks. Nitrogen recall on 9EVX is 83.96% against the 80% threshold.

8DQV and 7UUR are Huc hydrogenase reconstructions. 9EVX is Photosystem II. Both families are absent from training. Repeated comparisons on these validation inputs and 9KAY limit generalization claims.
