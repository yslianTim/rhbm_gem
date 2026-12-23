# Element Prediction

## Feature and inference contract

`PrepareClassificationFeatures` prepares geometry and signal inputs separately. When both are available, `DecodeElementFeatures` combines them into a nine-dimensional vector. Positions 1–4 and 9 describe local geometry using all non-hydrogen atoms with finite coordinates. Positions 5–7 use the numerically certified JointStage point estimates `A`, `τ` and `C` for the atom's own signal. Position 8 uses original map observations for Output atoms.

The root `joint_run_id` identifies the accepted state. The feature reader takes A, τ and C directly from component `state.ac` and `state.tau` in `layout.full_atoms` order, with `component.atoms` as the fallback. Recomputing τ from log τ can change the last bit. Eligible accepted Output and Buffer points supply the own-signal medians. GroupingStage group estimates are outside this contract. Prediction targets are the requested stored non-hydrogen Output serials.

The compile-time `kElementFeatures` table in [ClassificationFeatures.hpp](../../src/core/classifier/ClassificationFeatures.hpp) maps stable IDs 0–8 to names and typed source fields. Training, inference, model layout checks, feature warnings and metadata use this order. Decode with Boost.JSON `imprecise` before normalizing the first distance sum. Format 13 stores each metric scale as binary64 one.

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

[OriginalJointGrid](../../src/core/estimator/joint_component/OriginalJointGrid.cpp) indexes the original row IDs in ascending global grid order. Joint SQLite v29 stores each normalized voxel once in little-endian binary64 chunks. For RHBM v30, prediction and training [load the matching Joint key](architecture/dataobject-io-architecture.md#paired-read) before preparing features. A grid lookup uses the same fused coordinate and squared-distance arithmetic as the Joint support builder and checks every expected voxel in the 2 Å sphere. The v28 reader verifies legacy Output observations and their run and row identities before using their raw values.

The shell contains the signed original `map_value` observations at `1 < r ≤ 2 Å`, including voxels excluded from Joint fitting. The `original-grid-v3` feature uses these observations directly, independently of Peeling. The local median uses the target atom’s shell. The union includes the shells of all stored non-hydrogen Output atoms, including non-CNO atoms, and counts each `global_grid_index` once. Buffer and External Halo atoms are excluded. Selecting target serials leaves the union unchanged.

The union MAD is the median absolute deviation of the unique voxel values from their union median. The median can be zero or negative. An incomplete grid or conflicting voxel values cause an integrity error. A zero or nonfinite scale or an empty union makes the map signal unavailable for the entire run. An empty local shell or an unrepresentable contrast makes that target unavailable.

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

`ElementClassifier` visits all references once per complete query, 94,045 visits with the bundled model. Each row updates its class minimum before the search tests admission to the nearest 15. This keeps class distances exact even when a class has no votes. The search weights all nine standardized features equally. Equal distances are resolved by source ID and then atom serial.

Each neighbor casts one vote. `AdjustKnnPriors` divides each class vote proportion by the square root of its frozen empirical prior and normalizes the three scores to sum to one. The highest adjusted score determines the candidate. Ties in adjusted scores follow C, N, O order.

## Rejection and score contracts

The bundled model uses **Integrated Class-conditional Pooled Empirical Quantile Rejection**. For each CNO class, its Integrated nonconformity is the minimum squared Euclidean distance over the complete same-class reference population in the frozen nine-dimensional coordinate space. For example, querying the bundled reference 22FX / 3 with itself included gives 15 C votes. The closest N ranks 50th and passes its cutoff, so the compatible set contains both C and N.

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

Prefer an author-provided unsharpened map, then VA Raw. Use qualified raw data as supplied. Resolution-matched LPF is used only when warranted by signal quality and followed by full JCE qualification. Apply it once and preserve the original maps. The training policy does not add sharpening, masking, or resampling. [JCE map selection policy](commands/potential_joint.md#unsharpened-map-selection-policy)

For a new Joint database, training and label evaluation verify annotations against the original model digest, atom order, coordinate and hydrogen mask digest, and selection digest. An optional per-dataset `model_file` relocates this structure. Keep snapshot digests tied to their original files.

To reproduce the historical artifact, copy the [training manifest](../../resources/models/element_prediction_training.json) to a working directory, with the specified read-only SQLite v28 snapshots in its relative `analysis/` subdirectory. The manifest pins snapshot digests, Joint run IDs, and qualified support, including the corrected 22FX snapshot. Rebuild with `RHBM-GEM element_model_training --training-manifest element_prediction_training.json -o fitted -j 4`. Training also emits a [sidecar of sorted per-source CNO calibration scores](../../resources/models/element_prediction_v14_calibration_scores.json) keyed to the artifact's payload digest.

## Reporting and acceptance

`ClassificationEvaluation` uses a 4 × 6 confusion matrix with ground truth C, N, O, Other and output C, N, O, Unknown, Ambiguous, Unavailable. After prediction, `--evaluate-labels` partitions the emitted targets using `AtomObject::IsMainChainAtom()`. The predicate recognizes protein and nucleic-acid backbone spots. Side-chain is the complement of Main-chain within the requested targets. All three tables use the same label exclusions and evaluator. The two subgroup matrices sum cell by cell to the overall matrix. Each subgroup's rates use its own denominators. Per-element metrics are undefined for classes with zero support. The overall Unknown precision still uses all Unknown decisions in the subgroup. The production CLI, public C++ request and Python binding all call the same command and classifier.

Output metadata format 4 records model and CSV integrity, cutoffs, provenance, count and timing data. The integrated neighbor search time is recorded in `seconds.integrated_search_worker_sum`. The `classifier` object identifies the feature groups as `normalized-distance-sum-neighbor-means-and-weighted-angular-cosine-dispersion`, `integrated-jce-own-signal` and `original-grid-v3`. The `joint_population` object records `original_map_union_median_1_2a` and the unscaled `original_map_union_mad_1_2a`. The final two features are `robust_shell_contrast_1_2a` and `weighted_angular_cosine_dispersion`. The classifier records `angular_weight_center` as `third-nearest-distance` and `angular_transition_width_angstrom` as 1. The `classifier.feature_names` array lists the nine feature identifiers in the order above. The top-level `feature_contract` field identifies the serialized contract of the fitted model.

8DQV and 7UUR are Huc hydrogenase reconstructions. 9EVX is Photosystem II. Both families are absent from training. Repeated comparisons on these validation inputs and 9KAY limit generalization claims.

For performance comparisons, use `seconds.inference_wall`, elapsed process time and peak memory. The shared scan contributes once to `integrated_search_worker_sum`. Only the rejection decision contributes to `rejection_worker_sum`. These sums include concurrent work. Compare per-atom CSV bytes and scientific metadata first, then run at least five paired Release measurements after warm-up for both target subsets and the full reconstruction at one and four workers.

## Coordinate sensitivity

The [command](../user/command/element_prediction.md#coordinate-sensitivity) uses the stored prediction once at σ = 0. Before any refit, verify the original structure and map digests, grid dimensions, origin, spacing, normalization, Output identities and selected labels. A usable baseline must match the production BCD v3 policy with a 1,000-sweep limit. Only `potential_joint` persists new Joint results. Sensitivity fits run in memory and leave SQLite read-only.

One loaded format 13 classifier supplies the same references, scaling, priors, K = 15 and rejection cutoffs for every run. Evaluation compares the baseline with training sources once. Consistent Joint run identity or matching structure and map digests allow a serial intersection. A shared map alone signals shared observations. A shared structure digest or normalized PDB ID also warrants a warning. Missing or contradictory evidence can leave independence uncertain. These checks affect reporting only.

### Paired coordinates

For seeds 188–192, draw one binary64 matrix with `Generator(PCG64([seed, int(source_sha256, 16)])).standard_normal((N, 3))`. The source digest covers the entire original atomic file. The vector digest covers the raw little-endian binary64 values in C order. For each integer step 1–10, use `original + (step / 100) * matrix`. The standard deviation σ applies independently to each Cartesian axis, giving a theoretical three-dimensional RMS displacement of √3 σ.

Use original row order and finite coordinates, excluding H, D and T. For single-block `.cif`, `.mmcif` and `.mcif`, sample before merging alternate conformers, including unselected chains and eligible heteroatoms. Round-trip the edited `_atom_site` rows at 17 significant digits. For PDB, apply displacements in double precision during ATOM/HETATM import. The [optional helper test](../../tests/integration/element_sensitivity_test.py) fixes the five reference vector digests.

The full Output selection stays fixed. Each run recomputes neighborhoods, Buffer and Halo membership, grid observations, JCE parameters, Output + Buffer medians and the full Output shell union. It skips Q-scores, donor search, Peeling, Local and Grouping. `PrepareClassificationFeatures`, `ElementClassifier::Predict` and `EvaluateClassificationByChain` process the requested targets. The helper renders the C++ summary directly.

### Statistics and failure handling

| Metric | Per-run definition |
|---|---|
| `kea` | Correctly accepted CNO predictions divided by valid CNO labels. |
| `known_false_rejection` | CNO targets classified as Unknown divided by valid CNO labels. Ambiguous and Unavailable decisions stay in the denominator only. |
| `closed_accuracy` | Correct candidates before rejection divided by valid CNO labels. Missing candidates receive no credit. |
| `n_recall` | Correctly accepted N predictions divided by valid N labels. |
| `kea_loss_pp` | 100 × (baseline KEA − run KEA), with both KEAs on the 0–1 scale. |
| `other_unknown_recall` | Unknown decisions among valid Other labels divided by all valid Other labels. |
| `false_acceptance` | Accepted CNO predictions among valid Other labels divided by all valid Other labels. |

Initialization failure (2) and nonconvergence (3) leave a run record and allow the next fit. A certified Joint result remains usable when no donor qualifies for External Halo reconstruction. Each `availability` entry reports `legacy_donor_unavailable` for those runs and `legacy_available` for the previous denominator. Compare matched runs separately when the counts differ. Input changes, identity mismatches and I/O errors abort publication.

Each σ has two scopes and three chain strata. `conditional` includes usable runs only. `end_to_end` includes every scheduled run, assigning Unavailable to all targets on a failed run. Both scopes keep individual Unavailable predictions and use the fixed valid labels of each stratum. Compute each rate and paired loss per seed, then report the mean, sample SD (divisor n − 1) and valid n. Zero denominators give missing rates. SD is blank at n < 2. If a level has no usable runs, the conditional curve breaks there.

For each scope, R is the trapezoidal integral of the 11 All-target mean KEA values divided by 0.10 Å. A missing point leaves R undefined. These paired seeds characterize variation for the selected reconstruction. They cannot estimate uncertainty across protein families.

The runs CSV uses an empty seed for the baseline. Each available record includes the SHA-256 of that run's per-atom prediction CSV. Only the baseline CSV is published. The summary CSV keys rows by `sigma`, `scope` and `chain`, followed by `planned`, `qualified`, `available` and the metric columns ending in `_mean`, `_sd` and `_n`. Sensitivity metadata format 1 links the baseline through `baseline_csv_sha256`, records `vectors` and `packages`, and stores the per-level `availability` and both `R` values.

The command stages all outputs together and checks destination identities before computation and again before publication. It backs up existing files and publishes metadata last. Renames can be rolled back on an exception. A power loss can still leave a partially published set, so the command refuses to reuse an existing pending directory.

## 9KAY release check

Use the [reference Python environment](build-and-configuration.md#optional-coordinate-sensitivity) and the following file SHA-256 digests.

| Input | SHA-256 |
|---|---|
| `9KAY.cif` | `aa74acbdf36fd3f0a04cce2ee0e51431ae8197423fc0b96c6d2c02d3b351d2ee` |
| `emd_62216_rawmap.map` | `a46b0f4ff8f5dde9f70e4875ac9dbc3764385e3fb573e49a85c93f99a900109b` |
| `element_prediction_v14.json` | `82879f241c3aeb183f52b5d666b68a3536620298dce614eb29759d58d4e44eef` |

In a fresh directory containing the structure and map, generate the baseline and `results/9KAY_element_prediction_sensitivity.png` with

```sh
export OMP_THREAD_LIMIT=4
RHBM-GEM potential_joint -a 9KAY.cif -m emd_62216_rawmap.map \
    --select-chain A -d joint.sqlite -k 9KAY -j 4
RHBM-GEM element_prediction -d joint.sqlite -k 9KAY \
    --coordinate-sensitivity -a 9KAY.cif -m emd_62216_rawmap.map -o results -j 4
```

The reference run perturbs 30,168 rows and scores label chain A (auth Aa), with 789 C, 229 N, 233 O and 6 S. The CNO denominator is 1,251. All 51 runs were usable and their per-atom prediction digests matched the historical v14 records. Both scopes yielded R ≈ 0.920631495.

The table gives the single baseline and the five-seed means. Known False Rejection Rate counts Unknown decisions among 1,251 CNO targets. Unknown Recall counts Unknown decisions among the six sulfur targets. The reference fixture stores both counts for the baseline and for each seed in ascending σ order.

| σ (Å) | KEA (%) | Known False Rejection Rate (%) | Unknown Recall (%) | KEA loss (pp) |
|---:|---:|---:|---:|---:|
| 0.00 | 97.122302 | 0.559552 | 83.333333 | 0.000000 |
| 0.01 | 96.754596 | 0.575540 | 83.333333 | 0.367706 |
| 0.02 | 96.003197 | 0.719424 | 83.333333 | 1.119105 |
| 0.03 | 95.411671 | 0.703437 | 83.333333 | 1.710631 |
| 0.04 | 94.308553 | 0.655476 | 83.333333 | 2.813749 |
| 0.05 | 93.045564 | 0.687450 | 83.333333 | 4.076739 |
| 0.06 | 91.318945 | 0.895284 | 86.666667 | 5.803357 |
| 0.07 | 89.848122 | 1.119105 | 86.666667 | 7.274181 |
| 0.08 | 88.169464 | 1.630695 | 80.000000 | 8.952838 |
| 0.09 | 85.467626 | 2.861711 | 80.000000 | 11.654676 |
| 0.10 | 83.485212 | 4.236611 | 80.000000 | 13.637090 |

From the repository root, run `python3 tests/integration/validate_sensitivity_9kay.py <output-dir>` with the absolute path to `results`. The [release validator](../../tests/integration/validate_sensitivity_9kay.py) checks the [reference fingerprints](../../tests/fixtures/element_prediction/9kay_v14.json), all 51 prediction digests, the 66 summary records and both values of R.

![Coordinate sensitivity of the v14 classifier on 9KAY chain A](element-prediction-knn-sensitivity.png)
