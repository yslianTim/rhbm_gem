# Direct feature-space classification dataset

The dataset reconstructs the ten columns in `kLocalFittingFeatureNames` from SQLite v28 using the same `BuildLocalFittingFeatureRows()` as `umap_embedding`. The predictors are the two non-hydrogen neighbor distances, two Original-grid L1 component-occupancy ratios, accepted Joint A/τ/C and three response features evaluated at that Joint point. C is the signed charge-kernel coefficient. The label comes from the model atom's Element field. Residue and spot are descriptive fields in the shared reconstruction row. Model source, atom serial and the recorded Joint run identify the sample.

## Manifest version 1

```json
{
  "dataset_version": 1,
  "sources": [
    {
      "database": "./analysis.sqlite",
      "model_key": "6z6u_unsharpened",
      "validation_group": "apoferritin",
      "map_family": "emd-11103"
    }
  ]
}
```

Each source needs a database, model key and validation group. Resolve relative database paths against the manifest directory. Use the same `validation_group` for closely related structures and the same optional `map_family` for derived versions of a single original map. Optional `model_sha256` and `map_sha256` pin the input fingerprints saved by `potential_analysis`. A mismatch fails loading. The manifest SHA-256 identifies its exact bytes. Databases open read-only and pass the repository's SQLite v28 and Joint/stage validation. Sources sort by canonical path and model key. Each source's inventory sorts by numeric atom serial. Repeated path/key entries, duplicate Output atom identities, and a repeated pair of Model and Map hashes fail loading. For repeated analyses or chain selections of the same pair, choose one entry in the manifest.

The Output Target inventory survives Joint fitting failures. The persisted Joint selection defines that inventory and the saved non-hydrogen selection supplies it if no Joint domain was recorded. Buffer and External Halo contributors retain their existing upstream roles. Feature availability requires an accepted Joint point and a finite reconstructed value. All ten values must be available for F6. Feature gaps are retained per column with explicit reasons and the raw values remain separate from any later scaling. A failed fit, missing reconstruction, missing source provenance, and unrecognized elements are recorded independently. Qualified width endpoints and conditioning warnings are diagnostics. The per-run reconstruction flag describes snapshot availability, and individual peeling gaps report their own availability. An unavailable diagnostic means that the corresponding evidence could not be obtained from the saved analysis. The inventory, known non-hydrogen labels, complete feature rows, and actually predicted rows have separate denominators.

## Non-hydrogen element audit

| Stage | Dependency checked |
| --- | --- |
| mmCIF identity and selection | Atom serial, coordinates, chain and alt-loc handling are distinct from the Atom Site type symbol. The command selects chains and excludes hydrogen. |
| Sample geometry, Original observations, Buffer and fitting domain | The neighbor catalogue excludes hydrogen. The voxel support, output domain, Buffer decision and external support exclusion use coordinates and selected identities. |
| InitialStage | The workset uses fitting roles. Its interpolation and local fits use grid values and geometry. Missing target widths use qualified Output width seeds. |
| JointStage and width calibration | Inputs are the mapped grid observations, support distances and qualified initialization. Point qualification and calibrated bounds derive from the numerical fit. |
| Contributor Reconstruction and Halo donors | Roles, certified points, bounds and local conditioning determine contributor and donor qualification. Nearest donors are chosen by geometry and identity. The reconstruction universe excludes hydrogen. |
| Original-grid Peeling | The ratio uses matched Original-grid observations and reconstructed contributors with the existing L1 definition. |
| GroupingStage | Its group membership uses residue/spot. It runs after Joint publication and peeling. Group estimates and local regressions supply none of the ten classifier columns. |
| Local Fitting Features | The two neighbor columns use a non-hydrogen geometry index. The other columns reuse Original-grid ratios and the accepted Joint point. Element is read independently as the training label. |

Run `ctest --test-dir build/release -R rhbm_tests_classification --output-on-failure` after building the tests. The fixed-map fixture permutes non-hydrogen labels before rerunning the potential fitting workflow. It compares Output role and identity, Buffer and row mappings, accepted points, calibration evidence, contributor and Halo donor identity, all ten raw values, missingness and eligibility. The fixture covers a bounded synthetic geometry through the C++ workflow. The static audit also covers the mmCIF import and CLI selection path. Deposited coordinates carry chemical structure and modeling priors. The validation task measures discrimination given those coordinates and the map.

## Independent groups and nested validation

Each group is a connected component of sources sharing a declared validation group, map family, model SHA-256 or map SHA-256. The smallest declared group name identifies a merged component. A matching hash establishes byte identity. The manifest records related molecules and map variants whose files hash differently. Group independence depends on that provenance.

Outer validation holds out each group once. Inner validation holds out one of the remaining groups at a time. Fit each scaler to that fold's eligible training rows and apply it to the corresponding validation or test features. Scaling retains the exponent-normalized median endpoints, half-gap and normalized MAD. A varying zero-MAD column uses the median of its positive deviations. A constant training column is excluded from effective coordinates even if it varies in held-out data. A fold with every column constant is unavailable for feature classifiers.

Candidate selection averages balanced accuracy with equal weight per inner group. A candidate needs a usable score from every inner fold on the common validation population. Candidate order breaks ties. When inner tuning is unavailable, use the classifier's predeclared fallback. Refit on full outer training after selection.

Report accuracy and per-class recall over successful predictions along with end-to-end accuracy and recall over all target-element rows. End-to-end denominators include incomplete, ineligible and failed rows. Coverage reports successful predictions per Output inventory, target-element rows per inventory, complete feature rows per target-element rows and successful predictions per classifier-eligible rows. Recall is unavailable when the corresponding denominator is empty. Macro F1 and balanced accuracy use classes with successful true-row support and accompany the per-class counts. Brier loss is the sum of squared probability errors across classes, averaged over successful rows. Report mathematical log loss with an explicit infinite status when a correct class receives zero probability. A model can also supply stable log probabilities where the binary64 probability itself underflows.

## Direct KNN

KNN uses the fold's active standardized coordinates and exact squared Euclidean distance. It scans the contiguous training population once and keeps the k smallest neighbors in a bounded heap. Neighbors sort by squared distance followed by canonical sample index. A query with an unrepresentable coordinate span or a nonzero gap with a subnormal square is unavailable. The KD-tree prototype used the existing fixed-dimension builder and preserved the same ordering in three real-data comparisons. With 240 held-out queries at k=51, its query time was 3.74, 17.02 and 104.75 ms at 512, 4,096 and 30,493 training atoms. An exhaustive partial-sort reference took 2.34, 16.40 and 46.61 ms on the same subsets. The exact scan is the evaluation backend.

Voting is uniform, with ties decided by ascending atomic number. Probabilities are empirical neighborhood vote proportions and have no calibration. The declared candidate set is 1, 3, 5, 9, 15, 25 and 51. Ties favor larger legal k. A candidate that exceeds any inner training count is unavailable. If tuning is unavailable, use k=15 capped at the eligible outer training size. The majority baseline uses the outer training class counts for both the majority decision and empirical class probabilities.

## Regularized discriminant models

For class e, the classifier computes its mean and centered scatter S(e) on the current training fold. The pooled covariance is the sum of the scatters divided by N−K. Class covariance is S(e)/(n(e)−1). The model mixes pooled and class covariance with class weight alpha, then shrinks the result toward its own mean diagonal with weight lambda. LDA uses alpha=0, QDA uses alpha=1, and intermediate RDA uses alpha in {0.25, 0.5, 0.75}. The lambda grid is {0.001, 0.01, 0.05, 0.1, 0.25, 0.5}. Ties prefer lower alpha within a model family, then stronger shrinkage. Fallbacks are (0,0.1), (1,0.1) and (0.5,0.1) for LDA, QDA and RDA respectively.

The solver checks covariance symmetry, positive trace, Eigen LLT success, positive finite Cholesky diagonals and a reciprocal condition estimate greater than dimension times binary64 epsilon. Fit factors the pooled LDA matrix once. Prediction uses triangular solves for squared Mahalanobis distance and computes log determinant from the factor diagonal. A singleton class can contribute to LDA if the pooled covariance is usable. QDA and intermediate RDA require estimable class covariances. Both priors use training counts or a uniform policy fixed in advance. Stable softmax retains log probabilities and canonical atomic order breaks score ties.

## Run the developer evaluator

```bash
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=4 OMP_MAX_ACTIVE_LEVELS=1 OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
cmake --build build/release --parallel 4 --target classification_evaluation
build/release/bin/classification_evaluation dataset.json results/cno C,N,O 4 "$(git rev-parse HEAD)"
```

The developer target is available with either UMAP build setting. Pass the revision that matches the executable and a comma-separated class set. Run real and simulated sources in separate manifests and use an output directory for each class set. The runner writes the raw inventory, source/fold metadata, per-atom predictions and failure statuses, exclusions, candidate results, pooled and per-group metrics, group summaries, per-element measures and confusion matrices as CSV and JSON.

CSV blanks indicate unavailable values. Log-loss status distinguishes finite, infinite and unavailable results. The prediction file includes one row per Output Target and classifier/prior variant, including excluded rows. Target-set coverage and per-element/fold training and test counts allow separate inspection of absent classes and unavailable predictions.

### Qualification diagnostics

Append `--diagnostics` to retain the outer-fold training geometry, exact nearest same/different-element distances, inner KNN scores and selected discriminant geometry. Held-out labels annotate the neighbor search after its distance calculation and never participate in voting or tuning. Feature contributions are squared differences in active MAD coordinates for the first neighbor. Mahalanobis traces use coordinates from solving (Lz=x-\mu) with the fitted Cholesky factor. Their summed squares include covariance cross-terms. The reported regularized matrix is reconstructed as (LL^T). Run `classification_study_summary.py RUN_DIRECTORY OUTPUT_DIRECTORY` to derive raw feature and quality summaries, pairwise Pearson and tied-rank Spearman correlations, grouped KNN candidate means and loss influence. Infinite KNN losses are preserved, and the finite-loss sums and maximum-removal summaries are influence diagnostics.

`qualification_label_invariance.py` runs the paired deposited 6Z6U analysis from the pinned manifest in an independent output directory. It verifies the recorded model and map digests, shuffles C/N/O/S `_atom_site.type_symbol` values with seed 20261201, and compares actual imported labels, identities, persisted Joint and local stage evidence, and the reconstruction used by classification. The evaluator's `--compare-support` mode checks Original and Fitting observation values, incidences, distances and row mappings directly using the production problem builder. An independent `--inventory-only` mode exports each fitting result without grouped validation. Measurements are conditional on the deposited atomic coordinates.

Both generation and `--compare-only` write `label_invariance.json` with individual checks and an aggregate status. The exit codes are 0 for Passed, 1 for Failed and 2 for Unavailable evidence. Replay requires both saved inventories, the saved permutation and support evidence, and an evaluator that can rebuild support from the pair. The regression tests can be run with `python3 -B -O resources/tools/developer/qualification_label_invariance_test.py`.

### Representation study

```bash
build/release/bin/classification_evaluation dataset.json results/representations 'C,N,O+C,N,O,S' 4 "$(git rev-parse HEAD)" --representation-study
python3 resources/tools/developer/classification_study_summary.py results/representations results/summaries --representation-study
```

The runner shares one immutable F6 inventory and one set of nested folds. F1 uses indices 0–1 (geometry), F2 uses 0–3 (geometry and peeling), F3 uses 4–6 (Joint parameters), F4 uses 7–9 (model response), F5 uses 4–9 (own signal) and F6 uses 0–9. The raw complete-case requirements are applied before selecting columns. MAD fits operate on the selected original indices and pack only training-active columns in canonical order. Each fixed representation independently tunes all classifiers within the same inner groups. The per-run experiment metadata records both inner and outer scalers, selected indices, active dimensions, common membership, and tuning provenance. Paired deltas subtract the reference score within each held-out group.

### Transformation study

```bash
python3 resources/tools/developer/classification_study_summary.py results/representations results/summaries --trace-samples
build/release/bin/classification_evaluation dataset.json results/transformations 'C,N,O+C,N,O,S' 4 "$(git rev-parse HEAD)" --transformation-study results/summaries/classification_trace_samples.json
python3 resources/tools/developer/classification_study_summary.py results/transformations results/summaries --transformation-reference results/representations
```

Each inner and outer training fold fits its own transformation followed by its own MAD scaler. Nonlinear scales are medians of nonzero absolute training values. T0 is identity. T1 applies `log1p` to A and the Gaussian integral, `log` to width, and signed `asinh` to C, center height and the charge integral. T2 applies `asinh` to all six own-signal columns. T3 applies `asinh` to A and center height. All other columns use identity. The transformation study executes T1–T3 on F3–F6 and reuses the representation study's T0 metrics. F1/F2 contain only identity columns.

Bounded direct division and anchored logarithmic tails avoid ratio overflow and preserve representable subnormals. A nonzero ratio that rounds to zero, an invalid domain, or collapse of an entire distinct training range produces an explicit failure. An all-zero nonlinear column has an unavailable scale and becomes inactive. Output includes fold-level scales, MAD state, numerical failures, standardized magnitude and covariance diagnostics. Optional trace IDs track a fixed set of atoms across policies, including large raw values, width endpoints and baseline QDA losses. They affect only the emitted diagnostics. Comparisons across predeclared policies using the same held-out groups remain exploratory.

### Geometry prior audit

```bash
build/release/bin/classification_evaluation dataset.json results/geometry 'C,N,O+C,N,O,S' 4 "$(git rev-parse HEAD)" --geometry-study
python3 resources/tools/developer/classification_geometry_summary.py results/geometry
root -l -b -q 'resources/tools/developer/classification_geometry_plot.C("results/geometry/geometry_scatter_points.tsv","results/geometry/geometry_scatter.png")'
```

The audit uses the full non-hydrogen atom catalogue to query each selected target. It verifies bitwise compatibility between G6 and the accepted F1 geometry before evaluation. The KD-tree range search includes points at 2 Å by squared distance and excludes the query by pointer identity. Nearby duplicate coordinates contribute to the count, while the two-neighbor query preserves the existing nearest-distance contract. Undefined ratios remain unavailable. The extra inventory uses atom identity, label and geometry independent of Joint eligibility. Residue, atom name and structure category appear only in distribution diagnostics.

D1 uses clean nested selections and clean training MAD statistics with perturbed held-out coordinates. D2 nests and refits using perturbed training. A realization perturbs every non-hydrogen position once per source and uses that position for every neighborhood query. Seed derivation uses the requested seed, source index and training, validation or test role. The test realization is shared between D1 and D2 for a paired comparison. The scale is the standard deviation of each Cartesian coordinate.

### Fixed-geometry signal identifiability

```bash
cmake --build build/release --parallel 4 --target classification_signal_study
build/release/bin/classification_signal_study results/signal 4 "$(git rev-parse HEAD)"
python3 resources/tools/developer/classification_signal_summary.py results/signal results/cnos/classification_dataset.csv
```

The simulator writes four independent geometric templates, four coordinated class rotations and 24 targets per map. Every site is assigned each class once per condition. Input mmCIF files contain carbon placeholders and class-independent atom names. The public `potential_analysis` request reads the blind model and float32 CCP4 map and saves SQLite v28 evidence. The study joins truth labels by source and atom serial after fitting, then evaluates matched truth over all targets and over the same eligible population as the fitted signal. Relative errors with zero true denominators are unavailable. Held-out-condition results train only on the named reference condition and exclude the test parent.

The matched generator uses the JCE Gaussian and charge basis with the same inclusive 2.5 Å support. M0's class-conditional responses are identical by rotation. M1 uses separated synthetic amplitudes and charge coefficients. M2 uses overlapping correlated amplitudes and charges with independent charge variation. Those labels are aliases. The separate neutral five-Gaussian condition uses `ElectricPotential` with zero charge, Gaussian blur σ = 0.60 Å and the tabulated C/N/O/S elastic electron-scattering coefficients. The implementation uses Gaussian variance `b/(8π²) + σ²` and its existing potential conversion factor. The experiment retains its documented spherical support, records the study map units, and uses a declared 1.50 Å analysis-resolution field. Core/tail mixtures are phenomenological. Both alternative responses retain radial observables instead of A/τ/C errors. [Peng et al.](https://doi.org/10.1107/S0108767395014371) [IUCr Table 4.3.2.3](https://it.iucr.org/Cb/ch4o3v0001/ch4o3.html)

Map noise uses the clean full-grid RMS and zero mean. The scale study uses zero additive offset, runs with and without the production normalization path, and rescales parameter truth into each saved fitting unit using the saved divisor. Only the normalized paths divide by the map standard deviation.

### Feature-block weighted KNN

```bash
build/release/bin/classification_evaluation dataset.json results/weighted 'C,N,O+C,N,O,S' 4 "$(git rev-parse HEAD)" --weighted-study
python3 resources/tools/developer/classification_knn_study_summary.py results/weighted previous-feature-study
```

The developer runner compares the predeclared 25 block combinations for each transformation and reuses a single ordered neighbor search per fold and weight across every candidate k. Geometry has weight 1. The scaler packs only active columns. Zero-weight blocks are omitted from the distance and skipped in preprocessing. For positive weights the exact scan multiplies the original MAD-coordinate gap by the square root of the weight before squaring. This preserves zero gaps and avoids cancellation caused by rescaling the two coordinates separately. Nonrepresentable distances remain failed predictions. Tie selection uses smaller total extra block weight, smaller own-signal weight and larger k after mean inner-group balanced accuracy. The F1, F2 and F6 endpoints retain the pre-existing direct scan and uniform voting.

### Geometry-conditioned KNN

```bash
cmake --build build/release --parallel 4 --target classification_conditional_study
build/release/bin/classification_conditional_study real dataset.json results/conditional 4 "$(git rev-parse HEAD)"
build/release/bin/classification_conditional_study simulation results/signal results/conditional-simulation 4 "$(git rev-parse HEAD)"
python3 resources/tools/developer/classification_conditional_summary.py results/conditional --weighted results/weighted
python3 resources/tools/developer/classification_conditional_summary.py results/conditional-simulation
```

An exact F1 search supplies up to 101 geometrically ordered neighbors once per fold and transformation. For each allowed candidate count, the weighted distance reranks only that prefix. All voting counts reuse the same reranked prefix. Candidate families and the B0-first tie order are fixed before outer evaluation. Failure to tune falls back to geometry with the capped baseline k. B0 returns the exact F1 prefix including canonical ties. Simulation joins each run's blind output inventory with its saved truth and keeps rotations of a parent in the same group.

Candidate class availability uses training labels. The output annotates true-class presence after prediction and verifies each reranked identity belongs to its F1 candidate prefix. Margin slices use the top two vote fractions of the first 15 geometry neighbors and account for all target rows. The paired summary counts unsuccessful predictions as incorrect for the end-to-end gain. Its symmetric 0.5 pseudocount applies only to the finite log-loss diagnostic over pairs with two successful predictions.

## Cross-domain Joint signal research

The developer-only signal study reads certified component states used to publish JointStage points and checks the assembled fitting-contributor mapping. Each saved run has one accepted-width population, including optimized Buffers, legal width-bound points, and accepted points that fail donor screening. External Fixed Halos and GroupingStage replacements do not supply parameters. SQLite v28 stores the component states, role mapping, and reconstruction run ID. The accepted-width median uses a stable midpoint for even populations. InitialStage calibration q50 remains an upstream statistic.

The signed Joint coefficient ratio C/A has units Å⁻² under the Gaussian and charge kernel convention. A is legally zero at the lower amplitude bound, which makes the ratio unavailable. Finite signed results, including zero charge, enter the study unchanged. Division overflow and nonzero results rounded to zero are reported explicitly. Relative width is dimensionless and divides each accepted τ by its own run median. The test source's unlabeled complete run can supply this denominator under the batch-aware contract. Nonlinear scale, MAD, and classifier parameters use training rows only.

Run `classification_signal_representation MANIFEST OUTPUT JOBS REVISION` for X0–X7 and F4/F5. The `--audit-only` option emits run provenance and site-level availability without fitting classifiers. In simulation mode, pass a saved `classification_signal_study` directory followed by `--simulation` and an optional additional simulation directory. `classification_signal_study OUTPUT JOBS REVISION --ratio-conditions` generates the prespecified Width, neutral-blur, and neutral-amplitude scale conditions. The original simulation invocation retains its existing study matrix.

R0 uses identical values followed by training MAD. R1 applies the existing signed asinh procedure to C/A and absolute Joint columns with their own training-fold nonzero absolute medians. Relative width stays in its original units. Packed research columns have their own named layout. Existing feature names, representations, and transforms retain their original meanings. The relative weighted and conditional runners use R1 on the signal block, with the original geometry and Peeling blocks and the existing weight grids. Inner selection counts failed predictions in the full target denominators for these research comparisons.

### Fixed-Map coordinate replay

Build the developer target `classification_geometry_replay` and run the replay plan through `classification_geometry_replay.py`. Plans record source fingerprints, selected chains, source indices, seeds and Cartesian sigma. Each fit goes through the same `potential_analysis` request as a genuine run. The model writer accepts deposited mmCIF atom-site loops with one complete record per line. It preserves all fields outside the three coordinate values and validates the imported atom identities, chain membership and resolution. The source file is read-only. The tool rechecks the Map hash on disk after fitting and records the saved Joint identity and qualified state. A resume requires the exact plan, revision and worker count and skips the already recorded runs.

Use `classification_signal_study OUTPUT JOBS REVISION --geometry-perturbation SIGMA SEED` for the four control simulations. The generator centers stay fixed. The analysis copy changes only its coordinates. The main evaluator verifies Map hashes against the clean simulation and evaluates D1 and D2 separately. Geometry-only eligibility uses model coordinates even when Joint features are unavailable. The per-site response diagnostics compare radial error and sampled response error on the common clean observation coordinates. The real-data `--geometry-pair` mode requires four linked-independent groups and the same target identities and Map fingerprints on both sides.

### Independent cohort scoring

Generate `classification_frozen_policy_manifest.json` using development outputs and `classification_frozen_policy.py`. Freeze the reviewed configuration before preparing holdout classifications. Run `classification_frozen_signal_study DEVELOPMENT_MANIFEST HOLDOUT_MANIFEST FROZEN_POLICY OUTPUT JOBS`. It verifies the pinned development manifest hash and rejects any cohort linkage by declared structure family, map family, model hash or map hash. The target run contributes only its unlabeled accepted-width median. All classifier fitting uses development rows, with fixed weights, voting counts and candidate sizes. The runner writes per-family and per-element outcomes, end-to-end coverage, paired correction counts, and audit records for each accepted-width population.
