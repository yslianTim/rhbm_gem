# Element Prediction

`element_prediction` predicts carbon, nitrogen or oxygen from local geometry, integrated own signal and original map observations saved by [potential_joint](potential_joint.md). The command also accepts a [potential_rhbm](potential_rhbm.md) database or a verified read-only v28 archive. The default model is `atom-cno-open-set-v14`. The command reads the analysis database in read-only mode.

```sh
RHBM-GEM element_prediction -d joint.sqlite -k example \
    --evaluate-labels -o results -j 4
RHBM-GEM element_prediction -d rhbm.sqlite --joint-database joint.sqlite -k example \
    --evaluate-labels -o paired-results -j 4
```

For [RHBM v30](potential_rhbm.md#reading-rhbm-results), supply the matching Joint database with `--joint-database` or `ElementPredictionRequest.joint_database` in C++ and Python. Omit this option for direct Joint input and older standalone files.

The default target scope is all stored non-hydrogen Output atoms. Pass `--atom-ids FILE` to select targets by canonical atom serial, one per line. Geometry uses the full finite non-hydrogen model. Own-signal normalization uses the accepted Output and Buffer points from the Joint Component Estimator (JCE). Pass `--element-model-file FILE` to load a custom format 13 artifact. [Training command](element_model_training.md)

Ordinary prediction works with the Joint snapshot alone. When the original annotated model is available, the command verifies its SHA-256, atom order, geometry, hydrogen mask and Output selection before including chain, residue and atom names. If verification fails, ordinary prediction leaves those three CSV fields empty and sets `provenance.annotations_available` to `false`.

The v14 feature contract requires an applied map normalization. Joint runs using `--simulation true` skip this step and are incompatible with this contract.

Use `-a/--model` to locate a moved original model. Explicit relocation and `--evaluate-labels` require verified annotations. An RHBM database already contains them. Ordinary prediction and evaluation both use the stored voxel values and require no plotting packages. To test how coordinate noise affects accuracy, see [Coordinate sensitivity](#coordinate-sensitivity).

## Features

The model uses nine features in the order shown below. Four distances and one angular dispersion describe local geometry. Three features describe the atom's own JCE signal, and one measures shell contrast in the original map.

| Feature group | Feature | Definition |
|---|---|---|
| Local Geometry | Normalized Neighbor Distance Sum | Decoded sum of distances to other atoms within 2 Å, divided by 2 Å. |
| Local Geometry | 4-NN Mean Distance | Arithmetic mean of the distances to the 4 nearest other atoms, in Å. |
| Local Geometry | 3-NN Mean Distance | Arithmetic mean of the distances to the 3 nearest other atoms, in Å. |
| Local Geometry | 2-NN Mean Distance | Arithmetic mean of the distances to the 2 nearest other atoms, in Å. |
| Integrated Own Signal | Relative Integrated Magnitude | Own-signal magnitude divided by the Joint run median. |
| Integrated Own Signal | Relative Width | Fitted width divided by the Joint run median. |
| Integrated Own Signal | Signed Integrated Charge Fraction | Signed charge-kernel integral divided by own-signal magnitude. |
| Original Map | Robust Shell Contrast | `(local_median − union_median) / (1.4826 × union_MAD)` |
| Local Geometry | Weighted Angular Cosine Dispersion | Weighted population variance of the cosines between pairs of neighbor directions. |

The shell contains the signed original `map_value` observations at `1 < r ≤ 2 Å`, including voxels excluded from Joint fitting. The `original-grid-v3` feature uses these observations directly, independently of Peeling. The local median uses the target atom’s shell. The union includes the shells of all stored non-hydrogen Output atoms, including non-CNO atoms, and counts each `global_grid_index` once. Buffer and External Halo atoms are excluded. Selecting target serials leaves the union unchanged.

The union MAD is the median absolute deviation of the unique voxel values from their union median. The median can be zero or negative. An incomplete grid or conflicting voxel values cause an integrity error. A zero or nonfinite scale or an empty union makes the map signal unavailable for the entire run. An empty local shell or an unrepresentable contrast makes that target unavailable.

All five geometry features use the full finite non-hydrogen model and exclude the target by identity. The 2 Å cutoff applies only to the distance sum. Geometry is unavailable if the target has fewer than four neighbors or if any neighbor coincides with it. Training skips that reference and prediction reports `unavailable`.

For angular dispersion, let `d₃` be the third-nearest distance. A cosine taper gives full weight up to `d₃ − 0.5 Å`, half weight at `d₃` and zero weight at or beyond `d₃ + 0.5 Å`. Each pair contributes the product of its two weights. This includes ties and other neighbors inside the taper. The [feature contract](../../developer/element-prediction.md#feature-and-inference-contract) gives the formula.

The own-signal magnitude is the Gaussian integral plus the absolute signed charge-kernel integral within a 1 Å sphere centered on the atom.

## Voting and rejection

1. Apply the model's frozen Robust MAD scaling to each of the nine features. Search all references by squared Euclidean distance, giving each standardized feature equal weight.
2. Each of the 15 nearest references casts one vote. Divide each class's vote fraction by the square root of its empirical prior, then normalize the three scores to sum to one. The highest score determines the candidate.
3. For each element, find the nearest reference among **all** references of that class. The element is compatible if this squared distance is at or below its class cutoff.

| Status | Meaning |
|---|---|
| `predicted` | The voting candidate is compatible with its class cutoff. |
| `unknown` | No CNO class is compatible with its cutoff. |
| `ambiguous` | Another class is compatible and the voting candidate is incompatible. |
| `unavailable` | Geometry, JCE own signal or original map signal was unavailable. |

`--evaluate-labels` prints per-element support, recall, precision, one-vs-rest balanced accuracy and one-vs-rest accuracy for All atoms, Main-chain and Side-chain. Main-chain uses `AtomObject::IsMainChainAtom()` for each output target, including recognized protein and nucleic-acid backbone spots. Side-chain contains the remaining output targets, including unrecognized spots. Waters, ligands and ions follow the same predicate. Undefined rates appear as `N/A`.

The Other row groups valid non-hydrogen ground-truth elements outside CNO. An Unknown result on an Other atom counts as a true positive. Known Effective Accuracy uses all CNO targets, including abstentions. Closed-set accuracy scores the candidate before rejection against the same denominator. The summary reports coverage, rejection rates, exclusions, Ambiguous and Unavailable counts, and S Unknown Recall when sulfur is present. Evaluation reads labels and chain membership after prediction.

Evaluation warns when a training source shares the reconstruction, density map or structure, or when provenance leaves independence uncertain. The log and metadata report overlapping target serials only for reconstructions that can be aligned. These warnings leave the predictions unchanged.

## Coordinate sensitivity

Add `--coordinate-sensitivity` to evaluate labels and run **50 additional JCE fits**. Install the optional packages in the environment of `python3` on your `PATH` (`python` on Windows). The command runs the installed helper automatically and renders the plot without a display or ROOT.

```sh
python3 -m pip install numpy gemmi matplotlib
RHBM-GEM element_prediction -d joint.sqlite -k example \
    --coordinate-sensitivity -o results -j 4
```

The command uses the original structure and map paths saved in the Joint metadata. If either file moved or its path cannot be resolved, supply the original bytes with `-a/--model` and/or `-m/--map`. The map override applies only in sensitivity mode. You can also supply a custom classifier JSON through `--element-model-file`. The same classifier is used for all 51 predictions.

```sh
RHBM-GEM element_prediction -d joint.sqlite -k example \
    --coordinate-sensitivity -a inputs/model.cif -m inputs/original.map \
    --element-model-file fitted/custom_element_model.json -o results -j 4
```

Use a certified Joint baseline under BCD v3 (1,000 sweeps maximum). Sensitivity runs only the Joint solver and classifier. Rebuild older baselines with [potential_joint](potential_joint.md) before analyzing sensitivity. The command checks source SHA-256 digests and requires at least one valid non-hydrogen label among the selected targets. It excludes the same missing labels throughout. Passing `--evaluate-labels` as well evaluates the baseline once.

The saved prediction is the single σ = 0 baseline. Five paired seeds are used at each per-axis standard deviation from 0.01 to 0.10 Å in 0.01 Å steps. Each fit uses at most four workers. The map stays fixed while all eligible coordinates move, including atoms outside the selected chains. `--atom-ids` limits reporting and evaluation only. Each run rebuilds neighbors, JCE estimates, signal normalization and the full Output shell union.

The plot shows All targets. The solid line and band show the mean among usable runs and one sample standard deviation. A dashed line shows the end-to-end mean wherever the two curves differ. An unusable run counts every selected labeled target as Unavailable in the end-to-end calculation. An unavailable atom within a usable run stays in both denominators. For example, four usable runs at 90% accuracy and one failed fit give 90% conditional accuracy and 72% end-to-end accuracy.

The top row shows Known Effective Accuracy (KEA) and Known False Rejection Rate. The latter is the fraction of valid CNO targets classified as Unknown. The bottom row shows Unknown Recall, the fraction of valid Other targets classified as Unknown, and KEA loss from baseline in percentage points. Negative loss means improvement.

A missing denominator appears as `N/A`. With only Other labels, the lower-right panel shows false acceptance. Closed-set accuracy and N recall remain in the CSV files. The [statistical definitions](../../developer/element-prediction.md#coordinate-sensitivity) also cover the two normalized areas under the KEA curves.

## Outputs

The command writes `<model-key>_element_prediction.csv` and `<model-key>_element_prediction_metadata.json`. The CSV includes the atom serial, chain, residue and atom name, the original candidate, the final element when predicted, the status, and the compatible class set. A comma-separated set is CSV-quoted and follows C, N, O order. Nonconformity, compatibility, vote proportions and prior-adjusted scores are present for Integrated rows. Compatibility values describe distance relative to the fitted cutoffs.

The JSON sidecar uses output metadata format 4. It records model and input identity, the rejection policy and calibration provenance, class and status totals, timings, and the CSV SHA-256. In `classifier`, `geometry` is `normalized-distance-sum-neighbor-means-and-weighted-angular-cosine-dispersion`, `signal` is `integrated-jce-own-signal`, `map_signal` is `original-grid-v3`, and `feature_names` lists the machine-readable feature identifiers in the table order. The `joint_population` object records `original_map_union_median_1_2a` and the unscaled `original_map_union_mad_1_2a`. The final two features are `robust_shell_contrast_1_2a` and `weighted_angular_cosine_dispersion`. The classifier records `angular_weight_center` as `third-nearest-distance` and `angular_transition_width_angstrom` as 1.

Sensitivity adds four files to the same `<model-key>_element_prediction` prefix.

| Suffix | Contents |
|---|---|
| `_sensitivity.png` | Four panels and available run counts for each σ. |
| `_sensitivity_runs.csv` | 51 records with σ, seed, fit status, failure details, elapsed time, sweeps, counts and rates. |
| `_sensitivity_summary.csv` | 66 records covering 11 σ levels, conditional and end-to-end results, and All, Main-chain and Side-chain. Each metric has a mean, sample SD and valid count. |
| `_sensitivity_metadata.json` | Format 1 with baseline CSV and source fingerprints, classifier, solver, vector digests, package versions, warnings, availability, curve summaries and output digests. |

For each σ, the sensitivity metadata reports the current `available` count and the count that would have met the former reconstruction requirement in `legacy_available`. The difference, `legacy_donor_unavailable`, counts certified runs with External Halo atoms but no eligible donor. These extra runs change the denominator used for conditional metrics.

The ordinary sidecar's `map_bytes_reread=false` describes snapshot prediction. The separate sensitivity report records the map verification. A later ordinary prediction keeps previous sensitivity files. Compare the baseline CSV digest and source fingerprints before reusing them.

All destinations must be distinct from the inputs and each other, including hard links. Output symlinks are refused. The command stages the complete set beside the destinations and publishes metadata last. If interrupted, check any reported `.pending` directory for recovery files before retrying.

## C++ and Python

Populate `rhbm_gem::core::ElementPredictionRequest` in C++ and pass it to `RunCommand`. The Python request uses the same fields and defaults.

```python
import rhbm_gem_module as rg

request = rg.ElementPredictionRequest()
request.database_path = "joint.sqlite"
request.model_key_tag = "example"
request.evaluate_labels = True
request.output_dir = "results"
result = rg.RunCommand(request)
```

To request sensitivity, set `request.coordinate_sensitivity = True` before calling `RunCommand`. The optional source overrides are `model_file_path` and `map_file_path`. Use `element_model_file` for a custom classifier.
