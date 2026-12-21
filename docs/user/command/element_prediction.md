# Element Prediction

`element_prediction` predicts carbon, nitrogen or oxygen from local geometry, integrated own signal and original map observations computed from a SQLite v28 analysis snapshot. The default model is `atom-cno-open-set-v14`. The command reads the analysis database in read-only mode.

```sh
RHBM-GEM element_prediction -d joint.sqlite -k example \
    --evaluate-labels -o results -j 4
```

The default target scope is all stored non-hydrogen Output atoms. Pass `--atom-ids FILE` to select targets by canonical atom serial, one per line. Geometry uses the full finite non-hydrogen model. Own-signal normalization uses the accepted Output and Buffer points from the Joint Component Estimator (JCE). Pass `--element-model-file FILE` to load a custom format 13 artifact. [Training command](element_model_training.md)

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

The shell contains the signed original `map_value` observations at `1 < r ≤ 2 Å` in the stored `original-grid-v3` grid, including samples without a peeled response. The local median uses the target atom’s shell. The union includes the shells of all stored non-hydrogen Output atoms, including non-CNO atoms, and counts each `global_grid_index` once. Buffer and External Halo atoms are excluded. Selecting target serials leaves the union unchanged.

The union MAD is the median absolute deviation of the unique voxel values from their union median. The median can be zero or negative. A zero or nonfinite scale, missing or incomplete 2 Å grids, conflicting voxel values or an empty union make the map signal unavailable for the entire run. An empty local shell or an unrepresentable contrast makes that target unavailable.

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

The Other row groups valid non-hydrogen ground-truth elements outside CNO. An Unknown result on an Other atom counts as a true positive. Known Effective Accuracy uses all CNO targets, including abstentions. The summary reports coverage, rejection rates, exclusions, Ambiguous and Unavailable counts, and S Unknown Recall when sulfur is present. Evaluation reads labels and chain membership after prediction.

## Outputs

The command writes `<model-key>_element_prediction.csv` and `<model-key>_element_prediction_metadata.json`. The CSV includes the atom serial, chain, residue and atom name, the original candidate, the final element when predicted, the status, and the compatible class set. A comma-separated set is CSV-quoted and follows C, N, O order. Nonconformity, compatibility, vote proportions and prior-adjusted scores are present for Integrated rows. Compatibility values describe distance relative to the fitted cutoffs.

The JSON sidecar uses output metadata format 4. It records model and input identity, the rejection policy and calibration provenance, class and status totals, timings, and the CSV SHA-256. In `classifier`, `geometry` is `normalized-distance-sum-neighbor-means-and-weighted-angular-cosine-dispersion`, `signal` is `integrated-jce-own-signal`, `map_signal` is `original-grid-v3`, and `feature_names` lists the machine-readable feature identifiers in the table order. The `joint_population` object records `original_map_union_median_1_2a` and the unscaled `original_map_union_mad_1_2a`. The final two features are `robust_shell_contrast_1_2a` and `weighted_angular_cosine_dispersion`. The classifier records `angular_weight_center` as `third-nearest-distance` and `angular_transition_width_angstrom` as 1. Output publication verifies paths and stages both files before replacement.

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
