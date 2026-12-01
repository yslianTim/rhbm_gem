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
