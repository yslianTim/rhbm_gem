# `atom_feature_embedding`

`atom_feature_embedding` reads one model from a SQLite v28 analysis database. It
prepares atom-level features, retains complete rows, applies MAD robust scaling,
and runs one two-dimensional UMAP, one mean shift, and one binning pass. The bin
medians describe the final bins.

Use the embedding to visualize local neighborhoods within one run. Its
coordinates describe the layout of that run. Physical distances and statistical
correlations have their own scales, and independently embedded models have
separate coordinate systems.

## Build and run

UMAP is enabled by default. `RHBM_GEM_ENABLE_UMAP=OFF` omits the command. See the
[build and configuration guide](/docs/developer/build-and-configuration.md#dependency-strategy)
for dependency setup. `RHBM_GEM_ROOT_MODE=ON` requires ROOT and enables the two
PDF plots. `OFF` selects CSV and JSON output only. The default `AUTO` enables
plots when ROOT is available.

Select a model saved by `potential_analysis` using its database key.

```bash
RHBM-GEM atom_feature_embedding --database analysis.sqlite --model-key model \
  --folder embedding_output --neighbors 15 --min-dist 0.1 --epochs 0 \
  --seed 42 --jobs 1
```

`--epochs 0` uses the automatic epoch count. `--neighbors` accepts values of at
least 2 and is capped at the number of retained rows minus one. `--min-dist`
accepts values from 0 to 1. For a reproducible rerun, hold the saved model,
parameters, seed, job count, and dependency versions fixed. A change in the
spectral-initialization worker count can change coordinates.

C++ exposes `rhbm_gem::core::AtomFeatureEmbeddingRequest` through `RunCommand`. The Python
binding uses the same executor.

```python
import rhbm_gem_module as rgm

request = rgm.AtomFeatureEmbeddingRequest()
request.database_path = "analysis.sqlite"
request.model_key_tag = "model"
request.output_dir = "embedding_output"
result = rgm.RunCommand(request)
```

## Feature contract

All nine features are enabled by default in this order. To change the input
columns, edit the `include_in_umap` flags in `kFeatureDefinitions` in
`src/core/embedding/AtomEmbeddingFeatures.cpp` and rebuild with at least one
column enabled. The per-atom CSV always has the nine raw feature columns, in
registry order.

| Feature | Raw value |
| --- | --- |
| neighbor distance sum in 2A | Sum of Euclidean distances to other non-hydrogen atoms at distances up to and including 2 Å. |
| distance to closest neighbor | Euclidean distance in Å to the closest other non-hydrogen atom. |
| signal peeling ratio | L1 Component Occupancy Peeling Ratio for `0 ≤ r² ≤ 1 Å²`. |
| tail peeling ratio | The same ratio for `1 Å² < r² ≤ 4 Å²`. |
| relative amplitude | `A / median(A)`, dimensionless. |
| relative width | `τ / median(τ)`, dimensionless. |
| global-scale normalized charge | `C × median(τ)² / median(A)`, a signed dimensionless coefficient. |
| relative integrated magnitude | `M / median(M)`, dimensionless. |
| integral charge fraction | `I_C / M`, a signed model-response fraction in `[-1, 1]`. |

Geometry uses the full model's non-hydrogen neighbor context, including
unselected atoms. The query atom is excluded by identity. Distinct atoms at
the same position remain distinct neighbors. Output rows are ordered by atom
serial. Residue, spot and element labels support identification and plotting.
The two Local Geometry Features in the embedding CSV are in Å, including
the raw distance sum. Element Prediction divides its decoded sum by 2 Å.

For each peeling region, use the Original-grid pairs of raw observations `y`
and peeled responses `p`. The ratio is
`Σ|y − p| / (Σ|y − p| + Σ|p|)`. Empty regions, incomplete coverage, and zero
total magnitude make the ratio unavailable.

The five normalized signal columns derive from three fitted parameters and
run-local statistics. `A` is the nonnegative Gaussian amplitude, `τ` is the
shared positive width, and `C` is the signed charge-kernel coefficient. The
charge-derived columns characterize the fitted response and are distinct from
physical atomic charge and occupancy probabilities. The Gaussian
integral `I_G` and signed charge-kernel integral `I_C` use the 1 Å sphere
centered at the atom, with measure `4πr² dr`. The integrated magnitude is
`M = I_G + |I_C|`.

The complete, qualified Joint run supplies the accepted Output and Buffer
points for the medians. Accepted width-bound points and zero amplitudes
participate. Fixed Halo and reconstructed External Halo are outside the
fitting population. The medians are established before filtering UMAP rows,
and the magnitude median requires usable integrals for the full accepted
population. A missing point, unusable integral, undefined denominator or
unrepresentable ratio makes the corresponding column unavailable. For
example, `A = 0` is valid when `median(A) > 0`, and `I_C = 0` is valid when
`M > 0`.

| Feature group | Features |
| --- | --- |
| Relative Joint Parameter Features | Relative Gaussian Amplitude (`A / median(A)`), Relative Width (`τ / median(τ)`), Normalized Charge-kernel Coefficient (`C × median(τ)² / median(A)`) |
| Integrated Own Signal Features | Relative Integrated Magnitude (`M / median(M)`), Relative Width (`τ / median(τ)`), Signed Integrated Charge Fraction (`I_C / M`) |

The two groups share Relative Width, giving five distinct normalized signal
columns. Embedding selects features through its own flags and fits MAD scaling
on retained rows. The classifier uses a fixed five-dimensional representation
with frozen transformations fitted on reference atoms. See
[`element_prediction`](/docs/user/command/element_prediction.md).

## Row retention and scaling

A missing enabled feature excludes the row. An unavailable disabled feature is
empty in the CSV and leaves row eligibility unchanged. Metadata counts unique
excluded rows and records availability and reasons by feature. At least three
complete rows and one varying enabled column are required.

UMAP centers each enabled column on the retained-row median and divides by
`1.482602218505602 × MAD`. For a varying column with zero MAD, it uses the median
of the positive absolute deviations in place of MAD. A constant column becomes
zero. The command checks finite standardized coordinates, a safe upper bound
on squared distances and representable nonzero coordinate gaps. CSV values and
bin medians are on the raw feature scale, before MAD scaling.

## Mean shift and bins

Let `D` be the original UMAP bounding-box diagonal. Mean shift performs 100
iterations using the fixed original embedding as the reference, with inclusive
radius `R = 0.1D`, bandwidth `0.5R` and kernel weight `exp(−4(d/R)²)`.
The trajectory stays at its current point for zero radius, an empty
neighborhood or zero total weight. The spatial calculation checks finite
coordinates and protects very small and very large coordinate ranges.
Binning uses a square grid of width `0.5R` with its origin at the lower-left
corner of the original bounding box. Bins are numbered from 1 in grid index
order. Duplicate coordinates count as separate points. For zero diagonal, all
points share one bin. Each bin median uses the available raw values for its
own column, with the midpoint of the middle pair for even counts.

## Outputs

Files use the prefix `atom_feature_embedding_<sanitized-model-key>`.

| Suffix | Contents |
| --- | --- |
| `.csv` | 17 columns. Serial, residue, spot, nine raw features, UMAP x/y, mean shift x/y, and bin number. |
| `_mean_shift_bins.csv` | 23 columns. Bin number, two grid indices, point count, nine raw feature medians, and ten spot statistics. Each median header ends in `median of bin`. |
| `.csv.metadata.json` | Format version 2, feature contract, raw output and enabled matrix order, Joint run identity, population and medians, map normalization and contributor reconstruction provenance, peeling and integral definitions, scaling diagnostics, exclusions and UMAP parameters. |
| `.pdf` | Original embedding plot when ROOT is enabled. |
| `_mean_shift.pdf` | Mean-shift plot when ROOT is enabled. |

The spot statistics include the category count and the labels, counts and
within-bin proportions for the three most frequent categories. Ties use
alphabetical label order. ROOT uses the same categories, including `C`, `CA`, `N`, `O`,
`O (Water)` for water oxygen, and groups for other elements. The command warns
if older model-specific artifacts are still present in the output directory
and leaves those files in place. Use a fresh folder for a directory that
contains only the current run's results.
