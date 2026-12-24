# Potential Display

Use a ROOT-enabled build to plot results saved by [potential_joint](potential_joint.md) or [potential_rhbm](potential_rhbm.md).

```bash
RHBM-GEM potential_display --database joint.sqlite --model-keylist example \
  --painter signal --folder plots
RHBM-GEM potential_display --database rhbm.sqlite --joint-database joint.sqlite --model-keylist example \
  --painter signal --qscore-database qscore.sqlite --folder plots
RHBM-GEM potential_display --database rhbm.sqlite --joint-database joint.sqlite --model-keylist example \
  --painter gaus --folder plots
```

For [RHBM v30](potential_rhbm.md#reading-rhbm-results), pass a shared `--joint-database PATH` or repeat `--joint-database-for KEY=PATH` for every distinct input and reference key. Use `PotentialDisplayRequest.joint_database` or the `joint_databases` mapping in C++ and Python. Omit both for direct Joint input. The command verifies all pairs before drawing.

`--painter signal` (also `SIGNAL` or `5`) uses the saved Joint stage. The `atom` painter plots raw samples and Joint curves. Both require a qualified Joint run. For failed runs, [inspect the diagnostics in the Joint database](potential_joint.md#outcomes). Peeled grid responses require the corresponding RHBM results.

To include residue QScores in `signal`, supply the [qscore](qscore.md) output with `--qscore-database` (`PotentialDisplayRequest.qscore_database` in C++ and Python). Each selected key must match its parent Joint run and snapshot. A mismatch stops the command. Without scores, the painter skips the QScore plot and keeps the other eligible plots. Each residue average uses the available atoms for that score.

The display uses the saved Joint Output scope. To restrict that scope to particular chains, specify `--select-chain` when running [potential_joint](potential_joint.md).

The `signal` painter uses stored RHBM annotations or verifies the recorded atomic model for direct Joint input. These annotations supply element colors and main-chain sequence plots. Without verified annotations it uses a single unknown-element category and skips sequence plots. The default `gaus` painter and the `comparison`, `demo` and `collective` painters require Grouping results from the RHBM database for every supplied key.

### Atom plots

```bash
RHBM-GEM potential_display -d joint.sqlite -k example -p atom --atom-id 12,35,80 -o plots
RHBM-GEM potential_display -d rhbm.sqlite --joint-database joint.sqlite -k example -p atom --atom-id 12 -o plots
```

The `atom` painter (`-p 4`) writes one PDF with one page per Joint Output atom. Omit `--atom-id` to draw all eligible atoms. To select pages, supply one comma-separated list of positive decimal atom serials, as shown in the plot titles. Spaces around each serial are allowed inside a quoted argument. Empty entries, signs and leading zeros are invalid.

The same list applies to each input model. Each serial appears once per model, in the model's original atom order. If any requested serial is missing or outside the Joint Output scope in any input model, the command reports the key and missing serials before opening the PDF. Reference models are unaffected.

In C++ and Python, set `PotentialDisplayRequest.atom_ids` to a list of integers. An empty list selects all eligible atoms. The CLI requires one nonempty argument when `--atom-id` is present. All other painters ignore its contents.

### Demo plots

The `demo` painter draws `figure_5.pdf` only when the input list (`-k`) includes PDB `6Z6U` paired with `EMD-11103` and `--ref-group with_charge=KEY` supplies a reference. A reference alone cannot supply the main model. If another configured FSC model is present without the main model, the painter skips figure 5 and still draws the eligible reference plots `figure_2_c2.pdf` and `figure_2_d.pdf`.

The following plots have additional data requirements. If a requirement is unmet, the painter skips that PDF and leaves any existing file untouched.

- `figure_1_a.pdf` requires an ALA CA group with a prior and at least one member.
- `figure_2_c1.pdf` and `figure_2_c2.pdf` each require chain A data for CA, C, N and O in the main model and reference model, respectively. If GLY or PRO markers are missing, the plot keeps all four curves and omits only the missing markers and their legend entries.
- `figure_gaus_backbone_boxplot.pdf` requires at least one group prior for each of CA, C and N in each of its three models.

### Signal plots

| PDF prefix | Contents |
| --- | --- |
| `atom_position_` | XY positions of selected Joint Output atoms in the model's central Z slice |
| `gaus_scatter_` | Three element-colored projections of amplitude, width and the charge kernel coefficient |
| `average_qscore_to_sequence_summary_` | Available standard and Joint-peeled residue Q-scores |
| `local_gaus_to_sequence_amino_acid_main_chain_` | Amplitude, width and charge coefficient for main-chain C, CA, N and O, one page per chain |
| `local_signal_to_sequence_amino_acid_main_chain_` | Relative integrated magnitude, relative width and signed integrated charge fraction, one page per chain |
| `signal_scatter_` | Three pairwise projections of the signal features followed by normalized neighbor distance sum versus closest neighbor distance, colored by the model's original elements |

The own-signal sequence plot and first three scatter pages use the same values as Element Prediction before fitted scaling. The run-local medians use the complete accepted Joint fitting population, including unselected Output and accepted Buffer targets. These plots require a saved accepted Joint run and show selected non-hydrogen Output targets with all three own-signal values available. The painter logs unavailable own-signal features and omits the corresponding points.

The Geometry page uses the complete model's non-hydrogen atoms with finite coordinates as the neighbor context. Its X axis sums distances within 2 Å and divides by 2 Å. Its Y axis shows the nearest non-hydrogen neighbor distance in Å, even when that neighbor is beyond 2 Å.

[Element Prediction](element_prediction.md) uses five geometry features before scaling. These are the X value, the 4-, 3- and 2-neighbor mean distances, and weighted angular cosine dispersion. The Y value is a plotting diagnostic only.

Each scatter page uses the points available for its feature set. A selected Joint Output target with valid geometry can appear on the Geometry page even when its own-signal features are unavailable. When only geometry is available, `signal_scatter_` contains a single Geometry page.

Charge Fraction axes use the same data-driven padding as the other feature axes in each plot. Where the plot marks zero, the range includes that reference.

### Grouping features

`group_gaus_amino_acid_main_chain_component_` combines seven parameter pairs in one PDF. Each scatter point represents one group. The other panels show the same variables by residue and their marginal distributions by main-chain spot. All pages share the residue positions and member counts.

| Page | X axis | Y axis |
| --- | --- | --- |
| 1 | Width | Amplitude |
| 2 | Charge | Amplitude |
| 3 | Charge | Width |
| 4 | Charge Fraction | Relative Magnitude |
| 5 | Charge Fraction | Relative Width |
| 6 | Relative Width | Relative Magnitude |
| 7 | Normalized Neighbor Distance Sum | Closest Neighbor Distance |

The normalized signal axes mark 1 for relative ratios and 0 for charge fraction.

Group signal features use the Group Prior and the complete accepted Joint run's normalization medians, on the same scale as `signal_scatter_`. The prior combines the inferred amplitude and width with the median fixed Joint charge coefficient of eligible group members. The Geometry pair uses the median of each geometry feature across actual fitting members with both values available. The complete finite non-hydrogen model supplies the neighbors. Derived pages omit unavailable points and show group distributions without parameter error bars.

Use `PotentialDisplayRequest.painter_choice = PainterType.SIGNAL` in Python or C++. C++ callers can also call `PaintSignal(model_objects, output_folder)` from `<rhbm_gem/core/PainterFunctions.hpp>`.

### Compare group signals across maps

Use `--painter collective` (`COLLECTIVE` or `6`) with saved Joint and Grouping results. Supply model keys separated by spaces or commas. Omit `--ref-group` for input models alone, or repeat it to compare named sets.

```bash
RHBM-GEM potential_display --database rhbm.sqlite --joint-database joint.sqlite --painter collective \
  --model-keylist 6z6u 8dqv 9evx \
  --ref-group family=beta01,beta02 --ref-group simulated=sim01,sim02 \
  --folder plots
```

Each run writes three single-page PDFs for the whole collection. Columns show CA, C, N and O. The two signal comparisons have three rows showing relative integrated magnitude, relative width and signed integrated charge fraction. The width–FSC plot shows mean Group Prior width in Å in a single row. Filled markers show the input models. Each reference group has its own open markers, ordered by group name.

| PDF | X coordinate | Horizontal error |
| --- | --- | --- |
| `collective_group_signal_to_fsc_comparison.pdf` | Saved FSC resolution (Å) | Zero |
| `collective_group_signal_to_width_comparison.pdf` | Mean Group Prior width (Å) | Sample SD of Group Prior widths |
| `collective_width_to_fsc_correlation.pdf` | Saved FSC resolution (Å) | Zero |

Both FSC plots use the same models and amino acid groups. They require a positive finite resolution and a saved method identifying FSC. The axis specifies 0.143 only when all plotted models explicitly report that cutoff. Models with simulation blur, diffraction or unknown methods remain eligible only for the signal comparison against width. A page with no eligible points explains the omission.

Each point summarizes one model key at one spot. The painter converts each valid standard amino acid Group Prior to the three signal features using that model's complete accepted Joint population, as in the Grouping plots. It then averages the features with equal weight per amino acid type. Both axes use the same available types for that spot.

Vertical bars show the sample standard deviation across amino acid types (denominator `n - 1`). This measures variation between types. It does not estimate uncertainty in the mean. The painter skips spots with fewer than two valid types. Use `--verbose 3` to see the residue list and count per model and spot, including skipped spots.

In the second row of the signal comparison against width, mean relative width equals mean Group Prior width divided by that model's Joint median width. The same scaling applies to the SD. The two axes therefore share a mathematical dependence.

Use `PainterType.COLLECTIVE` in Python or `PainterType::COLLECTIVE` in C++ for `PotentialDisplayRequest.painter_choice`. The direct C++ API is `rhbm_gem::core::PaintCollective(model_objects, reference_model_groups, output_folder)` in `<rhbm_gem/core/PainterFunctions.hpp>`.
