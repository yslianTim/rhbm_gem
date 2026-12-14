# Potential Display

Use a ROOT-enabled build to plot results saved by `potential_analysis`.

```bash
RHBM-GEM potential_display --database joint.sqlite --model-keylist example \
  --painter signal --pick-chain A --folder plots
```

`--painter signal` (also `SIGNAL` or `5`) uses the saved Joint stage. The default `--painter gaus` (`0`) requires Grouping results and writes seven Grouping diagnostics. Run each painter to get both sets of plots.

| PDF prefix | Contents |
| --- | --- |
| `atom_position_` | XY positions of selected Joint Output atoms in the model's central Z slice |
| `gaus_scatter_` | Three element-colored projections of amplitude, width and the charge kernel coefficient |
| `average_qscore_to_sequence_summary_` | Available standard and Joint-peeled residue Q-scores |
| `local_gaus_to_sequence_amino_acid_main_chain_` | Amplitude, width and charge coefficient for main-chain C, CA, N and O, one page per chain |
| `local_signal_to_sequence_amino_acid_main_chain_` | Relative integrated magnitude, relative width and signed integrated charge fraction, one page per chain |
| `signal_scatter_` | Three pairwise projections of the signal features followed by normalized neighbor distance sum versus closest neighbor distance, colored by the model's original elements |

The own-signal sequence plot and first three scatter pages use the same values as Element Prediction before fitted scaling. The run-local medians use the complete accepted Joint fitting population, including unselected Output and accepted Buffer targets. These plots require a saved accepted Joint run and show selected non-hydrogen Output targets with all three own-signal values available. The painter logs unavailable own-signal features and omits the corresponding points.

The Geometry page uses the complete model's non-hydrogen atoms with finite coordinates as the neighbor context. Its X axis sums distances within 2 Å and divides by 2 Å. Its Y axis shows the nearest non-hydrogen neighbor distance in Å, even when that neighbor is beyond 2 Å. Both axes use the classifier's values before fitted scaling. Chain, residue and element filters leave each retained atom's signal and geometry values unchanged.

Each scatter page uses the points available for its feature set. A selected Joint Output target with valid geometry can appear on the Geometry page even when its own-signal features are unavailable. When only geometry is available, `signal_scatter_` contains a single Geometry page.

Charge Fraction axes use the same data-driven padding as the other feature axes in each plot. Where the plot marks zero, the range includes that reference.

### Grouping features

`group_gaus_scatter_` shows three Group Prior parameter pairs, three derived signal feature pairs, and one Geometry pair. Each point represents one group. The side panels show the distribution of group values by main-chain spot.

`group_gaus_amino_acid_main_chain_component_` shows three pages with shared residue positions and member counts. The first shows Amplitude and Width. The second shows Relative Magnitude versus Signed Integrated Charge Fraction, and the third shows Relative Width versus Signed Integrated Charge Fraction. Both derived feature pages mark a ratio of 1 and a charge fraction of 0.

Group signal features use the Group Prior and the complete accepted Joint run's normalization medians, on the same scale as `signal_scatter_`. The prior combines the inferred amplitude and width with the median fixed Joint charge coefficient of eligible group members. The Geometry pair uses the median of each geometry feature across actual fitting members with both values available. The complete finite non-hydrogen model supplies the neighbors. Derived pages omit unavailable points and show group distributions without parameter error bars.

Use `PotentialDisplayRequest.painter_choice = PainterType.SIGNAL` in Python or C++. C++ callers can also call `PaintSignal(model_objects, output_folder)` from `<rhbm_gem/core/PainterFunctions.hpp>`.
