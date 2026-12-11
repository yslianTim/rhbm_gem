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
| `signal_scatter_` | Three pairwise projections of the signal features, colored by the model's original elements |

The signal feature PDFs use the same three own-signal values as Element Prediction before its fitted scaling. The run-local medians use the complete accepted Joint fitting population, including unselected Output and accepted Buffer targets. Only selected non-hydrogen Output targets with all three values available appear in these two PDFs. Chain, residue and element filters leave each retained atom's feature values unchanged. These plots require a saved accepted Joint run. The painter logs unavailable features and omits the corresponding points.

Use `PotentialDisplayRequest.painter_choice = PainterType.SIGNAL` in Python or C++. C++ callers can also call `PaintSignal(model_objects, output_folder)` from `<rhbm_gem/core/PainterFunctions.hpp>`.
