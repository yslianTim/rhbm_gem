# Potential Analysis

Choose a map the depositor explicitly identifies as unsharpened. Use the EMDB
Volume Analysis (VA) Raw Map when a depositor unsharpened map is unavailable.

If `potential_analysis` reports insufficient qualified Gaussian width donors,
verify the map provenance and its alignment with the atomic model. For a VA Raw
Map with poor local signal, consider filtering with the nominal resolution
listed on its EMDB entry, in angstroms. From the repository root, run

```sh
python3 resources/tools/user/low_pass_filter.py input.map 1.09
```

The tool writes `input_LPF.map` beside `input.map`. The example uses 1.09 Å.
Use the resolution for your own input. Supply the new path through the regular
`--map` option, keeping the same model and target selection.

```sh
RHBM-GEM potential_analysis --model model.cif --map input_LPF.map
```

The analysis applies its usual experimental map normalization and full numerical
qualification. Filtering can help when local signal quality limits the fit.
Recheck the qualification outcome on the derived map.

See the [user tool requirements and supported volumes](/resources/README.md#user-scripts).
