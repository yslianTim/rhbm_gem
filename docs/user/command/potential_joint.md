# potential_joint

```sh
RHBM-GEM potential_joint -a model.cif -m input.map -d joint.sqlite -k sample --select-chain A -j 4 &&
RHBM-GEM element_prediction -d joint.sqlite -k sample -o results
```

The first command saves the fit and its numerical evidence. After certification,
[`potential_rhbm`](potential_rhbm.md) uses the original annotated model for
peeling and group results. Independently, [`qscore`](qscore.md) uses the
original map for Standard and Joint-Peeled QScores. Prediction without labels
can run from the Joint database alone. If annotations are unavailable,
chain, sequence and atom name fields remain empty.

Keep the Joint database for as long as you need the RHBM results. Replacing
a key creates a new run, even with identical inputs. Save a copy first or
choose a different key. Adding unrelated keys preserves existing pairings.

Supply a PDB or mmCIF model and a map in the same coordinate frame.
Omit `--select-chain` to include every non-hydrogen atom or use a
case-sensitive comma-separated list such as `A,B`. Other chains remain
available to the estimator as neighbors. Initial sampling uses up to four
workers.

## Simulated maps

Use `--simulation true` with the original model and the map produced by
`map_simulation`. Keep the matching `input.map.simulation.json` beside
`input.map`.

```sh
RHBM-GEM potential_joint -a model.cif -m input.map --simulation true -d joint.sqlite -k sample
```

Joint checks the v2 record against the model and map SHA-256 digests, then
stores the full blurring width in Å and skips experimental normalization.
A missing, invalid or mismatched record stops the command with exit code 1
before fitting. Experimental runs ignore the record.

## Alternate conformations

Pass the original mmCIF file (`.cif`, `.mmcif` or `.mcif`) to `-a`. Joint
uses model 1 when available, otherwise the lowest available model number.
It resolves alternate conformations within that model before chain selection.

Joint keeps all rows marked `A` or lacking an alternate ID. For an atom
with only other alternate IDs, it keeps the first matching row in file
order. For example, a lone `B` stays in the model, and an `A` replaces a
matching `B` even if the `B` has higher occupancy. Rows without enough
information to establish a match remain separate.

Joint records the original model path and SHA-256 digest. Keep the file for
commands that need annotations. If it moves, supply its new path with `-a`.

## Outcomes

Exit 0 means the Output and Buffer points are certified. Exit 1 reports
invalid input or a read/write error. Exits 2 and 3 preserve diagnostics for
failed initialization and a fit that did not qualify, respectively.
To inspect the saved evidence for the key `sample`, open `joint.sqlite`
read-only and query the Joint record.

```sh
sqlite3 -readonly joint.sqlite "SELECT result_json FROM model_joint_result WHERE key_tag = 'sample'"
```

Check `initialization.reason`, `runtime_convergence` and `evidence` in the JSON.
External Halo reconstruction is recorded separately in the RHBM database.

## Map selection and optional low-pass filtering

Choose a map the depositor explicitly identifies as unsharpened. Use the EMDB
Volume Analysis (VA) Raw Map when a depositor unsharpened map is unavailable.

If `potential_joint` reports insufficient qualified Gaussian width donors,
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
RHBM-GEM potential_joint --model model.cif --map input_LPF.map
```

The analysis applies its usual experimental map normalization and full numerical
qualification. Filtering can help when local signal quality limits the fit.
Recheck the qualification outcome on the derived map.

See the [user tool requirements and supported volumes](/resources/README.md#user-scripts).
