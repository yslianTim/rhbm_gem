"""Read-only replay of the 9KAY sensitivity study. Run from the repository root."""
import json
import os
import struct
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

from analyze_sensitivity import CNO, GROUPS, group, metrics, read_run, verify_baseline
from run_sensitivity_study import MODEL, OUT, REF, STUDY, directory, matrix, sha, write

DEST = OUT / 'knn_comparison'
DRIVER = Path('build/release/bin/coordinate_knn_comparison')
METHODS = ('v8', 'global')
KEA = 'known_effective_accuracy'


def replay():
    DEST.mkdir(exist_ok=True)
    runs = pd.read_csv(OUT / 'runs.csv').set_index(['seed', 'sigma'])
    if sha(MODEL) != STUDY['classifier_sha256'] or sha(MODEL) != REF['formal_model']['sha256']:
        raise ValueError('Frozen classifier mismatch')
    verify_baseline()
    inputs = []
    base = directory(0, 0) / 'snapshot.sqlite'
    for seed, sigma in matrix(STUDY['seeds']):
        folder = directory(seed, sigma)
        snapshot = folder / 'snapshot.sqlite'
        record = runs.loc[(seed, sigma)]
        source = json.loads((folder / 'inputs.json').read_text())
        q = json.loads((folder / 'qualification.json').read_text())
        if (record.snapshot_sha256 != sha(snapshot) or record.snapshot_sha256 != q['snapshot_sha256']
                or record.available != q['available'] or source['map'] != STUDY['map_sha256']
                or source['seed'] != seed or source['sigma'] != sigma):
            raise ValueError(f'Unexpected snapshot or provenance in {folder}')
        joint_id = None
        if record.available:
            meta = json.loads((folder / '9KAY_element_prediction_metadata.json').read_text())
            if (not record.qualified or meta['artifact_sha256'] != STUDY['classifier_sha256']
                    or meta['provenance']['map_sha256'] != STUDY['map_sha256']):
                raise ValueError(f'Prediction provenance mismatch in {folder}')
            joint_id = meta['joint_run_id']
        print('Replaying', folder.name, flush=True)
        output = DEST / (folder.name + '.csv')
        with output.open('w') as stream:
            subprocess.run([DRIVER, MODEL, base, snapshot], stdout=stream, check=True)
        inputs.append(dict(seed=seed, sigma=sigma, run=joint_id, snapshot=record.snapshot_sha256,
                           available=q['available'], exit_code=q['exit_code'], sweeps=q['sweeps'],
                           predictions=sha(output)))
    write(DEST / 'manifest.json', dict(study=STUDY, driver=sha(DRIVER), neighbors=15,
          cutoffs=REF['formal_model']['cutoffs'], references=REF['formal_model']['reference_count'], runs=inputs))


def checked_arms(seed, sigma):
    original, run = read_run(seed, sigma)
    folder = directory(seed, sigma)
    replayed = pd.read_csv(DEST / (folder.name + '.csv'), index_col='atom_serial_id')
    arms = ['P10', 'P01', 'P11'] if seed else ['P00']
    if len(replayed) != len(arms) * len(original):
        raise ValueError(f'Incomplete replay in {folder}')
    for arm in arms:
        d = replayed[replayed.arm == arm].copy()
        pd.testing.assert_frame_equal(d[['Z', 'main']], original[['Z', 'main']])
        prefix = 'p11' if arm == 'P00' else arm.lower()
        for field in ('vote', 'status'):
            np.testing.assert_array_equal(d['v8_' + field].fillna(''), original[prefix + '_' + field].fillna(''))
        if run['available'] and arm in ('P00', 'P11'):
            official = pd.read_csv(folder / '9KAY_element_prediction.csv', index_col='atom_serial_id')
            np.testing.assert_array_equal(d[['nc_' + e for e in CNO]].values,
                                          official[['integrated_nonconformity_' + e for e in CNO]].values)
        np.testing.assert_array_equal(d.v8_status == 'unknown', d.global_status == 'unknown')
        d['available'] = run['available']
        for method in METHODS:
            np.testing.assert_equal((d[method + '_status'] == 'unavailable').sum(),
                                    len(d) if not run['available'] and arm != 'P10' else 0)
        d['truth'] = original.truth
        for method in METHODS:
            status = d[method + '_status']
            d[method + '_element'] = d[method + '_vote'].where(status == 'predicted')
            d[method + '_output'] = d[method + '_element'].fillna(status)
        yield arm, d, original.support == 0


def method_scores(d, method):
    subset = d.rename(columns={method + '_' + k: 'p11_' + k for k in ('vote', 'status', 'element')})
    result = metrics(subset, 'P11')
    known = subset.truth != 'Other'
    accepted = subset.p11_status == 'predicted'
    right = subset.p11_vote == subset.truth
    result.update(correct=(right & accepted).sum(), wrong_accepted=(known & ~right & accepted).sum(),
                  correct_abstained=(right & ~accepted).sum(), ambiguous=(known & (subset.p11_status == 'ambiguous')).sum(),
                  rejected=(known & (subset.p11_status == 'unknown')).sum())
    return result


def transitions(d):
    old = d.v8_output == d.truth
    new = d.global_output == d.truth
    return dict(gains=(new & ~old).sum(), losses=(old & ~new).sum(),
                changed_votes=(d.v8_vote.fillna('') != d.global_vote.fillna('')).sum(),
                changed_outputs=(d.v8_output != d.global_output).sum(),
                missing=d.missing.sum(), recovered=(d.missing & new).sum(),
                no_overlap=(d.intersection == 0).where(d.intersection.notna()).mean(),
                jaccard=(d.intersection / (30 - d.intersection)).mean(),
                distance_reduction=d.reduction.mean(),
                v8_carbon_to_N=((d.truth == 'C') & (d.v8_output == 'N')).sum(),
                global_carbon_to_N=((d.truth == 'C') & (d.global_output == 'N')).sum(),
                newly_wrong=(old & ~new & (d.global_status == 'predicted')).sum(),
                newly_correct_from_wrong=(~old & new & (d.v8_status == 'predicted')).sum())


def save(rows, name, keys):
    table = pd.DataFrame(rows)
    table.to_csv(DEST / (name + '.csv'), index=False)
    for suffix, subset in [('', table), ('_conditional', table[table.available])]:
        groups = subset.drop(columns=['seed', 'available']).groupby(keys)
        summary = groups.agg(['mean', 'std'])
        summary.columns = ['_'.join(pair) for pair in summary.columns]
        summary['n'] = groups.size()
        summary.to_csv(DEST / (name + suffix + '_summary.csv'))


def crossovers(series):
    """Adjacent sign changes and measured ties, without a monotonicity assumption."""
    previous = None
    for sigma, delta in series.dropna().sort_index().items():
        if delta == 0:
            yield sigma, sigma, delta, delta, sigma
        elif previous is not None and previous[1] * delta < 0:
            left, start = previous
            yield left, sigma, start, delta, left - start * (sigma - left) / (delta - start)
        previous = sigma, delta


def save_crossovers(pairs):
    full = pd.DataFrame(pairs).query("arm in ['P00', 'P11']")
    rows = []
    for name, group_rows in full.groupby('group'):
        # The number of known atoms is fixed within each group.
        counts = group_rows.pivot(index='sigma', columns='seed', values='delta_correct')
        control = counts.loc[0, 0]
        counts = counts.drop(columns=0)
        counts.loc[0] = control
        if counts.isna().any().any():
            raise ValueError('Missing paired KEA observation')
        for failed in group_rows[~group_rows.available].itertuples():
            counts.loc[failed.sigma, failed.seed] = np.nan
        counts['mean'] = counts.mean(axis=1)
        for seed, series in counts.items():
            rows.extend((name, seed, *row) for row in crossovers(series))
    pd.DataFrame(rows, columns=['group', 'seed', 'lower_sigma', 'upper_sigma', 'lower_net_correct',
                                'upper_net_correct', 'linear_estimate']).to_csv(DEST / 'crossovers.csv', index=False)


def analyze():
    model = json.loads(MODEL.read_text())
    refs = np.array([[struct.unpack('>d', bytes.fromhex(h))[0] for h in row]
                     for row in model['states']['integrated']['references']])
    baseline, scores, pairs, effects, confusion = {}, [], [], [], []
    for seed, sigma in matrix(STUDY['seeds']):
        kea = {}
        for arm, d, missing in checked_arms(seed, sigma):
            if arm == 'P00':
                baseline_missing = missing
            d['missing'] = baseline_missing if arm == 'P01' else missing
            available = bool(d.available.iloc[0])
            if available or arm == 'P10':
                x = d[['x0', 'x1', 'x2', 'x3', 'x4']].values
                ids = [np.array([list(map(int, row.split())) for row in d[m + '_neighbors']]) for m in METHODS]
                d['intersection'] = (ids[0][:, :, None] == ids[1][:, None, :]).sum(axis=(1, 2))
                local, direct = [np.square(x[:, None, :] - refs[k]).sum(axis=(1, 2)) for k in ids]
                if np.any(direct > local + 1e-12) or np.any(local <= 0):
                    raise ValueError('Unexpected neighbor distance')
                d['reduction'] = 1 - direct/local
            else:
                d['intersection'] = d['reduction'] = np.nan
            for name in GROUPS:
                subset = group(d, name)
                info = dict(seed=seed, sigma=sigma, group=name, arm=arm, available=available)
                results = {}
                for method in METHODS:
                    key = (name, method)
                    m = method_scores(subset, method)
                    if arm == 'P00':
                        baseline[key] = m
                    results[method] = m
                    kea[name, method, arm] = m[KEA]
                    scores.append(dict(**info, method=method, **m, change=m[KEA]-baseline[key][KEA]))
                    for (truth, output), n in subset.groupby(['truth', method + '_output']).size().items():
                        confusion.append(dict(**info, method=method, truth=truth, output=output, count=n))
                diff = {k: v - results['v8'][k] for k, v in results['global'].items()}
                changes = transitions(subset)
                if diff['correct'] != changes['gains'] - changes['losses']:
                    raise ValueError('Unbalanced paired counts')
                relative = diff[KEA] - (baseline[name, 'global'][KEA] - baseline[name, 'v8'][KEA])
                pairs.append(dict(**info, **changes, **{'delta_' + k: v for k, v in diff.items()},
                                  change_difference=relative))
        if seed:
            for (name, method), b in baseline.items():
                g, s, total = [kea[name, method, arm] - b[KEA] for arm in ('P10', 'P01', 'P11')]
                effects.append(dict(seed=seed, sigma=sigma, group=name, method=method, available=available,
                                    geometry=g, signal=s, interaction=total-g-s, total=total))
    keys = ['sigma', 'group']
    save(scores, 'performance', keys + ['arm', 'method'])
    save(pairs, 'paired', keys + ['arm'])
    save_crossovers(pairs)
    save(effects, 'effects', keys + ['method'])
    pd.DataFrame(confusion).to_csv(DEST / 'confusion.csv', index=False)


if __name__ == '__main__':
    os.environ.update(OMP_NUM_THREADS='4', OMP_THREAD_LIMIT='4')
    replay()
    analyze()
