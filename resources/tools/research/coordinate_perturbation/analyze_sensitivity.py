"""Paired analysis. Each seed, not each atom, is one repetition."""
import argparse
import hashlib
import json
import struct

import numpy as np
import pandas as pd

from run_sensitivity_study import MODEL, OUT, REF, STUDY, directory, matrix, sha

PDB = STUDY['pdb']
FEATURES = ['sum2', 'mean4', 'mean3', 'mean2', 'magnitude', 'relative_width', 'fraction', 'shell_contrast', 'angular_dispersion', 'distance', 'amplitude', 'width', 'charge']
CNO = list('CNO')
GROUPS = ['all', 'main_chain', 'side_chain']


def read_run(seed, sigma):
    pdb = PDB
    folder = directory(seed, sigma)
    q = json.loads((folder / 'qualification.json').read_text())
    csv = folder / 'diagnostics.csv'
    if sha(csv) != json.loads((folder / 'diagnostics.json').read_text())['csv']:
        raise ValueError(f'Changed diagnostics in {folder}')
    d = pd.read_csv(csv, index_col='atom_serial_id', dtype={'p01_vote': str, 'p01_element': str, 'top15': str})
    serials = ''.join(f'{x}\n' for x in d.index)
    if hashlib.sha256(serials.encode()).hexdigest() != STUDY['output_serial_sha256']:
        raise ValueError(f'Changed canonical Output serials in {folder}')
    d['truth'] = d.Z.map({6: 'C', 7: 'N', 8: 'O'}).fillna('Other')
    d['available'] = q['available']
    d['pdb'] = pdb
    run = dict(pdb=pdb, seed=seed, sigma=sigma, targets=len(d), donor_rate=d.donor_rate.iloc[0],
               **{k: q[k] for k in ['exit_code', 'qualified', 'available', 'seconds', 'reasons',
                                    'sweeps', 'stop_reasons', 'residual_norm', 'snapshot_sha256']})
    if seed:
        info = json.loads((folder / (pdb + '.json')).read_text())
        run.update({k: info[k] for k in ['mean', 'rms', 'p95', 'eligible', 'vectors_sha256']})
    else:
        run.update(mean=0., rms=0., p95=0.)
    if q['available']:
        stem = folder / (pdb + '_element_prediction')
        meta = json.loads((folder / (stem.name + '_metadata.json')).read_text())
        if (sha(stem.with_suffix('.csv')) != meta['csv_sha256']
                or meta['artifact_sha256'] != STUDY['classifier_sha256']):
            raise ValueError(f'Changed predictions in {folder}')
        pop = meta['joint_population']
        run.update(pop, boundary_rate=(pop['lower_width_bound'] + pop['upper_width_bound']) /
                   (pop['accepted_output'] + pop['accepted_buffer']))
        pred = pd.read_csv(stem.with_suffix('.csv'), index_col='atom_serial_id')
        if not pred.index.equals(d.index) or not d.index.is_unique:
            raise ValueError(f'Prediction population mismatch in {folder}')
        d['p11_vote'] = pred.candidate_element
        d['p11_element'] = pred.predicted_element
        d['p11_status'] = pred.prediction_status
        d['ratio'] = np.nan
        for e, cutoff in zip(CNO, REF['formal_model']['cutoffs']):
            idx = d.truth == e
            d.loc[idx, 'ratio'] = pred.loc[idx, 'integrated_nonconformity_' + e] / cutoff
    else:
        d['p11_status'] = 'unavailable'
        d['p11_vote'] = d['p11_element'] = ''
        d['ratio'] = np.nan
    return d, run


def group(d, name):
    return d if name == 'all' else d[d.main == int(name == 'main_chain')]


def outcomes(d, arm):
    prefix = 'p11' if arm == 'P00' else arm.lower()
    truth = d.truth.to_numpy()
    outcome = np.where(d[prefix + '_status'] == 'predicted', d[prefix + '_element'], d[prefix + '_status'])
    vote = d[prefix + '_vote'].fillna('').to_numpy()
    return truth, outcome, vote


def metrics(d, arm):
    truth, pred, vote = outcomes(d, arm)
    known = truth != 'Other'
    accepted = np.isin(pred, CNO)
    correct = truth == pred
    rejected = pred == 'unknown'
    sulfur = d.Z.to_numpy() == 16

    def rate(event, mask):
        return event[mask].mean() if mask.any() else np.nan

    result = dict(targets=len(d), known=known.sum(), unknown=(~known).sum(),
                  false_accepts=(accepted & ~known).sum(),
                  closed_accuracy=rate(vote == truth, known),
                  closed_balanced_accuracy=np.mean([rate(vote == e, truth == e) for e in CNO]),
                  known_effective_accuracy=rate(correct, known), known_coverage=rate(accepted, known),
                  known_false_rejection=rate(rejected, known), unknown_false_acceptance=rate(accepted, ~known),
                  S_unknown_recall=rate(rejected, sulfur), ambiguous_rate=(pred == 'ambiguous').mean(),
                  unavailable_rate=(pred == 'unavailable').mean())
    for e in CNO:
        result[e + '_recall'] = rate(correct, truth == e)
        result[e + '_precision'] = rate(correct, pred == e)
        result[e + '_kfr'] = rate(rejected, truth == e)
    return result


def verify_baseline():
    d, _ = read_run(0, 0)
    labels = ''.join(f'{i} {z}\n' for i, z in zip(d.index, d.Z))
    if hashlib.sha256(labels.encode()).hexdigest() != STUDY['output_labels_sha256']:
        raise ValueError('Unexpected 9KAY A population')
    for field in ('vote', 'element', 'status'):
        if not d['p10_' + field].fillna('').equals(d['p11_' + field].fillna('')):
            raise ValueError(f'P00 driver and CLI disagree on {field}')
    print('9KAY A baseline verified', flush=True)


def jaccard(a, b):
    left, right = set(a.split()), set(b.split())
    return len(left & right) / len(left | right) if left or right else 1.


def paired(base, d):
    if not d[['Z', 'main']].equals(base[['Z', 'main']]):
        raise ValueError('Changed targets, labels or chain groups')
    for c in FEATURES:
        d['delta_' + c] = d[c] - base[c]
    for c in ['members', 'top15']:
        d[c + '_jaccard'] = [jaccard(x, y) for x, y in zip(base[c].fillna(''), d[c].fillna(''))]
    d['top15_jaccard'] = d.top15_jaccard.where(d.top15.notna() & base.top15.notna())
    d['switch'] = d.nearest != base.nearest
    d['gain'] = d['count'] > base['count']
    d['loss'] = d['count'] < base['count']
    d['same'] = d['count'] == base['count']
    d['absent'] = (d.support == 0).astype(float).where(d.support.notna())
    d['incompatible'] = (d.ratio > 1).astype(float).where(d.ratio.notna())
    d['correct_vote_incompatible'] = d.incompatible.where(d.p11_vote == d.truth)
    return d


def frozen_scales():
    def number(hex_bits):
        return struct.unpack('>d', bytes.fromhex(hex_bits))[0]

    state = json.loads(MODEL.read_text())['states']['integrated']
    return {name: number(col['multiplier']) / number(col['mad_denominator'])
            for name, col in zip(FEATURES[:9], state['columns'], strict=True)}


def diagnostics(d, scales):
    fields = ['gain', 'loss', 'same', 'switch', 'members_jaccard', 'top15_jaccard', 'support',
              'absent', 'incompatible', 'correct_vote_incompatible']
    result = d[fields].mean().to_dict()
    known = d.truth != 'Other'
    voted = known & d.p11_vote.isin(CNO)
    correct = voted & (d.p11_vote == d.truth)
    result.update(ratio_n=d.ratio.count(), signal_n=d.magnitude.count(),
                  no_vote=(known & ~voted).sum(),
                  missing_class=(voted & (d.support == 0)).sum(),
                  wrong_with_support=(voted & ~correct & (d.support > 0)).sum(),
                  correct_abstained=(correct & (d.p11_status != 'predicted')).sum(),
                  correct_accepted=(correct & (d.p11_status == 'predicted')).sum())
    for name in FEATURES:
        delta = d['delta_' + name]
        result[name + '_bias'] = delta.mean()
        result[name + '_mae'] = delta.abs().mean()
        result[name + '_rmse'] = np.sqrt((delta**2).mean())
    for name, scale in scales.items():
        result[name + '_scaled_rmse'] = result[name + '_rmse'] * scale
    for e in CNO:
        result[e + '_incompatible'] = d.loc[d.truth == e, 'incompatible'].mean()
    return result


def summarize(records, name, keys):
    frame = pd.DataFrame(records)
    frame.to_csv(OUT / (name + '.csv'), index=False)
    numeric = frame.drop(columns=['seed', *keys]).select_dtypes(include=['number', 'bool'])
    stats = numeric.groupby([frame[k] for k in keys]).agg(['mean', 'std', 'count'])
    stats.columns = ['_'.join(pair) for pair in stats.columns]
    stats.to_csv(OUT / (name + '_summary.csv'))


def analyze(seeds):
    verify_baseline()
    scales = frozen_scales()
    runs, scores, stability, effects = [], [], [], []
    for seed, sigma in matrix(seeds):
        d, run = read_run(seed, sigma)
        runs.append(run)
        if not seed:
            base = d.copy()
        paired(base, d)
        d.to_csv(directory(seed, sigma) / 'atoms.csv.gz', compression={'method': 'gzip', 'compresslevel': 2, 'mtime': 0})
        for name in GROUPS:
            info = dict(seed=seed, sigma=sigma, group=name)
            subset = group(d, name)
            stability.append(dict(**info, **diagnostics(subset, scales)))
            baseline = metrics(group(base, name), 'P00')
            kea = {'P00': baseline['known_effective_accuracy']}
            for arm in (['P10', 'P01', 'P11'] if seed else ['P00']):
                values = metrics(subset, arm)
                kea[arm] = values['known_effective_accuracy']
                deltas = {'delta_' + k: val - baseline[k] for k, val in values.items()}
                scores.append(dict(**info, available=run['available'], arm=arm, **values, **deltas))
            if seed:
                g, s = kea['P10'] - kea['P00'], kea['P01'] - kea['P00']
                total = kea['P11'] - kea['P00']
                effects.append(dict(**info, available=run['available'], **kea, geometry=g,
                                    signal=s, interaction=total-g-s, total=total))
    summarize(runs, 'runs', ['sigma'])
    keys = ['sigma', 'group']
    summarize(stability, 'stability', keys)
    for rows, name, fields in [(scores, 'performance', keys + ['arm']), (effects, 'effects', keys)]:
        for row in rows:
            row['scope'] = 'end_to_end'
        conditional = [dict(r, scope='conditional') for r in rows if r['available']]
        summarize(rows + conditional, name, fields + ['scope'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pilot', action='store_true')
    args = parser.parse_args()
    analyze(STUDY['seeds'][:1] if args.pilot else STUDY['seeds'])
