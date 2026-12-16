"""Paired v9, pooled calibration and K comparisons on the frozen 29 snapshots."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from analyze_sensitivity import CNO, GROUPS, group, metrics
from run_sensitivity_study import REF, STUDY, matrix, sha

DEST = Path('output/element-v10')
KS = (15, 30, 50, 100)
KEA = 'known_effective_accuracy'
MINIMUM = dict.fromkeys(['closed_accuracy', 'closed_balanced_accuracy', 'known_coverage', KEA,
                         'C_recall', 'N_recall', 'O_recall', 'S_unknown_recall', 'other_unknown_recall'], .8)
MAXIMUM = {'unknown_false_acceptance': .2, 'known_false_rejection': .1}


def select(scores):
    candidates = scores[scores.passed == 44]
    if candidates.empty:
        candidates = scores
    best = candidates.loc[candidates.Q.idxmax()]
    close = candidates[(best.Q - candidates.Q <= .005 + 1e-12) &
                       (best.V - candidates.V <= .01 + 1e-12) &
                       (best.R - candidates.R <= .01 + 1e-12)]
    return int(best.K), int(close.K.min())


def decisions(frame, k, cuts):
    vote = frame[f'k{k}'].fillna('').to_numpy()
    ok = frame[CNO].to_numpy() <= cuts
    accepted = (ok & (vote[:, None] == np.array(CNO))).any(axis=1)
    status = np.select([vote == '', accepted, ok.any(axis=1)],
                       ['unavailable', 'predicted', 'ambiguous'], default='unknown')
    return frame[['Z', 'main', 'truth']].assign(p11_vote=vote, p11_status=status,
                                               p11_element=np.where(accepted, vote, ''))


def summarize(d):
    result = metrics(d, 'P11')
    known = d.truth != 'Other'
    result.update(other_unknown_recall=(d.loc[~known, 'p11_status'] == 'unknown').mean(),
                  wrong_accepted=(known & (d.p11_status == 'predicted') & (d.truth != d.p11_element)).sum(),
                  carbon_to_N=((d.truth == 'C') & (d.p11_element == 'N')).sum())
    return result


def evaluate():
    inputs = json.loads((DEST / 'inputs.json').read_text())
    original = np.array(REF['v9_baseline']['cutoffs'])
    cuts = np.array([inputs['cutoffs'][c]['cutoff'] for c in CNO])
    assert np.all(cuts >= original)
    expected = [('9KAY', s, a) for s, a in matrix(STUDY['seeds'])] + [(p, 0, 0) for p in REF['pooled_members']]
    assert [(r['pdb'], r['seed'], r['sigma']) for r in inputs['runs']] == expected
    perf, confusion, pooled = [], [], {}

    def record(d, **key):
        for name in GROUPS:
            part = group(d, name)
            perf.append(dict(**key, group=name, **summarize(part)))
            output = part.p11_element.where(part.p11_status == 'predicted', part.p11_status)
            for (truth, prediction), n in part.groupby(['truth', output.rename('prediction')]).size().items():
                confusion.append(dict(**key, group=name, truth=truth, prediction=prediction, count=n))

    for run in inputs['runs']:
        pdb, seed, sigma = run['pdb'], run['seed'], run['sigma']
        stem = pdb + (f'_{seed}_{sigma:.2f}' if seed else '')
        path = DEST / (stem + '.csv')
        raw = pd.read_csv(path, index_col='serial', dtype={f'k{k}': str for k in KS})
        raw['truth'] = raw.Z.map({6: 'C', 7: 'N', 8: 'O'}).fillna('Other')
        if run['available']:
            source = Path(run['baseline']) / (pdb + '_element_prediction.csv')
            assert sha(source) == run['csv_sha256']
            saved = pd.read_csv(source, index_col='atom_serial_id')
        for arm, frame in raw.groupby('arm'):
            assert frame.index.is_unique
            valid = run['available'] or arm == 'P10'
            assert (frame.neighbors.notna() == valid).all()
            base = decisions(frame, 15, original)
            if arm in ('P00', 'P11') and valid:
                np.testing.assert_array_equal(saved.index, frame.index)
                for field, target in [('candidate_element', 'vote'), ('prediction_status', 'status'),
                                      ('predicted_element', 'element')]:
                    np.testing.assert_array_equal(saved[field].fillna(''), base['p11_' + target])
                np.testing.assert_array_equal(frame[CNO], saved[['integrated_nonconformity_' + c for c in CNO]])
            for variant in ['v9', *map(str, KS)]:
                d = base if variant == 'v9' else decisions(frame, int(variant), cuts)
                if variant == '15':
                    accepted = base.p11_status == 'predicted'
                    assert (d.p11_element[accepted] == base.p11_element[accepted]).all()
                    unknown = d.p11_status == 'unknown'
                elif variant != 'v9':
                    assert (d.p11_status == 'unknown').equals(unknown)
                if pdb != '9KAY':
                    pooled.setdefault(variant, []).append(d)
                record(d, variant=variant, pdb=pdb, seed=seed, sigma=sigma, arm=arm, available=run['available'])
    for key, parts in pooled.items():
        record(pd.concat(parts, ignore_index=True), variant=key, pdb='Pooled', seed=0, sigma=0, arm='P00', available=True)
    pd.DataFrame(confusion).to_csv(DEST / 'confusion.csv', index=False)
    p = pd.DataFrame(perf)
    p.to_csv(DEST / 'performance.csv', index=False)
    val = p[(p.pdb != '9KAY') & (p.group == 'all')]
    gates = []
    for row in val.to_dict('records'):
        for key, bound in (MINIMUM | MAXIMUM).items():
            actual = row[key]
            margin = actual - bound if key in MINIMUM else bound - actual
            gates.append(dict(variant=row['variant'], pdb=row['pdb'], metric=key, actual=actual,
                              requirement=bound, margin=margin, passed=margin >= 0))
    gates = pd.DataFrame(gates)
    gates.to_csv(DEST / 'gates.csv', index=False)
    study = p[p.pdb == '9KAY']
    curve, effects, scores = [], [], []
    for key, rows in study.groupby('variant', sort=False):
        data = rows[(rows.group == 'all') & rows.arm.isin(['P00', 'P11'])]
        baseline = data.loc[data.arm == 'P00', KEA].item()
        v = val[(val.variant == key) & (val.pdb != 'Pooled')][KEA].mean()
        areas = []
        for scope, subset in [('conditional', data[data.available]), ('end_to_end', data)]:
            means = subset.groupby('sigma')[KEA].mean()
            np.testing.assert_array_equal(means.index, [0, *STUDY['sigma_angstrom']])
            areas.append(np.trapezoid(means, x=means.index.to_numpy()) / .05)
            for sigma, reps in subset.groupby('sigma'):
                info = dict(variant=key, scope=scope, sigma=sigma, n=len(reps))
                for metric in [KEA, 'closed_accuracy', 'N_recall', 'N_precision', 'known_coverage',
                               'known_false_rejection', 'unknown_false_acceptance']:
                    info[metric] = reps[metric].mean()
                    info[metric + '_sd'] = reps[metric].std()
                curve.append(dict(**info, loss=baseline-info[KEA]))
        for name, part in rows.groupby('group'):
            b = part[part.arm == 'P00'][KEA].item()
            for (seed, sigma, qualified), arms in part[part.seed != 0].groupby(['seed', 'sigma', 'available']):
                a = arms.set_index('arm')[KEA]
                effects.append(dict(variant=key, group=name, seed=seed, sigma=sigma, available=qualified,
                                    P00=b, **a, geometry=a.P10-b, signal=a.P01-b,
                                    interaction=a.P11-a.P10-a.P01+b, total=a.P11-b))
        scores.append(dict(K=key, V=v, R=areas[0], end_to_end=areas[1], loss=baseline-areas[0],
                           Q=(v+areas[0])/2, passed=gates[gates.variant == key].passed.sum()))
    pd.DataFrame(curve).to_csv(DEST / 'curves.csv', index=False)
    pd.DataFrame(effects).to_csv(DEST / 'effects.csv', index=False)
    table = pd.DataFrame(scores)
    table.to_csv(DEST / 'scores.csv', index=False)
    print(table.to_string(index=False))
    print('Highest Q and selected K:', select(table[table.K != 'v9'].astype({'K': int})))


if __name__ == '__main__':
    evaluate()
