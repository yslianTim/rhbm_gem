"""Independent voting, full-sort and rejection checks on the paired experiment."""
import json
import struct
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from analyze_knn_sweep import CNO, DEST, KS, decisions
from run_sensitivity_study import DRIVER, MODEL, REF, sha


def verify():
    def decode(h):
        return struct.unpack('>d', bytes.fromhex(h))[0]

    model = json.loads(MODEL.read_text())
    state = model['states']['integrated']
    refs = np.array([[decode(h) for h in row] for row in state['references']])
    labels = np.array([row[2] for row in model['identities']])
    priors = np.array([decode(h) for h in state['priors']])
    cuts = np.array([decode(h) for h in model['rejection']['integrated']['cutoffs']])
    assert sha(MODEL) == REF['formal_model']['sha256']
    np.testing.assert_array_equal(cuts, REF['formal_model']['cutoffs'])
    actual = pd.read_csv(DEST / 'scores.csv')
    assert set(actual.K) == set(KS)
    validation, curve = [], {}
    total = samples = 0
    runs = REF['knn_study']['runs']
    for r in runs:
        seed, sigma, pdb = r['seed'], r['sigma'], r['pdb']
        stem = pdb + (f'_{seed}_{sigma:.2f}' if seed else '')
        folder = Path(r['baseline'])
        assert sha(folder / (pdb + '_element_prediction.csv')) == r['csv_sha256']
        if not seed:
            assert r['csv_sha256'] == REF['verification']['regression_replay'][pdb]['v14_csv']
        frame = pd.read_csv(DEST / (stem + '.csv'), index_col='serial')
        d = frame[frame.neighbors.notna()]
        ids = np.array([np.fromstring(row.strip(), sep=' ', dtype=int) for row in d.neighbors])
        assert ids.shape == (len(d), 100) and ids.min() >= 0 and ids.max() < len(refs)
        assert (np.diff(np.sort(ids, axis=1), axis=1) > 0).all()
        for k in KS:
            votes = np.stack([(labels[ids[:, :k]] == z).sum(axis=1) for z in range(3)], axis=1)
            winner = np.argmax(votes / np.sqrt(priors), axis=1)
            np.testing.assert_array_equal(np.array(CNO)[winner], d[f'k{k}'])
        x = d[['x0', 'x1', 'x2', 'x3', 'x4', 'x5', 'x6', 'x7', 'x8']].to_numpy()
        for i in range(0, len(d), 80):
            sq = np.square(refs[:, 0] - x[i, 0])
            for j in range(1, x.shape[1]):
                sq += np.square(refs[:, j] - x[i, j])
            np.testing.assert_array_equal(np.argsort(sq, kind='stable')[:100], ids[i])
            minima = [sq[labels == z].min() for z in range(3)]
            np.testing.assert_allclose(minima, d[CNO].to_numpy()[i], rtol=1e-10, atol=1e-14)
            samples += 1
        total += len(d)
        frame['truth'] = frame.Z.map({6: 'C', 7: 'N', 8: 'O'}).fillna('Other')
        if seed:
            diagnostics = DEST / (stem + '_diagnostics.csv')
            subprocess.run([DRIVER, MODEL, pdb, runs[0]['snapshot'], r['snapshot'],
                            'pass' if r['available'] else 'fail', diagnostics], check=True)
            mixed = pd.read_csv(diagnostics, index_col='atom_serial_id')
        for arm, part in frame.groupby('arm'):
            result = decisions(part, 15, cuts)
            if arm in ('P00', 'P11'):
                if not r['available']:
                    assert (result.p11_status == 'unavailable').all()
                    continue
                csv = folder / (pdb + '_element_prediction.csv')
                meta = json.loads(csv.with_name(csv.stem + '_metadata.json').read_text())
                assert meta['csv_sha256'] == sha(csv) and meta['artifact_sha256'] == sha(MODEL)
                pred = pd.read_csv(csv, index_col='atom_serial_id')
                cols = ['candidate_element', 'prediction_status', 'predicted_element']
                np.testing.assert_array_equal(part[CNO], pred[['integrated_nonconformity_' + c for c in CNO]])
                known = part.truth.isin(CNO)
                kea = (pred.loc[known, 'predicted_element'].fillna('') == part.loc[known, 'truth']).mean()
                if pdb == '9KAY':
                    curve.setdefault(sigma, []).append(kea)
                else:
                    validation.append(kea)
            else:
                pred = mixed
                cols = [arm.lower() + suffix for suffix in ['_vote', '_status', '_element']]
            np.testing.assert_array_equal(result.index, pred.index)
            np.testing.assert_array_equal(result[['p11_vote', 'p11_status', 'p11_element']],
                                          pred[cols].astype('string').fillna(''))
        print(stem, 'verified', len(d), flush=True)
    sigmas = sorted(curve)
    v = np.mean(validation)
    means = [np.mean(curve[s]) for s in sigmas]
    np.testing.assert_array_equal(sigmas, REF['map_signal']['sigma_angstrom'])
    np.testing.assert_allclose(means, REF['map_signal']['9KAY_mean_kea'], rtol=0, atol=1e-14)
    r_area = np.trapezoid(means, x=sigmas) / sigmas[-1]
    np.testing.assert_allclose(actual.loc[actual.K == 15, ['V', 'R', 'Q']].to_numpy(),
                               [[v, r_area, (v + r_area) / 2]])
    print(total, 'queries,', samples, 'independent full sorts')


if __name__ == '__main__':
    verify()
