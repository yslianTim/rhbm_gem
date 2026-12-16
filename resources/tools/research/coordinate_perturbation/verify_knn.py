"""Independent NumPy checks against the saved comparison and original study."""
import json
import struct

import numpy as np
import pandas as pd

from run_sensitivity_study import matrix
from compare_knn import CNO, DEST, METHODS, MODEL, OUT, STUDY, checked_arms, directory, sha


def decode(bits):
    return struct.unpack('>d', bytes.fromhex(bits))[0]


def verify():
    manifest = json.loads((DEST / 'manifest.json').read_text())
    np.testing.assert_equal(sha(MODEL), STUDY['classifier_sha256'])
    model = json.loads(MODEL.read_text())
    state = model['states']['integrated']
    refs = np.array([[decode(h) for h in row] for row in state['references']])
    labels = np.array([row[2] for row in model['identities']])
    priors = np.array([decode(h) for h in state['priors']])
    cuts = np.array([decode(h) for h in model['rejection']['integrated']['cutoffs']])
    np.testing.assert_array_equal(cuts, manifest['cutoffs'])
    expected = list(matrix(STUDY['seeds']))
    np.testing.assert_equal([(r['seed'], r['sigma']) for r in manifest['runs']], expected)
    np.testing.assert_equal(len(set(r['snapshot'] for r in manifest['runs'])), len(expected))
    valid = [r['run'] for r in manifest['runs'] if r['available']]
    np.testing.assert_equal(len(set(valid)), len(valid))
    count = samples = 0
    for run in manifest['runs']:
        seed, sigma = run['seed'], run['sigma']
        folder = directory(seed, sigma)
        np.testing.assert_equal(sha(folder / 'snapshot.sqlite'), run['snapshot'])
        np.testing.assert_equal(sha(DEST / (folder.name + '.csv')), run['predictions'])
        for arm, d, _ in checked_arms(seed, sigma):
            x = d[['x0', 'x1', 'x2', 'x3', 'x4']].to_numpy()
            if not run['available'] and arm != 'P10':
                fields = ['x0', 'x1', 'x2', 'x3', 'x4', 'nc_C', 'nc_N', 'nc_O',
                          'v8_neighbors', 'global_neighbors', 'v8_vote', 'global_vote']
                np.testing.assert_equal(d[fields].notna().sum().sum(), 0)
                continue
            if arm == 'P00':
                initial = x
            elif arm == 'P10':
                np.testing.assert_array_equal(initial[:, 2:], x[:, 2:])
                geometry = x[:, :2]
            elif arm == 'P01':
                np.testing.assert_array_equal(initial[:, :2], x[:, :2])
                signal = x[:, 2:]
            else:
                np.testing.assert_array_equal(x, np.column_stack((geometry, signal)))
            scores = d[['nc_C', 'nc_N', 'nc_O']].to_numpy()
            for method in METHODS:
                ids = np.array([list(map(int, row.split())) for row in d[method + '_neighbors']])
                np.testing.assert_equal(ids.shape, (1257, 15))
                if method == 'global':
                    direct = ids
                votes = np.stack([(labels[ids] == z).sum(axis=1) for z in range(3)], axis=1)
                winner = np.argmax(votes / np.sqrt(priors), axis=1)
                np.testing.assert_array_equal(d[method + '_vote'], np.array(CNO)[winner])
                ok = scores <= cuts
                status = np.where(ok[np.arange(len(d)), winner], 'predicted',
                                  np.where(ok.any(axis=1), 'ambiguous', 'unknown'))
                np.testing.assert_array_equal(d[method + '_status'], status)
            for i in range(0, len(d), 40):
                sq = np.square(refs[:, 0] - x[i, 0])
                for j in range(1, 5):
                    sq += np.square(refs[:, j] - x[i, j])
                top = np.argpartition(sq, 14)[:15]
                np.testing.assert_array_equal(direct[i], top[np.argsort(sq[top])])
                minima = [sq[labels == z].min() for z in range(3)]
                np.testing.assert_allclose(minima, scores[i], rtol=1e-10, atol=1e-14)
                samples += 1
            count += len(d)
    arms = 1 + 3 * (len(expected) - 1) - 2 * (len(expected) - len(valid))
    np.testing.assert_equal(count, arms * STUDY['output_targets'])
    previous = pd.read_csv(OUT / 'performance.csv').query("scope == 'end_to_end'")
    current = pd.read_csv(DEST / 'performance.csv').query("method == 'v8'")
    keys = ['seed', 'sigma', 'group', 'arm']
    cols = current.columns.intersection(previous.columns)
    pd.testing.assert_frame_equal(current[cols].set_index(keys).sort_index(),
                                  previous[cols].set_index(keys).sort_index(), check_exact=True)
    print(f'{len(expected)} snapshots, {len(valid)} available, {count} paired votes, {samples} exhaustive reference checks passed.')


if __name__ == '__main__':
    verify()
