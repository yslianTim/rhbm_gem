"""Independent checks on all runs, including independent nine-dimensional search and open-set decisions."""
import argparse
import json
from pathlib import Path
import struct

import gemmi
import numpy as np
import pandas as pd

from analyze_sensitivity import CNO, read_run
from perturb_atomic_model import sites
from run_sensitivity_study import MODEL, OUT, STUDY, directory, matrix, sha


def verify(source):
    if sha(source) != STUDY['model_sha256'] or sha(MODEL) != STUDY['classifier_sha256']:
        raise ValueError('Source or classifier changed')
    original = gemmi.cif.read_file(str(source))
    rows = sites(original)
    xyz = np.array([[float(row[j]) for j in (1, 2, 3)] for row in rows])
    model = json.loads(MODEL.read_text())
    state = model['states']['integrated']

    def value(h):
        return struct.unpack('>d', bytes.fromhex(h))[0]

    coords = np.array([[value(x) for x in row] for row in state['references']])
    labels = np.array([row[2]+6 for row in model['identities']])
    priors = np.array([value(h) for h in state['priors']])
    cutoffs = np.array([value(h) for h in model['rejection']['integrated']['cutoffs']])
    multiplier, lower, half_gap, denominator = [
        np.array([value(c[key]) for c in state['columns']])
        for key in ['multiplier', 'lower', 'half_gap', 'mad_denominator']]
    for seed, sigma in matrix(STUDY['seeds']):
        folder = directory(seed, sigma)
        d, run = read_run(seed, sigma)
        if sha(folder / 'snapshot.sqlite') != run['snapshot_sha256']:
            raise ValueError(f'Changed snapshot in {folder}')
        if seed:
            doc = gemmi.cif.read_file(str(folder / source.name))
            actual = sites(doc)
            # All 30,168 9KAY rows are finite and non-hydrogen.
            eps = np.load(directory(seed, .01) / '9KAY.npy')
            np.testing.assert_array_equal(eps, np.load(folder / '9KAY.npy'))
            positions = np.array([[float(row[j]) for j in (1, 2, 3)] for row in actual])
            np.testing.assert_allclose(positions, xyz + sigma * eps, atol=1e-12, rtol=0)
            for i in range(len(rows)):
                for j in (1, 2, 3):
                    actual[i][j] = rows[i][j]
            if original.as_string() != doc.as_string():
                raise ValueError(f'Non-coordinate change in {folder}')
        valid = d.p11_vote.isin(CNO)
        if not valid.equals(d.top15.notna()) or not valid.equals(d.p11_status != 'unavailable'):
            raise ValueError(f'Inconsistent availability in {folder}')
        if not run['available']:
            if valid.any() or d.support.notna().any() or d.p01_vote.notna().any():
                raise ValueError(f'Unexpected classification of failed JCE in {folder}')
            print(folder.name, 'verified unavailable', run['stop_reasons'])
            continue
        d = d[valid]
        ids = np.array([list(map(int, t.split())) for t in d.top15])
        if (ids.shape != (len(d), 15) or (ids < 0).any() or (ids >= len(labels)).any()
                or (np.diff(np.sort(ids, axis=1), axis=1) == 0).any()):
            raise ValueError(f'Invalid global neighbors in {folder}')
        mask = d.Z.isin([6, 7, 8])
        support = (labels[ids] == d.Z.to_numpy()[:, None]).mean(axis=1)
        np.testing.assert_allclose(d.support[mask], support[mask])
        votes = np.stack([(labels[ids] == z).mean(axis=1) for z in (6, 7, 8)], axis=1)
        winner = np.argmax(votes / np.sqrt(priors), axis=1)
        np.testing.assert_array_equal(d.p11_vote, np.array(CNO)[winner])
        pred = pd.read_csv(folder / (STUDY['pdb'] + '_element_prediction.csv'),
                           index_col='atom_serial_id').loc[d.index]
        np.testing.assert_allclose(votes, pred[['vote_' + e for e in CNO]], rtol=0, atol=2e-16)
        scores = pred[['integrated_nonconformity_' + e for e in CNO]].to_numpy()
        compatible = scores <= cutoffs
        status = np.where(compatible[np.arange(len(d)), winner], 'predicted',
                          np.where(compatible.any(axis=1), 'ambiguous', 'unknown'))
        np.testing.assert_array_equal(status, d.p11_status)
        np.testing.assert_array_equal(np.where(status == 'predicted', d.p11_vote, ''), d.p11_element.fillna(''))
        x = d[['x0', 'x1', 'x2', 'x3', 'x4', 'x5', 'x6', 'x7', 'x8']].to_numpy()
        raw = d[['sum2', 'mean4', 'mean3', 'mean2', 'magnitude', 'relative_width', 'fraction', 'shell_contrast', 'angular_dispersion']].to_numpy()
        expected = (raw * multiplier - lower - half_gap) / denominator
        np.testing.assert_allclose(x, expected, rtol=1e-10, atol=1e-11)
        for i in range(0, len(d), 40):
            sq = np.square(coords[:, 0] - x[i, 0])
            for j in range(1, x.shape[1]):
                sq += np.square(coords[:, j] - x[i, j])
            np.testing.assert_array_equal(ids[i], np.argsort(sq, kind='stable')[:15])
            minima = [sq[labels == z].min() for z in (6, 7, 8)]
            np.testing.assert_allclose(minima, scores[i], rtol=1e-10, atol=1e-14)
        print(folder.name, 'verified', len(d), 'votes,', len(range(0, len(d), 40)), 'full sorts')
    stability = pd.read_csv(OUT / 'stability.csv')
    stages = ['no_vote', 'missing_class', 'wrong_with_support', 'correct_abstained', 'correct_accepted']
    counts = stability[stability.group == 'all'][stages].sum(axis=1)
    np.testing.assert_array_equal(counts, np.full(len(list(matrix(STUDY['seeds']))), 1251))
    effects = pd.read_csv(OUT / 'effects.csv')
    np.testing.assert_allclose(effects.geometry + effects.signal + effects.interaction,
                               effects.P11 - effects.P00, atol=1e-14)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    verify(parser.parse_args().source)
