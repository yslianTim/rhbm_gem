"""Independent checks on all runs, including brute-force geometry distances."""
import argparse
import json
from pathlib import Path
import struct

import gemmi
import numpy as np
import pandas as pd

from analyze_sensitivity import frozen_scales, read_run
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

    coords = np.array([[value(x) for x in row[:2]] for row in state['references']])
    labels = np.array([row[2]+6 for row in model['identities']])
    scales = np.array(list(frozen_scales().values())[:2])
    center = np.array([value(c['lower'])/value(c['multiplier']) for c in state['columns'][:2]])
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
        ids = np.array([list(map(int, t.split())) for t in d.top30])
        if ids.shape != (len(d), 30) or (np.diff(np.sort(ids, axis=1), axis=1) == 0).any():
            raise ValueError(f'Invalid candidate set in {folder}')
        mask = d.Z.isin([6, 7, 8])
        support = (labels[ids] == d.Z.to_numpy()[:, None]).mean(axis=1)
        np.testing.assert_allclose(d.support[mask], support[mask])
        for i in range(0, len(d), 40):
            x = (np.array([d.sum2.iloc[i], d.distance.iloc[i]]) - center) * scales
            sq = np.square(coords[:, 0]-x[0]) + np.square(coords[:, 1]-x[1])
            np.testing.assert_allclose(sq[ids[i]], np.sort(np.partition(sq, 29)[:30]), rtol=1e-8, atol=1e-13)
        print(folder.name, 'verified')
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
