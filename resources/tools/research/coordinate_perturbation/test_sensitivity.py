from pathlib import Path
import tempfile
import unittest

import gemmi
import numpy as np
import pandas as pd

from analyze_knn_sweep import select
from analyze_sensitivity import FEATURES, diagnostics, jaccard, metrics, paired
from perturb_atomic_model import perturb, sites
from run_sensitivity_study import matrix, REF, STUDY


class SensitivityTest(unittest.TestCase):
    def test_knn_selection(self):
        scores = pd.DataFrame(dict(K=[15, 30, 50], Q=[.895, .900, .910],
                                   V=[.89, .90, .91], R=[.90, .90, .91], passed=[44, 44, 43]))
        self.assertEqual(select(scores), (30, 15))
        scores.loc[0, ['V', 'R']] = [.889, .901]
        self.assertEqual(select(scores), (30, 30))
        scores.passed = 43
        self.assertEqual(select(scores), (50, 50))

    def test_pairing_and_metadata(self):
        with tempfile.TemporaryDirectory() as temp:
            source = Path(temp) / 'original.cif'
            source.write_text("""data_test
_entry.id keep
loop_
_atom_site.type_symbol
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.label_alt_id
_atom_site.occupancy
C 1.3 2 3 A 0.6
C 4 5 6 B 0.4
H 1 2 3 . 1
D 1 2 3 . 1
T 1 2 3 . 1
N ? 2 3 . 1
O 1 2 3 . 1
""")
            original = gemmi.cif.read_file(str(source))
            rows = sites(original)
            for sigma in [0, *STUDY['sigma_angstrom']]:
                output = Path(temp) / f'{sigma}.cif'
                stats = perturb(source, output, sigma, 188)
                self.assertEqual(stats['eligible'], 3)
                if not sigma:
                    self.assertEqual(output.read_bytes(), source.read_bytes())
                    eps = np.load(output.with_suffix('.npy'))
                np.testing.assert_array_equal(eps, np.load(output.with_suffix('.npy')))
                doc = gemmi.cif.read_file(str(output))
                result = sites(doc)
                for i, vector in zip([0, 1, 6], eps):
                    for j, value in enumerate(vector, 1):
                        self.assertAlmostEqual(float(result[i][j]), float(rows[i][j]) + sigma * value)
                        result[i][j] = rows[i][j]
                self.assertEqual(doc.as_string(), original.as_string())
            with self.assertRaises(ValueError):
                perturb(source, source, .1, 1)
            with self.assertRaises(ValueError):
                perturb(source, Path(temp) / 'bad.cif', -1, 1)

    def test_unavailable_denominator(self):
        d = pd.DataFrame(dict(truth=['C', 'N', 'O', 'Other'], Z=[6, 7, 8, 16],
                              p11_status=['predicted', 'unknown', 'ambiguous', 'predicted'],
                              p11_element=['C', None, None, 'C'], p11_vote=['C', 'N', 'O', 'C']))
        m = metrics(d, 'P11')
        self.assertEqual(m['closed_accuracy'], 1.)
        self.assertEqual(m['C_precision'], .5)
        self.assertEqual(m['known_false_rejection'], 1/3)
        self.assertEqual(m['false_accepts'], 1)
        failed = d.assign(p11_element='', p11_vote='', p11_status='unavailable')
        result = metrics(failed, 'P11')
        self.assertEqual(result['unavailable_rate'], 1)
        self.assertEqual(result['known_effective_accuracy'], 0)
        self.assertEqual(jaccard('', ''), 1)
        self.assertEqual(jaccard('1 2', '2 3'), 1/3)

    def test_global_support_and_unavailable_are_distinct(self):
        base = pd.DataFrame(dict(Z=[6]*5, main=[1]*5, truth=['C']*5, nearest=[2]*5,
                                 members=['2']*5, count=[1]*5, top15=['1 2 3']*5))
        for name in FEATURES:
            base[name] = 1.
        d = base.assign(top15=[None, '1 2 4', '1 2 3', '1 2 3', '1 2 3'],
                        support=[np.nan, 0, .2, .8, 1], ratio=[np.nan, 2, 2, 2, .5],
                        p11_vote=['', 'N', 'O', 'C', 'C'],
                        p11_status=['unavailable', 'unknown', 'ambiguous', 'unknown', 'predicted'])
        result = diagnostics(paired(base, d), {})
        self.assertTrue(np.isnan(d.top15_jaccard.iloc[0]))
        self.assertEqual(result['absent'], .25)
        self.assertEqual(result['top15_jaccard'], .875)
        for stage in ('no_vote', 'missing_class', 'wrong_with_support', 'correct_abstained', 'correct_accepted'):
            self.assertEqual(result[stage], 1)

    def test_fixed_matrix(self):
        expected = [(s, i / 100) for s in range(188, 193) for i in range(1, 11)]
        runs = list(matrix(STUDY['seeds']))
        self.assertEqual(runs, [(0, 0), *expected])
        self.assertEqual(runs, [(r['seed'], r['sigma']) for r in REF['knn_study']['runs']
                                if r['pdb'] == '9KAY'])

    def test_published_curve(self):
        result = REF['map_signal']
        sigma = [0, *STUDY['sigma_angstrom']]
        self.assertEqual(result['sigma_angstrom'], sigma)
        curve = result['9KAY_sensitivity']
        self.assertEqual([row['sigma'] for row in curve], sigma)
        self.assertEqual([row['kea'] for row in curve], result['9KAY_mean_kea'])
        self.assertEqual([row['n'] for row in curve], [1] + [5] * 10)
        r = np.trapezoid(result['9KAY_mean_kea'], x=sigma) / sigma[-1]
        self.assertAlmostEqual(result['R'], r)
        self.assertAlmostEqual(result['Q'], (result['V'] + r) / 2)
        scores = pd.DataFrame(REF['knn_study']['scores'])
        self.assertEqual(select(scores)[1], REF['knn_study']['selected_k'])
        chosen = scores[scores.K == REF['formal_model']['voting_neighbors']].iloc[0]
        for metric in ('V', 'R', 'Q'):
            self.assertAlmostEqual(chosen[metric], result[metric])


if __name__ == '__main__':
    unittest.main()
