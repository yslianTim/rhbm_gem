from pathlib import Path
import tempfile
import unittest

import gemmi
import numpy as np
import pandas as pd

from compare_knn import crossovers
from analyze_sensitivity import jaccard, metrics
from perturb_atomic_model import perturb, sites
from run_sensitivity_study import matrix, STUDY


class SensitivityTest(unittest.TestCase):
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

    def test_crossovers(self):
        changes = list(crossovers(pd.Series({.03: -1, .01: -3, .02: 1, .04: 0, .05: 2})))
        self.assertEqual([row[:2] for row in changes], [(.01, .02), (.02, .03), (.04, .04)])
        self.assertAlmostEqual(changes[0][-1], .0175)
        gap = list(crossovers(pd.Series({.02: -1, .03: np.nan, .04: 2})))
        self.assertEqual(gap[0][:2], (.02, .04))
        self.assertEqual(list(crossovers(pd.Series({0: 1, .01: 2}))), [])

    def test_extended_matrix(self):
        expected = {(s, a) for s in range(188, 193) for a in (.01, .02, .03, .04, .05, .10, .20)}
        runs = list(matrix(STUDY['seeds']))
        self.assertEqual(len(runs), 36)
        self.assertEqual(set(runs), expected | {(0, 0)})


if __name__ == '__main__':
    unittest.main()
