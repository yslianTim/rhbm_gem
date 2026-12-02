#!/usr/bin/env python3
import unittest

from classification_geometry_reliability import adjusted_bin, contribution, raw_bin


class ReliabilityTest(unittest.TestCase):
    def test_vote_boundaries_and_ties(self):
        self.assertEqual([raw_bin(gap,15) for gap in (0,3,4,6,7,9,10,12,13,15)],
                         ["B0","B0","B1","B1","B2","B2","B3","B3","B4","B4"])
        self.assertEqual(raw_bin(None,None),"geometry-unavailable")
        self.assertEqual([adjusted_bin(v) for v in (0,.2,.20001,.4,.6,.8,1)],
                         ["B0","B0","B1","B1","B2","B3","B4"])
        with self.assertRaises(ValueError):
            raw_bin(16,15)

    def test_missing_transitions_and_class_supported_attribution(self):
        cases = [("N","C","N","1"),("N","N","","2"),("C","","C",""),
                 ("C","N","C","15"),("N","N","C","15"),("C","C","C","0")]
        rows = [dict(element=e,G1=g,GS=s,serial=str(i),raw_vote_gap=gap,
                     raw_vote_k="15" if gap else "",adjusted_margin="")
                for i,(e,g,s,gap) in enumerate(cases)]
        bins, classes, errors = contribution(rows,{},"raw")
        self.assertEqual(sum(row["corrected"] for row in bins),2)
        self.assertEqual(sum(row["introduced"] for row in bins),1)
        self.assertEqual(sum(row["missing_to_correct"] for row in bins),1)
        self.assertEqual(sum(row["correct_to_missing"] for row in bins),1)
        self.assertIsNone(bins[1]["geometry_ba"])
        self.assertAlmostEqual(sum(row["ba_contribution"] or 0 for row in classes),1/6)
        self.assertEqual([row["serial"] for row in errors],["3"])
        self.assertEqual(bins[-1]["target"],1)


if __name__ == "__main__":
    unittest.main()
