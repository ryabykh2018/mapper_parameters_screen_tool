import sys
import unittest
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'validation'))
from generate_test_data import positional_cases, n_cases
from brute_force_mapping import reverse_complement


class TestPositionalCases(unittest.TestCase):
    def test_n_cases(self):
        template = 'AACGTACGTACG'
        cases = list(n_cases(template))
        l = len(template)
        self.assertEqual(len(cases), 2*(l+comb(l,2)+1+l))
        patterns = set()
        for i in range(0, len(cases), 2):
            label, seq = cases[i]
            self.assertEqual(cases[i+1][1], reverse_complement(seq))
            positions = tuple(j for j,b in enumerate(seq) if b=='N')
            if label.startswith(('read_1N_', 'read_2N_')) and '1mm' not in label:
                patterns.add(positions)
        self.assertEqual(len(patterns), l+comb(l,2))

    def test_all_positions_and_reverse_complements(self):
        template = 'AACGTACGTACG'
        cases = list(positional_cases(template))
        self.assertEqual(len(cases), 2*(1+len(template)+comb(len(template),2)+1))
        observed = set()
        for i in range(0, len(cases), 2):
            name, seq = cases[i]
            self.assertEqual(cases[i+1][1], reverse_complement(seq))
            positions = tuple(j for j, (a,b) in enumerate(zip(seq,template)) if a!=b)
            if len(positions) <= 2:
                observed.add(positions)
        self.assertEqual(len(observed), 1+len(template)+comb(len(template),2))


if __name__ == '__main__':
    unittest.main()
