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

    def test_three_substitution_positions_and_four_error_control(self):
        template = 'AACGTACGTACG'
        cases = list(positional_cases(template, 3))
        patterns = set()
        for i in range(0, len(cases), 2):
            label, seq = cases[i]
            self.assertEqual(cases[i+1][1], reverse_complement(seq))
            positions = tuple(j for j, (a,b) in enumerate(zip(seq,template)) if a!=b)
            if len(positions) <= 3:
                patterns.add(positions)
            else:
                self.assertEqual(len(positions), 4)
                self.assertEqual(label, 'positions_4mm_forward')
        self.assertEqual(len(patterns), sum(comb(len(template), k) for k in range(4)))
        self.assertEqual(len(cases), 2*(len(patterns)+1))

    def test_three_n_positions_mixed_and_four_n_control(self):
        template = 'AACGTACGTACG'
        cases = list(n_cases(template, 3))
        patterns = set()
        mixed = {'read_1N_2mm': 0, 'read_2N_1mm': 0}
        for i in range(0, len(cases), 2):
            label, seq = cases[i]
            self.assertEqual(cases[i+1][1], reverse_complement(seq))
            positions = tuple(j for j,b in enumerate(seq) if b == 'N')
            substitutions = sum(a != b and a != 'N' for a,b in zip(seq,template))
            if substitutions == 0 and len(positions) <= 3:
                patterns.add(positions)
            if label == 'read_4N_forward':
                self.assertEqual(len(positions), 4)
            for prefix in mixed:
                if label.startswith(prefix):
                    mixed[prefix] += 1
                    self.assertEqual(len(positions) + substitutions, 3)
        self.assertEqual(len(patterns), sum(comb(len(template), k) for k in range(1,4)))
        self.assertEqual(mixed, {prefix: len(template) for prefix in mixed})
        self.assertEqual(len(cases), 2*(len(patterns)+1+3*len(template)))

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
