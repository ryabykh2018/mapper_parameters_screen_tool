import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'validation'))
from brute_force_mapping import all_hits, status


class TestOracle(unittest.TestCase):
    def test_both_strands_and_boundaries(self):
        self.assertEqual(set(all_hits('AACG', {'a': 'AACG', 'b': 'CGTT'}, 0)),
                         {('a', 0, 4, '+', 0), ('b', 0, 4, '-', 0)})

    def test_palindrome_counts_both_orientations(self):
        self.assertEqual(set(all_hits('ACGT', {'a': 'ACGT'}, 0)),
                         {('a', 0, 4, '+', 0), ('a', 0, 4, '-', 0)})

    def test_overlap(self):
        self.assertEqual(set(all_hits('AAA', {'a': 'AAAA'}, 0)),
                         {('a', 0, 3, '+', 0), ('a', 1, 4, '+', 0)})

    def test_no_cross_contig(self):
        self.assertEqual(list(all_hits('AAAA', {'a': 'AA', 'b': 'AA'}, 2)), [])

    def test_reference_n_counts_as_mismatch(self):
        ref = {'a': 'AANA', 'b': 'ANNA', 'c': 'TTNT'}
        self.assertEqual(list(all_hits('AAAA', ref, 0)), [])
        self.assertEqual(set(all_hits('AAAA', ref, 1)), {('a', 0, 4, '+', 1), ('c', 0, 4, '-', 1)})
        self.assertEqual(set(all_hits('AAAA', ref, 2)), {('a', 0, 4, '+', 1), ('b', 0, 4, '+', 2), ('c', 0, 4, '-', 1)})

    def test_mismatch_counts(self):
        ref = {'a': 'AACG', 'b': 'AACA', 'c': 'AGCA'}
        hits = set(all_hits('AACG', ref, 2))
        self.assertEqual(hits, {('a', 0, 4, '+', 0), ('b', 0, 4, '+', 1), ('c', 0, 4, '+', 2)})
        self.assertEqual(set(all_hits('AACG', ref, 1)), {h for h in hits if h[-1] <= 1})

    def test_status(self):
        self.assertEqual([status(n) for n in range(3)], ['Unmapped', 'Unique', 'Multi'])

    def test_read_n_and_n_n(self):
        ref = {'a': 'AACG', 'b': 'AANG', 'c': 'CGNT'}
        self.assertEqual(list(all_hits('AANG', ref, 0)), [])
        self.assertEqual(set(all_hits('AANG', ref, 1)), {('a', 0, 4, '+', 1), ('b', 0, 4, '+', 1)})
        self.assertEqual(list(all_hits('NNNA', {'a': 'NNNA'}, 2)), [])
        self.assertIn(('c', 0, 4, '-', 2), set(all_hits('AANG', ref, 2)))

    def test_reject_invalid_read(self):
        with self.assertRaises(ValueError):
            list(all_hits('AARC', {'a': 'AACG'}, 2))


if __name__ == '__main__':
    unittest.main()
