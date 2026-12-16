import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_cap import classify


class TestClassification(unittest.TestCase):
    def test_thresholds_and_strands(self):
        hits = [
            ("a", "chr1", 0, 18, "+", 0),
            ("a", "chr1", 0, 18, "+", 0),
            ("a", "chr1", 20, 38, "-", 1),
            ("b", "chr1", 0, 18, "+", 1),
            ("b", "chr1", 0, 18, "-", 1),
        ]
        exact = classify(hits, ["a", "b", "c"], 0)
        self.assertEqual(exact["a"][0][0], "Unique")
        self.assertEqual(exact["b"][0][0], "Unmapped")
        one = classify(hits, ["a", "b", "c"], 1)
        self.assertEqual(one["a"][0][0], "Multi")
        self.assertEqual(one["a"][1][0], "Unique")
        self.assertEqual(one["b"][1][0], "Multi")
        self.assertEqual(one["c"][0][0], "Unmapped")
