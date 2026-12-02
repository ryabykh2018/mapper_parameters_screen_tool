import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from run_adaptive import advance, UNMAPPED

H0 = ("chr1", 0, 18, "+", 0)
H1 = ("chr1", 5, 23, "-", 1)
U0 = (("Unique", H0), ("Unique", H0), 0)
U1 = (("Unique", H1), ("Unique", H1), 1)
M0 = (("Multi", None), ("Multi", None), 0)
M1 = (("Multi", None), ("Unique", H0), 0)

class TestAdaptive(unittest.TestCase):
    def test_stop_and_inherit(self):
        initial = dict.fromkeys(("a", "b", "c"), UNMAPPED)
        first = advance(initial, {"a": M0, "b": U0, "c": UNMAPPED})
        second = advance(first, {"b": M1, "c": U1})
        self.assertEqual(second, {"a": M0, "b": M1, "c": U1})
        self.assertEqual(advance(second, {"c": U1}), second)

    def test_reject_inconsistency(self):
        for current in ({"a": UNMAPPED}, {"a": U1}, {}, {"a": U0, "b": U1}):
            with self.assertRaises(ValueError):
                advance({"a": U0}, current)

    def test_stopped_reads_not_submitted(self):
        with self.assertRaises(ValueError):
            advance({"a": M1}, {"a": M1})
