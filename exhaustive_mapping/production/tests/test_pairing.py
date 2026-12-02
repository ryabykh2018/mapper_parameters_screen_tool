import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_inputs import pair_id, fastq_stats

POLICY = {"mode": "sra_spot_suffix", "rna_run": "SRR18961957", "dna_run": "SRR18961956"}


class TestPairing(unittest.TestCase):
    def test_run_suffix(self):
        self.assertEqual(pair_id("SRR18961957.123", POLICY, "rna"), "123")
        self.assertEqual(pair_id("SRR18961956.123", POLICY, "dna"), "123")
        for rid in ("SRR18961956.123", "SRR18961957.123.1", "SRR18961957.0123", "SRR18961957.0"):
            with self.assertRaises(ValueError):
                pair_id(rid, POLICY, "rna")
        self.assertEqual(pair_id("anything.123", {}, "rna"), "anything.123")

    def test_fastq_normalized_pair_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "reads.fastq"
            def rec(rid):
                return f"@{rid}\nACGT\n+\nIIII\n"
            path.write_text(rec("SRR18961957.10") + rec("SRR18961957.20") +
                            rec("SRR18961957.10") + rec("wrong.30"))
            stats, ids = fastq_stats(path, 4, 4, POLICY, "rna")
            self.assertEqual(ids, {"10", "20"})
            self.assertEqual(stats["duplicate_pair_id_records"], 1)
            self.assertEqual(stats["invalid_pair_id_records"], 1)
            self.assertEqual(stats["records"], 4)

if __name__ == "__main__":
    unittest.main()
