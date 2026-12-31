import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_inputs import audit, fastq_stats, pair_id, preparation_issues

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


    def test_preparation_readiness(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            dataset = {k: str(root / k) for k in ("genome", "gtf", "rna_fastq", "dna_fastq")}
            dataset.update(n_reads_input=2, pairing=POLICY)
            settings = {"mapping": {"min_length": 4, "max_length": 5}}
            (root / "genome").write_text(">chr1 description\nACGTACGT\n")

            def write_arm(arm, numbers, seq="ACGT"):
                run = POLICY[f"{arm}_run"]
                (root / f"{arm}_fastq").write_text("".join(
                    f"@{run}.{n}\n{seq}\n+\n{'I' * len(seq)}\n" for n in numbers
                ))

            write_arm("rna", [1, 2])
            write_arm("dna", [1, 2])
            report = audit(dataset, settings)
            self.assertFalse(report["gtf"]["exists"])
            self.assertFalse(report["pairing"]["raw_id_order_matches"])
            self.assertEqual(preparation_issues(report, ["chr1"]), [])
            self.assertTrue(preparation_issues(report, ["chrX"]))

            write_arm("dna", [2, 1])
            report = audit(dataset, settings)
            self.assertEqual(report["pairing"]["shared_ids"], 2)
            self.assertEqual(report["status"], "PASS_WITH_WARNINGS")
            self.assertTrue(preparation_issues(report, ["chr1"]))

            write_arm("dna", [1, 2], seq="ACG")
            self.assertTrue(preparation_issues(audit(dataset, settings), ["chr1"]))

            write_arm("dna", [1, 3])
            report = audit(dataset, settings)
            self.assertEqual(report["status"], "BLOCKED")
            for blocker in report["blockers"]:
                self.assertIn(blocker, preparation_issues(report, ["chr1"]))


if __name__ == "__main__":
    unittest.main()
