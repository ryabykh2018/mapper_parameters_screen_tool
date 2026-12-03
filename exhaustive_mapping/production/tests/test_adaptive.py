import csv
import json
import tempfile
import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from run_adaptive import (advance, UNMAPPED, prepare_mapper_query,
                          read_completed_batch, write_rows, FIELDS, KS, counts)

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


    def test_query_format(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            self.assertEqual(prepare_mapper_query(out, 0, {"a": "ACGT"}, 4).suffix, ".fa")
            self.assertEqual((out / "reads_k0.fa").read_text(), ">a\nACGT\n")
            self.assertEqual((out / "reads_k0.fastq").read_text(), "@a\nACGT\n+\nIIII\n")
            self.assertEqual(prepare_mapper_query(out, 1, {"a": "ACGT", "b": "TGCA"}, 4).suffix, ".fastq")

    def test_resume_batch_checks_input_and_coverage(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            reads = {"a": "ACGT"}
            stages = {}
            with (out / "classifications.tsv").open("w", newline="") as f:
                w = csv.writer(f, delimiter="\t", lineterminator="\n")
                w.writerow(FIELDS)
                for k in KS:
                    signatures = {"a": UNMAPPED}
                    write_rows(w, signatures, k)
                    prepare_mapper_query(out, k, reads, 4)
                    directory = out / f"k{k}"
                    directory.mkdir()
                    (directory / "alignments.razers").write_text("")
                    execution = {"returncode": 0, "k": k, "output_bytes": 0}
                    (directory / "execution.json").write_text(json.dumps(execution))
                    stages[k] = {"active_sequences": 1, "mapped_input_sequences": 1,
                                 "query_format": "fasta", "execution": execution,
                                 "classification_counts": counts(signatures)}
            result = {"status": "PASS", "n_sequences": 1, "stages": stages,
                      "disagreements": {}, "wall_seconds": 1}
            (out / "batch_summary.json").write_text(json.dumps(result))
            self.assertEqual(read_completed_batch(out, reads)["stages"], stages)
            with self.assertRaises(ValueError):
                read_completed_batch(out, {"a": "TGCA"})
            (out / "classifications.tsv").write_text("\t".join(FIELDS) + "\n")
            with self.assertRaises(ValueError):
                read_completed_batch(out, reads)
