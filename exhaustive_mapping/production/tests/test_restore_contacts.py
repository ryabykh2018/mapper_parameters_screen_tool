import csv
import gzip
import hashlib
import tempfile
import unittest
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from restore_contacts import restore_pairs, write_sequence_stats, write_pair_stats

U = "Unique"
M = "Multi"
N = "Unmapped"

class TestRestore(unittest.TestCase):
    def test_weighting_and_joint_status(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            r = (U,M,M,M,U,U,U,U)
            d = (N,U,M,M,N,U,U,U)
            e = (U,U,M,M,U,U,U,U)
            catalog = {"r":("rna",4,r,0,("chr1",0,4,"+",0)),
                       "d":("dna",4,d,1,("chr1",5,9,"+",1)),
                       "e":("dna",4,e,0,("chr1",9,13,"+",0))}
            seqs = {"r":"ACGT","d":"TGCA","e":"AAAA"}
            (p/"rna.fq").write_text("@p1\nACGT\n+\nIIII\n@p2\nACGT\n+\nIIII\n")
            (p/"dna.fq").write_text("@p1\nTGCA\n+\nIIII\n@p2\nAAAA\n+\nIIII\n")
            links = p/"pair_links.tsv"
            links.write_text("pair_id\trna_read_id\tdna_read_id\trna_seq_id\tdna_seq_id\np1\tp1\tp1\tr\td\np2\tp2\tp2\tr\te\n")
            manifest = {"pairing_policy":{"mode":"exact"},"actual_pairs":2,
                        "selected_pair_ids_sha256":hashlib.sha256(b"p1\np2\n").hexdigest()}
            dataset = {"rna_fastq":str(p/"rna.fq"),"dna_fastq":str(p/"dna.fq"),"n_reads_input":2}
            m, patterns = restore_pairs(p,dataset,manifest,catalog,seqs,p)
            self.assertEqual(m, {"r":2,"d":1,"e":1})
            matrices = write_pair_stats(patterns,p,2)
            self.assertEqual(matrices["all_hits__all_hits"][0],[1,2,0,0])
            self.assertEqual(matrices["best_hit__best_hit"][3],[1,2,2,2])
            overall = write_sequence_stats(catalog,m,p,2)
            self.assertEqual(next(x["count"] for x in overall if x["arm"]=="rna" and
                             x["definition"]=="all_hits" and x["k"]==0 and x["status"]==U),2)
            with gzip.open(p/"contacts.tsv.gz","rt") as f:
                self.assertEqual(len(list(csv.DictReader(f,delimiter="\t"))),2)
            links.write_text(links.read_text().replace("p1\tp1\tp1\tr\td","p1\tp1\tp1\tr\te"))
            with self.assertRaises(ValueError):
                restore_pairs(p,dataset,manifest,catalog,seqs,p)
