import contextlib
import csv
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'validation'))
from compare_alignments import compare, normalize_record, oracle_hits, normalize_sam, normalize_razers


class TestSAMNormalization(unittest.TestCase):
    reads = {'r': 'AACG'}
    ref = {'a': 'AACG', 'b': 'CGTT', 'c': 'AACA', 'n': 'AANG'}

    def record(self, flag=0, chrom='a', pos=1, cigar='4M', seq='AACG', tags=()):
        return ['r', str(flag), chrom, str(pos), '0', cigar, '*', '0', '0', seq, '*', *tags]

    def test_forward(self):
        self.assertEqual(normalize_record(self.record(tags=['NM:i:0']), self.reads, self.ref, 0),
                         ('r', 'a', 0, 4, '+', 0))

    def test_reverse_secondary(self):
        self.assertEqual(normalize_record(self.record(flag=272, chrom='b', seq='CGTT'), self.reads, self.ref, 0),
                         ('r', 'b', 0, 4, '-', 0))

    def test_recompute_nm(self):
        self.assertEqual(normalize_record(self.record(chrom='c', cigar='3=1X', seq='*'), self.reads, self.ref, 1)[-1], 1)

    def test_reference_n_counts_as_mismatch(self):
        self.assertEqual(normalize_record(self.record(chrom='n', tags=['NM:i:1']), self.reads, self.ref, 1),
                         ('r', 'n', 0, 4, '+', 1))
        self.assertEqual(normalize_record(self.record(flag=16, chrom='b', seq='CGTT', tags=['NM:i:1']), self.reads, {'b': 'CNTT'}, 1),
                         ('r', 'b', 0, 4, '-', 1))
        self.assertEqual(normalize_record(self.record(chrom='n', tags=['NM:i:2']), self.reads, {'n': 'ANNG'}, 2)[-1], 2)
        with self.assertRaises(ValueError):
            normalize_record(self.record(chrom='n', tags=['NM:i:0']), self.reads, self.ref, 1)

    def test_read_n_and_n_n(self):
        reads = {'r': 'AANG'}
        self.assertEqual(normalize_record(self.record(chrom='n', seq='AANG', tags=['NM:i:1']), reads, self.ref, 1)[-1], 1)
        self.assertEqual(normalize_record(self.record(chrom='a', seq='AANG', tags=['NM:i:1']), reads, self.ref, 1)[-1], 1)
        self.assertEqual(normalize_record(self.record(flag=16, chrom='b', seq='CNTT', tags=['NM:i:2']), reads, {'b':'CGNT'}, 2)[-1], 2)
        for k, tags in [(0, ['NM:i:1']), (1, ['NM:i:0'])]:
            with self.assertRaises(ValueError):
                normalize_record(self.record(chrom='n', seq='AANG', tags=tags), reads, self.ref, k)

    def test_unmapped(self):
        self.assertIsNone(normalize_record(self.record(flag=4, chrom='*', pos=0, cigar='*'), self.reads, self.ref, 0))

    def test_invalid_records(self):
        for rec in (self.record(cigar='3M1S'), self.record(cigar='2M1I1M'),
                    self.record(cigar='4=' , chrom='c'), self.record(chrom='n'),
                    self.record(chrom='c', tags=['NM:i:0']), self.record(chrom='c'),
                    self.record(pos=2), self.record(flag=2048), self.record(seq='AAAA')):
            with self.subTest(rec=rec), self.assertRaises(ValueError):
                normalize_record(rec, self.reads, self.ref, 0)

    def test_unknown_id(self):
        rec = self.record()
        rec[0] = 'unknown'
        with self.assertRaises(ValueError):
            normalize_record(rec, self.reads, self.ref, 0)

    def test_duplicate_and_invalid(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'test.sam'
            r = '\t'.join(self.record())
            p.write_text('@HD\tVN:1.6\n' + r + '\n' + r + '\n' + 'bad\n')
            hits, invalid, dup, unmapped, mapped = normalize_sam(p, self.reads, self.ref, 0)
            self.assertEqual((len(hits), len(invalid), dup, unmapped, mapped), (1, 1, 1, 0, 2))


class TestNativeRazers(unittest.TestCase):
    def test_native_coordinates_identity_and_duplicates(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'alignments.razers'
            p.write_text('r\t0\t4\tF\ta\t0\t4\t75\n'
                         'r\t0\t4\tF\ta\t0\t4\t75\n'
                         'r\t0\t4\tR\tb\t0\t4\t75\n'
                         'r\t0\t4\tF\ta\t0\t4\t100\n'
                         'r\t0\t4\tF\ta\t0\t3\t75\n')
            hits, invalid, dup, unmapped, mapped = normalize_razers(p, {'r':'AANG'}, {'a':'AANG', 'b':'CNTT'}, 1)
            self.assertEqual(hits, {('r','a',0,4,'+',1), ('r','b',0,4,'-',1)})
            self.assertEqual((len(invalid),dup,unmapped,mapped), (2,1,0,3))


class TestComparison(unittest.TestCase):
    def test_pass_fail_and_empty_sam(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / 'ref.fa').write_text('>a\nAACG\n>b\nCGTT\n')
            (d / 'reads.fq').write_text('@r\nAACG\n+\nIIII\n@u\nAAAA\n+\nIIII\n')
            (d / 'hits.tsv').write_text('read_id\tchr\tstart\tend\tstrand\tmismatches\nr\ta\t0\t4\t+\t0\nr\tb\t0\t4\t-\t0\n')
            (d / 'status.tsv').write_text('read_id\tlength\tk\tn_hits\nr\t4\t0\t2\nu\t4\t0\t0\n')
            records = ['r\t0\ta\t1\t0\t4M\t*\t0\t0\tAACG\t*',
                       'r\t272\tb\t1\t0\t4M\t*\t0\t0\tCGTT\t*']
            for name, lines, expected, missing in [('pass', records, True, 0),
                                                  ('partial', records[:1], False, 1),
                                                  ('empty', [], False, 2)]:
                with self.subTest(name=name):
                    sam = d / (name + '.sam')
                    sam.write_text('\n'.join(lines) + ('\n' if lines else ''))
                    with contextlib.redirect_stdout(io.StringIO()):
                        result = compare(d/'ref.fa', d/'reads.fq', d, sam, 0, d/name)
                    self.assertEqual(result, expected)
                    with (d/name/'summary.tsv').open() as f:
                        row = next(csv.DictReader(f, delimiter='\t'))
                    self.assertEqual(int(row['missing_hits']), missing)
                    self.assertEqual(row['status'], 'PASS' if expected else 'FAIL')
                    self.assertEqual(int(row['n_reads']), 2)

    def test_oracle_threshold_must_exist(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d/'status.tsv').write_text('read_id\tlength\tk\tn_hits\nr\t4\t0\t0\n')
            with self.assertRaises(ValueError):
                oracle_hits(d, {'r': 'AACG'}, 1)


if __name__ == '__main__':
    unittest.main()
