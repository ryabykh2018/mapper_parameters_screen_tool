import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'validation'))
from validation_runner import supported_mrsfast, percent_identity, safe_max_hits, command_for, valid_version_probe


class TestValidationRunner(unittest.TestCase):
    def test_mrsfast_version_exit_status(self):
        version = 'Version: 3.4.2 Build Date: Sat Aug 22 09:26:12 UTC 2026'
        self.assertTrue(valid_version_probe('mrsfast', 1, version))
        self.assertTrue(valid_version_probe('mrsfast', 0, version))
        self.assertFalse(valid_version_probe('mrsfast', 1, 'ERROR: missing input'))
        self.assertFalse(valid_version_probe('mrsfast', 2, version))
        self.assertFalse(valid_version_probe('mrsfast', None, version))
        self.assertFalse(valid_version_probe('razers3', 1, 'razers3 version: 3.5.12'))

    def test_mrsfast_matrix(self):
        self.assertFalse(any(supported_mrsfast(l, 3, 8) for l in range(12, 28)))
        self.assertTrue(supported_mrsfast(32, 3, 8))
        self.assertEqual(sum(supported_mrsfast(l, k, 8) for l in range(12, 28) for k in range(3)), 32)
        for length, k, expected in [(15,1,False), (16,1,True), (23,2,False), (24,2,True)]:
            self.assertEqual(supported_mrsfast(length,k,8), expected)

    def test_identity_midpoint(self):
        for length in range(12, 28):
            self.assertEqual(percent_identity(length,0), '100')
            for k in (1,2,3):
                threshold = float(percent_identity(length,k))
                self.assertGreater(threshold, 100*(1-(k+1)/length))
                self.assertLess(threshold, 100*(1-k/length))

    def test_safe_hit_cap(self):
        self.assertEqual(safe_max_hits({'a':'A'*12,'b':'C'*24}), 73)

    def test_mapper_flags(self):
        ref = {'a':'A'*100}
        for mapper in ('mrsfast','razers3'):
            args = command_for(mapper, mapper, 'ref.fa', 'reads.fq', 24, 2, 4, ref, 8, 'pigeonhole')
            for flag in ('--best','-n','--unique','--purge-ambiguous','--distance-range'):
                self.assertNotIn(flag,args)
            self.assertIn('alignments.sam',args)
        self.assertIn('--no-gaps',args)
        self.assertIn('--dont-shrink-alignments',args)
        self.assertEqual(args[args.index('--max-hits')+1], '201')


if __name__ == '__main__':
    unittest.main()
