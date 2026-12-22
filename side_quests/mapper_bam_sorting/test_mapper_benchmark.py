"""Проверки подготовки сравнений без внешних программ и данных сервера."""
import io
import unittest
from unittest.mock import patch

import yaml

from run_bwa_benchmark import process_rss
from run_mapper_benchmark import HERE, MAPPERS, PARTS, SCHEMES, build_command, chromosome_hashes


class TestMapperBenchmark(unittest.TestCase):
    def test_chromosome_comparison(self):
        genome = chromosome_hashes(io.BytesIO(b">chr1 description\nacg\nT\n>chrX\nNR\n"))
        index = chromosome_hashes(io.BytesIO(b">X\nNN\n>1\nACGT\n"))
        self.assertEqual(genome, index)
        self.assertNotEqual(genome, chromosome_hashes(io.BytesIO(b">1\nAGGT\n>X\nNN\n")))
        self.assertNotEqual(genome, chromosome_hashes(io.BytesIO(b">1\nACGT\n>X\nNN\n>Y\nA\n")))

    def test_duplicate_chromosome(self):
        with self.assertRaises(ValueError):
            chromosome_hashes(io.BytesIO(b">chr1\nA\n>1\nA\n"))

    def test_schemes(self):
        config = yaml.safe_load((HERE / "mappers.yaml").read_text())
        for mapper in MAPPERS:
            for part in PARTS:
                for scheme in SCHEMES:
                    with self.subTest(mapper=mapper, part=part, scheme=scheme):
                        cmd = build_command(mapper, config[mapper], part, "reads.fq", "samtools", scheme)
                        legacy = scheme == "legacy"
                        star = mapper == "star"
                        self.assertIn(config[mapper][part], cmd)
                        self.assertIn("--runThreadN 4" if star else "-p 4", cmd)
                        self.assertEqual("samtools view -hb -" in cmd, legacy and not star)
                        self.assertEqual("Aligned.out.bam" in cmd, legacy and star)
                        self.assertEqual("--outStd BAM_Unsorted" in cmd, star and not legacy)
                        self.assertEqual("\n" in cmd, star and legacy)
                        self.assertIn("samtools sort -n -@ " + ("4" if scheme == "direct_4" else "0"), cmd)
                        self.assertIn("-m 768M" if legacy else "-m 256M", cmd)
                        self.assertIn("-T ./sort_tmp -o sorted.bam", cmd)
                        self.assertNotIn(" -l ", cmd)

    def test_process_group_with_wrapper(self):
        rows = """10 10 1 5 /usr/bin/time -v -o total.time.txt bash
10 11 10 3 /usr/bin/time -v -o mapper.time.txt hisat2
10 12 11 10 perl hisat2
10 13 12 120 hisat2-align-s
10 14 10 4 /usr/bin/time -v -o sort.time.txt samtools sort
10 15 14 50 samtools sort
99 16 1 500 hisat2-align-s"""
        with patch("subprocess.check_output", return_value=rows):
            stages, total = process_rss(10, "mapper")
        self.assertEqual(stages, {"mapper": 130, "view": 0, "sort": 50})
        self.assertEqual(total, 192)
