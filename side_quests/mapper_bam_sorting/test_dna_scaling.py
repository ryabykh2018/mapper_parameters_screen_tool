"""Небольшие тесты дизайна и проверок без геномного индекса и больших BAM."""
import hashlib
import tempfile
import unittest
from pathlib import Path

from run_dna_scaling import (ROUTES, check_cached, command_for, fastq, inputs, load_config, plan,
                             prepare, read_time, record_signature, results, run_path, save, sha256_file)


class ScalingTest(unittest.TestCase):
    def setUp(self):
        self.cfg = load_config()
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_schedule(self):
        first = plan(self.cfg, 1)
        second = plan(self.cfg, 2, "pipe")
        third = plan(self.cfg, 3, "sam", "768M", "1")
        fourth = plan(self.cfg, 4, "pipe", "768M", "1")
        self.assertEqual(list(map(len, (first, second, third, fourth))), [12, 18, 2, 6])
        self.assertEqual(len(set(first) & set(second)), 3)
        self.assertEqual(len(set(first + second + third + fourth)), 31)
        self.assertEqual(len({run_path(self.root, t) for t in first + second}), 27)
        self.assertEqual(plan(self.cfg, 1, size="1M"), first[:3])
        self.assertEqual(plan(self.cfg, 2, "sam", probe=True)[-1], ("1M", "sam", "256M", "0"))
        for args in [(2,), (3, "pipe", "768M", "1"), (3, "sam"), (4, "bam", "768M", "0")]:
            with self.assertRaises(ValueError):
                plan(self.cfg, *args)

    def test_commands(self):
        for route in ROUTES:
            cmd = command_for(self.cfg, "in file.fq", "samtools", route, "256M", "default")
            self.assertIn("mem -t 4 -Y -a -k 17 -T 1", cmd)
            self.assertIn("'in file.fq'", cmd)
            self.assertIn("sort -n -@ 4 -m 256M -T ./sort_tmp -o sorted.bam", cmd)
            self.assertNotIn(" -l ", cmd)
            self.assertEqual("samtools view -hb -" in cmd, route == "bam")
            self.assertEqual("\n" in cmd, route != "pipe")
        self.assertIn("-m 2G -l 1", command_for(self.cfg, "reads", "samtools", "pipe", "2G", "1"))

    def fixture(self):
        records = [f"@SRR18961956.{i} id\nACGT\n+\n!##@\n" for i in range(31, 0, -1)]
        small = self.root / "one.fastq"
        full = self.root / "all.fastq"
        small.write_text(records[2] + records[-1])
        full.write_text("".join(records))
        self.cfg.update(first_fastq=str(small), full_fastq=str(full), full_reads=31,
                        additional_sizes={"2M": 6, "5M": 14, "10M": 18, "25M": 23})
        self.cfg["sizes"] = {"1M": 2, **self.cfg["additional_sizes"], "full": 31}
        return full, small

    def test_nested_reproducible(self):
        full, small = self.fixture()
        previous = set()
        prepare(self.cfg, self.root)
        samples = inputs(self.cfg, self.root, self.cfg["sizes"])
        for k, v in samples.items():
            rows = list(fastq(Path(v["path"]), self.cfg["run"]))
            current = set((i, s, q) for i, s, q, _ in rows)
            self.assertLess(previous, current)
            previous = current
            self.assertEqual(len(current), self.cfg["sizes"][k])
            ordered = sorted(int(i) for i, *_ in rows)
            names = b"".join(b"SRR18961956.%d\n" % i for i in ordered)
            self.assertEqual(hashlib.sha256(names).hexdigest(), v["names_sha256"])
        self.assertEqual(Path(samples["1M"]["path"]), small)
        self.assertEqual(Path(samples["full"]["path"]), full)
        other = self.root / "again"
        other.mkdir()
        prepare(self.cfg, other)
        self.assertEqual((other / "manifest.json").read_bytes(), (self.root / "manifest.json").read_bytes())
        small.write_text(small.read_text().replace("ACGT", "ACGA"))
        with self.assertRaises(ValueError):
            inputs(self.cfg, self.root, ["1M"])

    def test_mismatch_in_small_sample(self):
        _, small = self.fixture()
        small.write_text(small.read_text().replace("!##@", "!!!!"))
        with self.assertRaisesRegex(ValueError, "различаются"):
            prepare(self.cfg, self.root)

    def test_repeated_spot_in_full_input(self):
        full, _ = self.fixture()
        full.write_text(full.read_text().replace(".31 ", ".30 "))
        with self.assertRaisesRegex(ValueError, "Повтор"):
            prepare(self.cfg, self.root)

    def test_truncated_fastq(self):
        _, small = self.fixture()
        small.write_bytes(small.read_bytes()[:-3])
        with self.assertRaisesRegex(ValueError, "качество"):
            prepare(self.cfg, self.root)

    def test_group_signature(self):
        a = b"r2\t0\tchr1\t11\t60\t1M\t*\t0\t0\tA\tI\tNM:i:0\n"
        b = a.replace(b"chr1", b"chr2")
        c = b"r10\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n"
        sample = dict(reads=2, names_sha256=hashlib.sha256(b"r2\nr10\n").hexdigest())
        expected = record_signature([a, b, c], sample)
        self.assertEqual(expected, record_signature([b, a, c], sample))
        for changed in [[a, a, c], [a, b, b, c], [a, b.replace(b"i:0", b"i:1"), c]]:
            self.assertNotEqual(expected["records_sha256"], record_signature(changed, sample)["records_sha256"])
        for bad in [[a, b], [c, b, a], [a, c, b]]:
            with self.assertRaises(ValueError):
                record_signature(bad, sample)

    def test_cache_checks(self):
        spec = dict(size="1M", route="pipe", memory="256M", compression="default")
        folder = self.root / "run"
        folder.mkdir()
        with self.assertRaisesRegex(RuntimeError, "Незавершенный"):
            check_cached(folder, spec)
        save(folder / "manifest.json", spec)
        bam = folder / "sorted.bam"
        bam.write_bytes(b"test")
        log = folder / "resources.tsv"
        log.write_text("trace")
        row = dict(**spec, status="PASS", bam_sha256=sha256_file(bam),
                   logs={log.name: sha256_file(log)})
        save(folder / "result.json", row)
        self.assertEqual(row, check_cached(folder, spec))
        with self.assertRaisesRegex(ValueError, "manifest"):
            check_cached(folder, dict(spec, route="sam"))
        log.write_text("stale")
        with self.assertRaisesRegex(ValueError, "журнал"):
            check_cached(folder, spec)
        bam.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "BAM"):
            check_cached(folder, spec)
        save(folder / "result.json", dict(row, status="FAIL"))
        with self.assertRaisesRegex(ValueError, "Несовместимый"):
            check_cached(folder, spec)

    def test_read_only_and_changed_seed(self):
        self.fixture()
        self.cfg["results_root"] = str(self.root / "absent")
        self.assertEqual(results(self.cfg), [])
        self.assertFalse((self.root / "absent").exists())
        prepare(self.cfg, self.root)
        self.cfg["seed"] += 1
        with self.assertRaisesRegex(ValueError, "seed"):
            inputs(self.cfg, self.root)

    def test_gnu_time_hours(self):
        path = self.root / "total.time.txt"
        path.write_text("Elapsed (wall clock) time (h:mm:ss or m:ss): 2:01:05.25\n"
                        "User time (seconds): 4.50\nSystem time (seconds): 1.00\n"
                        "Maximum resident set size (kbytes): 100\nExit status: 0\n")
        self.assertEqual(read_time(path), (7265.25, 5.5, 102400))
        path.write_text("Exit status: 1\n")
        with self.assertRaises(RuntimeError):
            read_time(path)


if __name__ == "__main__":
    unittest.main()
