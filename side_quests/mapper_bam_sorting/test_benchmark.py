"""Небольшие тесты дизайна и проверок без геномного индекса и больших BAM."""
import hashlib
import tempfile
import unittest
from pathlib import Path

from unittest.mock import patch

import benchmark as b
from benchmark import fastq, inputs, load_config, prepare, read_time, record_signature, results, save, sha256_file


class ScalingTest(unittest.TestCase):
    def setUp(self):
        self.cfg = load_config()
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_schedule(self):
        plan = b.make_plan(self.cfg)
        self.assertEqual(len(plan), 72)
        self.assertEqual(plan, b.make_plan(self.cfg))
        self.assertEqual(len({b.run_path(self.root, task) for task in plan}), 72)
        for i, task in enumerate(plan):
            self.assertEqual(task["number"], i+1)
            self.assertEqual(task["pair"], i//2+1)
            self.assertEqual(task["size"] == "1M", i < 12)
            mate = plan[i+1 if i % 2 == 0 else i-1]
            self.assertNotEqual(task["route"], mate["route"])
            for key in ("size", "memory", "threads"):
                self.assertEqual(task[key], mate[key])
        for size in self.cfg["sizes"]:
            first = [t["route"] for t in plan[::2] if t["size"] == size]
            self.assertEqual(sorted(first), ["bam"]*3 + ["pipe"]*3)

    def test_no_duplicates(self):
        self.cfg["samtools"]["threads"].append(0)
        with self.assertRaises(ValueError):
            b.make_plan(self.cfg)

    @patch.object(b, "GNU_TIME", "/usr/bin/time")
    def test_commands(self):
        for task in b.make_plan(self.cfg):
            cmd = b.build_command(self.cfg, task, "in file.fq", "samtools")
            self.assertIn("mem -t 4 -Y -a -k 17 -T 1", cmd)
            self.assertIn("'in file.fq'", cmd)
            self.assertIn("sort -n -@ {threads} -m {memory} -T ./sort_tmp -o sorted.bam".format(**task), cmd)
            self.assertIn("set -eo pipefail", cmd)
            self.assertNotIn(" -l ", cmd)
            self.assertNotIn("intermediate.sam", cmd)
            self.assertEqual("samtools view -hb -" in cmd, task["route"] == "bam")
            self.assertEqual(len(cmd.splitlines()), 3 if task["route"] == "bam" else 2)

    @patch.object(b, "GNU_TIME", "/usr/bin/time")
    @patch("benchmark.shutil.which", return_value="/usr/bin/samtools")
    @patch("benchmark.subprocess.check_output")
    def test_wrong_version(self, output, which):
        for header in ("samtools 1.11\nUsing htslib 1.11-4", "samtools 1.25\nUsing htslib 1.21"):
            output.return_value = header
            with self.assertRaisesRegex(ValueError, "1.25"):
                b.check_environment(self.cfg)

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
        self.cfg["results_root"] = str(self.root)
        env = self.root / "environment.json"
        plan = b.make_plan(self.cfg)
        save(env, dict(config=self.cfg, plan=plan))
        task = plan[0]
        folder = b.run_path(self.root, task)
        (folder / "logs").mkdir(parents=True)
        check = dict(read_ids=self.cfg["sizes"]["1M"], records=12345, records_sha256="content")
        save(folder.parent / "reference.json", check)
        save(folder / "validation.json", check)
        for name in ("sorted.bam", "intermediate.bam", "resources.tsv", "disks.tsv", "manifest.json",
                     "command.sh", "logs/total.time", "logs/validation.time"):
            (folder / name).write_bytes(b"test")
        hashes = {str(f.relative_to(folder)): sha256_file(f) for f in folder.rglob("*") if f.is_file()}
        row = dict(**task, **check, environment=sha256_file(env), status="PASS")
        path = folder / "result.json"
        save(path, dict(row, hashes=hashes))
        self.assertEqual(results(self.cfg, verify=True), [row])
        for name in ("resources.tsv", "sorted.bam", "manifest.json"):
            (folder / name).write_bytes(b"changed")
            with self.assertRaises(ValueError):
                results(self.cfg, verify=True)
            (folder / name).write_bytes(b"test")
        for changed in [dict(status="FAIL"), dict(records=0), dict(hashes={}), dict(threads=99)]:
            save(path, {**row, "hashes": hashes, **changed})
            with self.assertRaises(ValueError):
                results(self.cfg)
        self.cfg["seed"] += 1
        with self.assertRaisesRegex(ValueError, "Конфигурация"):
            results(self.cfg)

    def test_device_rates(self):
        start = (0,)*7
        self.assertEqual(b.disk_rates(start, (2, 4096, 10, 3, 8192, 20, 1000), 2), [1, 2, 50, 6])
        self.assertEqual(b.disk_rates(start, start, 1), [0, 0, 0, None])
        self.assertEqual(b.disk_rates((1,)*7, start, 1), [None]*4)

    def test_temporary_files(self):
        watch = b.watch_creations(self.root)
        try:
            for i in range(3):
                path = self.root / f"sort_tmp.{i}.bam"
                path.write_bytes(b"tmp")
                self.assertEqual(b.file_sizes(self.root), (3, 3, 1))
                path.unlink()
            if watch is not None:
                self.assertEqual(b.count_creations(watch), 3)
        finally:
            if watch is not None:
                b.os.close(watch)

    def test_summary_handles_stage_specific_metrics(self):
        import csv
        b.summary(self.root, [dict(route="pipe"), dict(route="bam", view_cpu_s=5)])
        with (self.root / "results.tsv").open() as source:
            rows = list(csv.DictReader(source, delimiter="\t"))
        self.assertEqual([r["view_cpu_s"] for r in rows], ["", "5"])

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
        self.assertEqual(read_time(path), dict(real_s=7265.25, cpu_s=5.5, user_s=4.5,
                                               system_s=1, rss_gib=100/1024**2))
        path.write_text("Exit status: 1\n")
        with self.assertRaises(RuntimeError):
            read_time(path)


if __name__ == "__main__":
    unittest.main()
