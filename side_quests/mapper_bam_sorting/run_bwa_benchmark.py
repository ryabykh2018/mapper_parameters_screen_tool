#!/usr/bin/env python3
"""Сравнение схем BWA-MEM и параметров samtools sort для BAM по имени рида."""
import argparse
import csv
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import time
from pathlib import Path


def sample_fastq(source, target, n, require_full_input=False):
    names = set()
    digest = hashlib.sha256()
    with source.open("rb") as src, target.open("xb") as dst:
        for _ in range(n):
            lines = [src.readline() for _ in range(4)]
            if not lines[0].startswith(b"@") or not lines[2].startswith(b"+") or not lines[1].strip() or len(lines[1].strip()) != len(lines[3].strip()):
                raise ValueError("Неполная или некорректная запись FASTQ")
            name = lines[0][1:].split()[0]
            if name in names:
                raise ValueError("Повторяющееся имя рида")
            names.add(name)
            block = b"".join(lines)
            dst.write(block)
            digest.update(block)
        if require_full_input and src.read(1):
            raise ValueError("FASTQ содержит больше записей, чем ожидается для полного набора")
    return names, digest.hexdigest()


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def resource_snapshot(out):
    # Сохраняем доступные сведения без дополнительных зависимостей.
    snapshot = {
        "cpu_count": os.cpu_count(),
        "cpu_affinity": sorted(os.sched_getaffinity(0)),
        "disk_free_bytes": shutil.disk_usage(out).free,
        "disk_total_bytes": shutil.disk_usage(out).total,
    }
    for name in ("meminfo", "self/cgroup", "self/mountinfo", "self/limits"):
        path = Path("/proc") / name
        if path.is_file():
            snapshot[str(path)] = path.read_text()
    cgroup_root = Path("/sys/fs/cgroup")
    cgroup_files = {}
    # cgroup v2: сохраняем ограничения текущей группы и ее предков.
    for line in snapshot.get("/proc/self/cgroup", "").splitlines():
        _, controllers, relative = line.split(":", 2)
        if not controllers:
            directory = cgroup_root / relative.lstrip("/")
            for group in (directory, *directory.parents):
                if not group.is_relative_to(cgroup_root):
                    break
                for name in ("memory.max", "memory.high", "cpu.max", "cpuset.cpus.effective"):
                    path = group / name
                    if path.is_file():
                        cgroup_files[str(path)] = path.read_text().strip()
    snapshot["cgroup_v2_limits"] = cgroup_files
    return snapshot


def name_compare(left, right):
    # Natural query-name order (-n): числовые участки сравниваем как числа.
    i = j = 0
    while i < len(left) and j < len(right):
        if 48 <= left[i] <= 57 and 48 <= right[j] <= 57:
            a = re.match(rb"[0-9]+", left[i:]).group()
            b = re.match(rb"[0-9]+", right[j:]).group()
            if int(a) != int(b):
                return -1 if int(a) < int(b) else 1
            i += len(a)
            j += len(b)
        else:
            if left[i] != right[j]:
                return -1 if left[i] < right[j] else 1
            i += 1
            j += 1
    return (i < len(left)) - (j < len(right))


GNU_TIME = "/usr/bin/time" if Path("/usr/bin/time").is_file() else shutil.which("time") or "/usr/bin/time"


def timed(label, command):
    return shlex.join([GNU_TIME, "-v", "-o", label + ".time.txt", *command]) + " 2>" + label + ".stderr.log"


def process_rss(group_id, mapper_label):
    # Потомки каждого GNU time относятся к его стадии, включая дочерние
    # процессы Perl/Python-оберток HISAT2 и Bowtie2. В сумму входит вся группа.
    rows = subprocess.check_output(["ps", "-ww", "-eo", "pgid=,pid=,ppid=,rss=,args="],
                                   text=True, errors="replace")
    processes = {}
    stages = {}
    rss = {mapper_label: 0, "view": 0, "sort": 0}
    for row in rows.splitlines():
        fields = row.split(None, 4)
        if len(fields) < 4 or int(fields[0]) != group_id:
            continue
        pid, parent, memory = map(int, fields[1:4])
        processes[pid] = (parent, memory)
        args = fields[4].split(None, 4) if len(fields) == 5 else []
        if len(args) >= 4 and args[0] in (GNU_TIME, "/usr/bin/time") and args[1:3] == ["-v", "-o"]:
            label = args[3].removesuffix(".time.txt")
            if label in rss:
                stages[pid] = label
    total = 0
    for parent, memory in processes.values():
        total += memory
        while parent in processes:
            if parent in stages:
                rss[stages[parent]] += memory
                break
            parent = processes[parent][0]
    return rss, total


def measure(command, directory, env, mapper_label="bwa", track_sort=False):
    (directory / "command.sh").write_text(command + "\n")
    # Отдельная группа процессов позволяет измерить их совместный RSS.
    peak_rss = peak_disk = 0
    peak_tmp = observed = 0
    last_files = set()
    merge_start = None
    sort_log = directory / "sort.stderr.log"
    with (directory / "stdout.log").open("wb") as stdout, (directory / "stderr.log").open("wb") as stderr, (directory / "resources.tsv").open("w", newline="") as samples:
        writer = csv.writer(samples, delimiter="\t")
        header = ["elapsed_s", mapper_label + "_rss_kib", "view_rss_kib", "sort_rss_kib", "total_rss_kib", "directory_bytes"]
        if track_sort:
            header += ["sort_tmp_bytes", "sort_tmp_files"]
        writer.writerow(header)
        start = time.monotonic()
        with subprocess.Popen(
            [GNU_TIME, "-v", "-o", "total.time.txt", "bash", "-e", "-o", "pipefail", "-c", command],
            cwd=directory, env=env, stdout=stdout, stderr=stderr, start_new_session=True
        ) as proc:
            try:
                while True:
                    stage_rss, rss = process_rss(proc.pid, mapper_label)
                    peak_rss = max(peak_rss, rss)
                    sizes = tmp_bytes = 0
                    tmp_names = set()
                    # STAR создает и удаляет вложенные временные каталоги во время замера.
                    for root, _, files in os.walk(directory):
                        for filename in files:
                            try:
                                size = os.stat(os.path.join(root, filename)).st_size
                                sizes += size
                                if track_sort and filename.startswith("sort_tmp."):
                                    tmp_bytes += size
                                    tmp_names.add(filename)
                            except FileNotFoundError:
                                pass
                    peak_disk = max(peak_disk, sizes)
                    elapsed = time.monotonic() - start
                    done = proc.poll() is not None
                    row = [round(elapsed, 3), stage_rss[mapper_label], stage_rss["view"], stage_rss["sort"], rss, sizes]
                    if track_sort:
                        row += [tmp_bytes, len(tmp_names)]
                        observed += len(tmp_names - last_files)
                        last_files = tmp_names
                        peak_tmp = max(peak_tmp, tmp_bytes)
                        if not done and merge_start is None and sort_log.exists():
                            if b"[bam_sort_core] merging from" in sort_log.read_bytes():
                                merge_start = elapsed
                    writer.writerow(row)
                    samples.flush()
                    if done:
                        break
                    time.sleep(0.5)
            except BaseException:
                import signal
                try:
                    os.killpg(proc.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
                raise
    result = {"returncode": proc.returncode, "sampled_peak_sum_rss_kib": peak_rss,
              "sampled_peak_directory_bytes": peak_disk,
              "file_sizes_bytes": {name: (directory / name).stat().st_size
                                   for name in ("intermediate.sam", "intermediate.bam", "Aligned.out.bam", "sorted.bam")
                                   if (directory / name).is_file()}}
    if track_sort:
        # При отсутствии маркера или слишком коротком слиянии длительность неизвестна.
        result.update(peak_tmp_bytes=peak_tmp, tmp_files_observed=observed,
                      merge_s_approx=None if merge_start is None else round(elapsed - merge_start, 3))
    (directory / "resources.json").write_text(json.dumps(result, indent=2) + "\n")
    if proc.returncode:
        raise RuntimeError(f"Сбой схемы: {directory}; см. *.time.txt и *.log")
    return result


def validate_bam(directory, samtools, names, env):
    bam = directory / "sorted.bam"
    subprocess.run([samtools, "quickcheck", "-v", str(bam)], check=True, env=env)
    header = subprocess.check_output([samtools, "view", "-H", str(bam)], env=env)
    if not any(b"SO:queryname" in line.split(b"\t") for line in header.splitlines() if line.startswith(b"@HD\t")):
        raise ValueError("В заголовке BAM отсутствует SO:queryname")
    # Проверяем группировку по имени и покрытие исходных ID, включая unmapped.
    seen = set()
    previous = None
    count = 0
    with (directory / "records.sam").open("wb") as records:
        with subprocess.Popen([samtools, "view", str(bam)], stdout=subprocess.PIPE, env=env) as proc:
            for line in proc.stdout:
                name = line.split(b"\t", 1)[0]
                if name != previous:
                    if name in seen:
                        raise ValueError("Записи одного рида расположены в разных группах")
                    if previous is not None and name_compare(previous, name) > 0:
                        raise ValueError("Нарушен natural-порядок имен ридов")
                    seen.add(name)
                    previous = name
                records.write(line)
                count += 1
            if proc.wait():
                raise RuntimeError("samtools view завершился с ошибкой")
    if seen != names:
        raise ValueError("Набор имен ридов BAM отличается от FASTQ")
    # Сравниваем все SAM-записи с учетом кратности, независимо от порядка.
    # Заголовки BAM не входят в хеш; сортировка сравнения не входит в замер.
    with (directory / "records.sorted.sam").open("wb") as output:
        subprocess.run(["sort", "-T", str(directory), str(directory / "records.sam")],
                       stdout=output, check=True, env=env)
    digest = sha256_file(directory / "records.sorted.sam")
    for name in ("records.sam", "records.sorted.sam"):
        (directory / name).unlink()
    return {"records": count, "read_ids": len(seen), "records_sha256": digest,
            "bam_bytes": bam.stat().st_size}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bwa", type=Path, required=True)
    parser.add_argument("--index", type=Path, required=True)
    parser.add_argument("--fastq", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--reads", type=int, default=100000)
    parser.add_argument("--require-full-input", action="store_true")
    parser.add_argument("--bwa-config", choices=("default", "k17", "k11"), default="k17")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--sort-threads", type=int, default=0)
    parser.add_argument("--sort-memory", default="768M")
    parser.add_argument("--sort-compression", choices=("default", *map(str, range(10))), default="default")
    parser.add_argument("--scheme", choices=("all", "1_direct"), default="all")
    parser.add_argument("--reference", type=Path, help="Каталог проверенного четырехсхемного сравнения для 1_direct")
    args = parser.parse_args()
    if (args.scheme == "1_direct") != (args.reference is not None):
        parser.error("Для одной схемы 1_direct необходимо указать --reference; для all не нужно")
    if args.reads < 1 or args.threads < 1 or args.sort_threads < 0:
        parser.error("Число ридов и потоков должно быть допустимым")
    bwa = str(args.bwa.resolve())
    index = str(args.index.resolve())
    samtools = shutil.which("samtools")
    if samtools:
        samtools = str(Path(samtools).absolute())
    if not samtools or not os.access(bwa, os.X_OK):
        parser.error("Не найден исполняемый BWA или samtools")
    index_files = [Path(index + ext) for ext in (".amb", ".ann", ".bwt", ".pac", ".sa")]
    if not all(path.is_file() for path in index_files):
        parser.error("Отсутствуют файлы индекса BWA")
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, LC_ALL="C")
    (out / "host_resources.json").write_text(json.dumps(resource_snapshot(out), indent=2) + "\n")
    reads = out / "reads.fastq"
    names, digest = sample_fastq(args.fastq, reads, args.reads, args.require_full_input)
    bwa_params = {
        "default": [],
        "k17": ["-Y", "-a", "-k", "17", "-T", "1"],
        "k11": ["-Y", "-a", "-k", "11", "-T", "1"],
    }
    bwa_command = [bwa, "mem", "-t", str(args.threads), *bwa_params[args.bwa_config], index, str(reads)]
    bwa_version = subprocess.run([bwa], capture_output=True, text=True, env=env)
    manifest = {"fastq": str(args.fastq.resolve()), "sample_policy": "full FASTQ" if args.require_full_input else "first N records",
                "bwa_config": args.bwa_config,
                "n_reads": args.reads, "sample_sha256": digest, "bwa_command": bwa_command,
                "bwa_version_output": bwa_version.stdout + bwa_version.stderr,
                "samtools_version": subprocess.check_output([samtools, "--version"], text=True, env=env),
                "sort_threads": args.sort_threads, "sort_memory": args.sort_memory,
                "sort_compression": args.sort_compression, "scheme": args.scheme,
                "index_files": {str(p): {"bytes": p.stat().st_size, "mtime_ns": p.stat().st_mtime_ns,
                                         "sha256": sha256_file(p)} for p in index_files},
                "disk_free_bytes": shutil.disk_usage(out).free}
    reference_run = None
    if args.reference is not None:
        reference = args.reference.resolve()
        reference_manifest = json.loads((reference / "manifest.json").read_text())
        reference_summary = json.loads((reference / "summary.json").read_text())
        if reference_summary["status"] != "PASS" or not reference_summary["record_multisets_equal"]:
            raise ValueError("Контрольное сравнение не прошло проверку")
        reference_run = next(row for row in reference_summary["runs"] if row["scheme"] == "1_direct")
        # Меняем только sort: проверяем неизменность входа, картирования и версий.
        for key in ("sample_sha256", "n_reads", "bwa_config", "bwa_version_output", "samtools_version"):
            if manifest[key] != reference_manifest[key]:
                raise ValueError(f"Контроль отличается: {key}")
        if manifest["bwa_command"][:-1] != reference_manifest["bwa_command"][:-1]:
            raise ValueError("Команда картирования отличается от контроля")
        index_hashes = {path: item["sha256"] for path, item in manifest["index_files"].items()}
        reference_index_hashes = {path: item["sha256"] for path, item in reference_manifest["index_files"].items()}
        if index_hashes != reference_index_hashes:
            raise ValueError("Индекс отличается от контроля")
        manifest["reference"] = str(reference)
        manifest["reference_records_sha256"] = reference_run["records_sha256"]
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    bwa_run = timed("bwa", bwa_command)
    view = timed("view", [samtools, "view", "-hb", "-"])
    def sort(source):
        compression = [] if args.sort_compression == "default" else ["-l", args.sort_compression]
        return timed("sort", [samtools, "sort", "-n", "-@", str(args.sort_threads), "-m", args.sort_memory,
                              *compression, "-T", "./sort_tmp", "-o", "sorted.bam", source])
    schemes = {
        "0_legacy": bwa_run + " | " + view + " | " + sort("-"),
        "1_direct": bwa_run + " | " + sort("-"),
        "2_sam": bwa_run + " > intermediate.sam\n" + sort("intermediate.sam"),
        "3_bam": bwa_run + " | " + view + " > intermediate.bam\n" + sort("intermediate.bam"),
    }
    if args.scheme == "1_direct":
        schemes = {"1_direct": schemes["1_direct"]}
    results = []
    for name, command in schemes.items():
        directory = out / name
        directory.mkdir()
        print(name, flush=True)
        resources = measure(command, directory, env)
        validation = validate_bam(directory, samtools, names, env)
        result = {"scheme": name, **resources, **validation}
        (directory / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        results.append(result)
        print(json.dumps(result), flush=True)
    equal = len({row["records_sha256"] for row in results}) == 1
    if reference_run is not None:
        equal = all(results[0][key] == reference_run[key] for key in ("records_sha256", "records", "read_ids"))
    summary = {"status": "PASS" if equal else "FAIL", "record_multisets_equal": equal, "runs": results}
    if reference_run is not None:
        summary["reference"] = str(reference)
        summary["reference_records_sha256"] = reference_run["records_sha256"]
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if not equal:
        raise RuntimeError("Содержимое BAM различается")


if __name__ == "__main__":
    main()
