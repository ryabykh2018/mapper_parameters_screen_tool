#!/usr/bin/env python3
"""GRID-seq DNA. Последовательные парные измерения BWA-MEM и samtools sort -n."""
import argparse
import csv
import ctypes
import fcntl
import hashlib
import json
import os
import random
import re
import shlex
import shutil
import signal
import struct
import subprocess
import sys
import time
from contextlib import ExitStack, suppress
from datetime import datetime
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
ENV = dict(os.environ, LC_ALL="C")
GIB = 1024**3
GNU_TIME = "/usr/bin/time" if Path("/usr/bin/time").is_file() else shutil.which("time")
STAGES = ("bwa", "view", "sort")


def load_config(path=HERE / "config.yaml", datasets=HERE.parents[1] / "configs/datasets.yaml"):
    cfg = yaml.safe_load(Path(path).read_text())
    data = yaml.safe_load(Path(datasets).read_text())["ATA"][cfg["dataset"]]
    cfg.update(first_fastq=data["dna_fastq"], index=data["indices"]["bwa_mem"],
               genome=data["genome"], run=data["pairing"]["dna_run"])
    cfg["sizes"] = {"1M": data["n_reads_input"], **cfg["additional_sizes"], "full": cfg["full_reads"]}
    sizes = list(cfg["sizes"].values())
    if sizes != sorted(set(sizes)) or sizes[0] <= 0 or cfg["bwa"]["threads"] < 1:
        raise ValueError("Проверьте размеры и потоки BWA")
    root = Path(cfg["results_root"]).expanduser().resolve()
    cfg["results_root"] = str(root)
    if cfg["archive"] and root.is_relative_to(Path(cfg["archive"]).resolve()):
        raise ValueError("Новая серия должна храниться вне архива")
    return cfg


def read(path):
    return json.loads(path.read_text())


def save(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n")
    tmp.replace(path)


def write_table(path, rows):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as out:
        if rows:
            writer = csv.DictWriter(out, list(rows[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
    tmp.replace(path)


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fastq(path, run):
    """Четыре строки на рид. Только исходные SRA-имена вида SRR18961956.123."""
    pattern = re.compile(rb"@" + re.escape(run.encode()) + rb"\.([1-9][0-9]*)")
    with path.open("rb") as f:
        for number, header in enumerate(f, 1):
            seq, plus, qual = f.readline(), f.readline(), f.readline()
            match = pattern.fullmatch(header.split(None, 1)[0]) if header.strip() else None
            bases, quals = seq.rstrip(b"\r\n"), qual.rstrip(b"\r\n")
            if not match or not plus.startswith(b"+") or not bases or len(bases) != len(quals):
                raise ValueError(f"{path}, запись {number}: проверьте ID, последовательность и качество")
            yield match[1], bases, quals, header + seq + plus + qual


def sample_spec(cfg):
    return {k: cfg[k] for k in ("first_fastq", "full_fastq", "run", "sizes", "seed")}


def expected_ids(index, levels, run):
    """Эталон порядка имен без хранения десятков миллионов строк Python в RAM."""
    ordered = index.with_suffix(".sorted")
    subprocess.run(["sort", "-n", "-k1,1", "--parallel=1", "-S", "128M", "-T", index.parent,
                    "-o", ordered, index], check=True, env=ENV)
    previous = 0
    digests = [hashlib.sha256() for _ in levels]
    counts = [0] * len(levels)
    prefix = run.encode() + b"."
    with ordered.open("rb") as f:
        for line in f:
            spot, level = line.split()
            if int(spot) <= previous:
                raise ValueError(f"Повтор ID в исходных данных: {run}.{spot.decode()}")
            previous = int(spot)
            name = prefix + spot + b"\n"
            for i in range(int(level), len(levels)):
                digests[i].update(name)
                counts[i] += 1
    if counts != list(levels.values()):
        raise ValueError(f"Не совпали размеры вложенных выборок: {counts}")
    ordered.unlink()
    index.unlink()
    return [h.hexdigest() for h in digests]


def prepare(cfg, target):
    """Один проход по полному FASTQ. Каждая запись попадает во все старшие уровни."""
    sizes = cfg["sizes"]
    first, full = Path(cfg["first_fastq"]), Path(cfg["full_fastq"])
    first_reads = {}
    first_hash = hashlib.sha256()
    for spot, seq, qual, block in fastq(first, cfg["run"]):
        if spot in first_reads:
            raise ValueError(f"Повтор ID в 1M: {spot!r}")
        first_reads[spot] = seq, qual
        first_hash.update(block)
    if len(first_reads) != sizes["1M"]:
        raise ValueError(f"В 1M обнаружено {len(first_reads)} ридов")

    # Для каждого оставшегося рида случайно назначаем первый уровень включения.
    # Один байт на рид. Фиксированная кратность меток дает точные размеры.
    counts = np.diff(list(sizes.values()))
    labels = np.repeat(np.arange(1, len(sizes), dtype=np.uint8), counts)
    np.random.default_rng(cfg["seed"]).shuffle(labels)
    hashes = {"1M": first_hash, "full": hashlib.sha256()}
    index = target / "spots.tsv"
    consumed = total = 0
    with ExitStack() as files:
        ids = files.enter_context(index.open("xb"))
        outputs = [files.enter_context((target / f"{key}.fastq").open("xb"))
                   for key in cfg["additional_sizes"]]
        for spot, seq, qual, block in fastq(full, cfg["run"]):
            total += 1
            saved = first_reads.pop(spot, None)
            if saved is not None:
                if saved != (seq, qual):
                    raise ValueError(f"1M и полный FASTQ различаются для {spot!r}")
                level = 0
            else:
                if consumed == len(labels):
                    raise ValueError("Лишние риды в полном FASTQ или отсутствуют ID из 1M")
                level = int(labels[consumed])
                consumed += 1
            ids.write(spot + b"\t%d\n" % level)
            hashes["full"].update(block)
            for j in range(max(1, level), len(sizes) - 1):
                outputs[j - 1].write(block)
    if first_reads or total != sizes["full"]:
        raise ValueError(f"Всего {total} ридов, из 1M не найдено {len(first_reads)}")
    del first_reads, labels

    names = expected_ids(index, sizes, cfg["run"])
    samples = {}
    for key, digest in zip(sizes, names):
        path = {"1M": first, "full": full}.get(key, target / f"{key}.fastq")
        checksum = sha256_file(path) if key in cfg["additional_sizes"] else hashes[key].hexdigest()
        samples[key] = dict(reads=sizes[key], bytes=path.stat().st_size, sha256=checksum,
                            names_sha256=digest, path=str(path) if key in ("1M", "full") else path.name)
    save(target / "manifest.json", dict(spec=sample_spec(cfg), samples=samples, numpy=np.__version__))


def inputs(cfg, directory, verify=()):
    manifest = json.loads((directory / "manifest.json").read_text())
    if manifest["spec"] != sample_spec(cfg):
        raise ValueError("Входы, размеры или seed изменились. Выберите новый results_root.")
    samples = manifest["samples"]
    if {key: item["reads"] for key, item in samples.items()} != cfg["sizes"]:
        raise ValueError("Размеры выборок в manifest.json отличаются от плана")
    for key, item in samples.items():
        path = directory / item["path"]
        if path.stat().st_size != item["bytes"] or (key in verify and sha256_file(path) != item["sha256"]):
            raise ValueError(f"Изменен FASTQ: {path}")
        item["path"] = str(path)
    return samples


def sample_directory(cfg):
    local = Path(cfg["results_root"]) / "samples"
    if local.exists() or not cfg["archive"]:
        return local
    return Path(cfg["archive"]) / "samples"


def make_plan(cfg):
    """Пилот идет первым. Внутри пары меняется только способ передачи."""
    rng = random.Random(cfg["seed"])
    sort = cfg["samtools"]
    settings = list(product(sort["threads"], sort["memory"]))
    if len(set(settings)) != len(settings) or not settings:
        raise ValueError("Пустая сетка или повтор параметров")
    pilot, rest = [], []
    for size in cfg["sizes"]:
        order = ["pipe", "bam"] * (len(settings) // 2) + ["pipe"] * (len(settings) % 2)
        rng.shuffle(order)
        for (threads, memory), first in zip(settings, order):
            block = pilot if size == "1M" else rest
            block.append((size, threads, memory, first))
    rng.shuffle(pilot)
    rng.shuffle(rest)
    plan = []
    for pair, (size, threads, memory, first) in enumerate(pilot + rest, 1):
        for route in (first, "bam" if first == "pipe" else "pipe"):
            plan.append(dict(number=len(plan)+1, pair=pair, size=size, route=route,
                             threads=threads, memory=memory))
    return plan


def run_path(root, task):
    name = "{route}_t{threads}_m{memory}".format(**task)
    return root / "runs" / task["size"] / name


def check_environment(cfg):
    bwa = cfg["bwa"]["executable"]
    for tool in (bwa, "samtools", GNU_TIME, "sort", "bash"):
        if not tool or not shutil.which(tool):
            raise FileNotFoundError(f"Нет программы {tool or 'GNU time'}")
    sam = str(Path(shutil.which("samtools")).absolute())
    version = subprocess.check_output([sam, "--version"], env=ENV, text=True, errors="replace")
    v = cfg["samtools"]["version"]
    if version.splitlines()[:2] != [f"samtools {v}", f"Using htslib {v}"]:
        raise ValueError(f"Нужны samtools и HTSlib {v}. Обнаружено {sam}: {version[:60]}")
    bwa_info = subprocess.run([bwa], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              env=ENV, text=True).stdout.strip()
    if "Version:" not in bwa_info:
        raise ValueError(f"Не удалось определить версию BWA: {bwa}")
    return dict(python=sys.version, interpreter=sys.executable, numpy=np.__version__, yaml=yaml.__version__,
                samtools=sam, samtools_version=version, bwa_version=bwa_info, timer=GNU_TIME)


def build_command(cfg, task, fastq_path, sam):
    def timed(label, args):
        return shlex.join([GNU_TIME, "-v", "-o", f"logs/{label}.time", *map(str, args)]) + \
            f" 2>logs/{label}.stderr.log"

    bwa = cfg["bwa"]
    mapping = timed("bwa", [bwa["executable"], "mem", "-t", bwa["threads"],
                            *bwa["parameters"], cfg["index"], fastq_path])
    pipe = task["route"] == "pipe"
    sorting = timed("sort", [sam, "sort", "-n", "-@", task["threads"], "-m", task["memory"],
                             "-T", "./sort_tmp", "-o", "sorted.bam", "-" if pipe else "intermediate.bam"])
    if pipe:
        command = mapping + " | " + sorting
    else:
        view = timed("view", [sam, "view", "-hb", "-"])
        command = mapping + " | " + view + " > intermediate.bam\n" + sorting
    return "set -eo pipefail\n" + command + "\n"


def record_signature(lines, sample):
    """В памяти одна группа QNAME. Сохраняем все поля SAM и кратность, кроме заголовков."""
    names, records = hashlib.sha256(), hashlib.sha256()
    n_ids = n_records = 0
    prefix = None
    group = []
    for record in lines:
        if prefix is None or not record.startswith(prefix):
            if group:
                group.sort()
                records.update(b"".join(group))
                group.clear()
            rid = record.split(b"\t", 1)[0]
            prefix = rid + b"\t"
            names.update(rid + b"\n")
            n_ids += 1
        n_records += 1
        group.append(record)
    group.sort()
    records.update(b"".join(group))

    # У всех имен один префикс и целочисленный суффикс без ведущих нулей.
    # Совпадение с отсортированными ID FASTQ одновременно проверяет имена,
    # порядок и отсутствие повторного появления группы после другого рида.
    if n_ids != sample["reads"] or names.hexdigest() != sample["names_sha256"]:
        raise ValueError("Отличаются имена, их порядок или группировка относительно FASTQ")
    return dict(records=n_records, read_ids=n_ids, records_sha256=records.hexdigest())


def validate_bam(directory):
    spec = read(directory / "manifest.json")
    sam = spec["samtools"]
    bam = directory / "sorted.bam"
    subprocess.run([sam, "quickcheck", "-v", bam], check=True)
    header = subprocess.check_output([sam, "view", "-H", bam])
    if not any(b"SO:queryname" in line.split(b"\t") for line in header.splitlines() if line.startswith(b"@HD\t")):
        raise ValueError("Нет SO:queryname")
    with subprocess.Popen([sam, "view", bam], stdout=subprocess.PIPE, bufsize=1024**2) as proc:
        signature = record_signature(proc.stdout, spec["sample"])
        if proc.wait():
            raise RuntimeError("Ошибка чтения BAM")
    save(directory / "validation.json", signature)


def read_time(path):
    fields = {}
    for line in path.read_text().splitlines():
        key, sep, value = line.strip().rpartition(": ")
        if sep:
            fields[key] = value
    if int(fields["Exit status"]) != 0:
        raise RuntimeError(f"Ненулевой код возврата: {path}")
    real = 0
    for part in fields["Elapsed (wall clock) time (h:mm:ss or m:ss)"].split(":"):
        real = 60 * real + float(part)
    user = float(fields["User time (seconds)"])
    system = float(fields["System time (seconds)"])
    return dict(real_s=real, user_s=user, system_s=system, cpu_s=round(user+system, 4),
                rss_gib=int(fields["Maximum resident set size (kbytes)"]) / 1024**2)


def watch_creations(directory):
    # Временные файлы samtools могут исчезнуть между соседними замерами RSS.
    # На Linux получаем число событий создания через inotify, если он доступен.
    libc = ctypes.CDLL(None)
    if not hasattr(libc, "inotify_init1"):
        return None
    fd = libc.inotify_init1(os.O_NONBLOCK | os.O_CLOEXEC)
    if fd < 0:
        return None
    if libc.inotify_add_watch(fd, os.fsencode(directory), 0x100) < 0:  # IN_CREATE
        os.close(fd)
        return None
    return fd


def count_creations(fd):
    if fd is None:
        return None
    count = 0
    while True:
        try:
            events = os.read(fd, 65536)
        except BlockingIOError:
            return count
        pos = 0
        while pos < len(events):
            _, mask, _, length = struct.unpack_from("iIII", events, pos)
            if mask & 0x4000:  # IN_Q_OVERFLOW
                return None
            if mask & 0x100 and events.startswith(b"sort_tmp.", pos + 16):
                count += 1
            pos += 16 + length


def disk_snapshot(devices):
    rows = {}
    for line in Path("/proc/diskstats").read_text().splitlines():
        fields = line.split()
        if fields[2] in devices:
            # Завершенные запросы, секторы и миллисекунды чтения/записи, занятость.
            rows[fields[2]] = tuple(int(fields[i]) for i in (3, 5, 6, 7, 9, 10, 12))
    return rows


def disk_rates(before, after, seconds):
    reads, sectors_in, read_ms, writes, sectors_out, write_ms, busy = [
        b - a for a, b in zip(before, after)]
    if min(reads, sectors_in, read_ms, writes, sectors_out, write_ms, busy) < 0:
        return [None] * 4
    requests = reads + writes
    return [sectors_in / (2048 * seconds), sectors_out / (2048 * seconds),
            100 * busy / (1000 * seconds), (read_ms + write_ms) / requests if requests else None]


def monitor_processes(group, previous, dt):
    """RSS группы и CPU основных программ по разности счетчиков /proc/<pid>/stat."""
    rss = dict.fromkeys(STAGES, 0)
    cpu = dict.fromkeys(STAGES, 0.0)
    ticks = {}
    total = 0
    for pid in os.listdir("/proc"):
        if not pid.isdigit():
            continue
        try:
            proc = Path("/proc") / pid
            # После имени процесса нумерация полей начинается с 3.
            fields = (proc / "stat").read_bytes().rsplit(b") ", 1)[1].split()
            if int(fields[2]) != group:
                continue
            memory = int(fields[21]) * os.sysconf("SC_PAGE_SIZE") // 1024
            total += memory
            args = (proc / "cmdline").read_bytes().split(b"\0", 2)
        except (FileNotFoundError, ProcessLookupError, PermissionError, IndexError):
            continue
        if len(args) < 2 or args[1] not in (b"mem", b"view", b"sort"):
            continue
        label = "bwa" if args[1] == b"mem" else args[1].decode()
        rss[label] += memory
        ticks[pid] = int(fields[11]) + int(fields[12])
        if previous is not None and dt > 0:
            cpu[label] += (ticks[pid] - previous.get(pid, 0)) / (os.sysconf("SC_CLK_TCK") * dt)
    return ticks, [*rss.values(), total, *cpu.values(), sum(cpu.values())]


def file_sizes(directory):
    total = tmp = count = 0
    for path in directory.rglob("*"):
        try:
            if path.is_file():
                size = path.stat().st_size
                total += size
                if path.name.startswith("sort_tmp."):
                    tmp += size
                    count += 1
        except FileNotFoundError:
            pass  # Временный файл уже удален.
    return total, tmp, count


def measure(directory, monitoring):
    devices = monitoring["devices"]
    delay = monitoring["disk_interval"]
    previous_disk = disk_snapshot(devices)
    last_disk = time.monotonic()
    disk_rows = []

    def sample_disks(now, elapsed):
        nonlocal last_disk, previous_disk
        current = disk_snapshot(devices)
        for name in sorted(previous_disk.keys() & current.keys()):
            values = disk_rates(previous_disk[name], current[name], now - last_disk)
            disk_rows.append([elapsed, name, *values])
        previous_disk, last_disk = current, now

    # Опрос перед запуском. Отрицательные отметки времени относятся к фону.
    deadline = last_disk + monitoring["baseline_s"]
    while time.monotonic() < deadline:
        time.sleep(max(0, min(delay, deadline - time.monotonic())))
        now = time.monotonic()
        sample_disks(now, min(0, now - deadline))

    fields = ["elapsed_s", "bwa_kib", "view_kib", "sort_kib", "total_kib",
              "bwa_cpu", "view_cpu", "sort_cpu", "total_cpu", "files_bytes", "tmp_bytes", "tmp_files"]
    peaks = dict.fromkeys(fields, 0)
    merge = None
    sort_log = directory / "logs/sort.stderr.log"
    command = [GNU_TIME, "-v", "-o", "logs/total.time", "bash", "command.sh"]
    with (directory / "resources.tsv").open("w", buffering=1) as trace, \
            (directory / "logs/mapping.log").open("wb") as log:
        writer = csv.writer(trace, delimiter="\t")
        writer.writerow(fields)
        fd = watch_creations(directory)
        try:
            start = last = time.monotonic()
            ticks = None
            with subprocess.Popen(command, cwd=directory, env=ENV, start_new_session=True,
                                  stdout=log, stderr=log) as job:
                try:
                    while True:
                        now = time.monotonic()
                        elapsed = now - start
                        ticks, metrics = monitor_processes(job.pid, ticks, now - last)
                        last = now
                        row = [elapsed, *metrics, *file_sizes(directory)]
                        writer.writerow(row)
                        for key, value in zip(fields, row):
                            peaks[key] = max(peaks[key], value)
                        done = job.poll() is not None
                        if now - last_disk >= delay or done:
                            sample_disks(now, elapsed)
                        if done:
                            break
                        if merge is None and sort_log.exists() and b"[bam_sort_core] merging from" in sort_log.read_bytes():
                            merge = elapsed
                        with suppress(subprocess.TimeoutExpired):
                            job.wait(timeout=monitoring["processes_interval"])
                except BaseException:
                    with suppress(ProcessLookupError):
                        os.killpg(job.pid, signal.SIGTERM)
                    raise
            if job.returncode:
                raise RuntimeError(f"Ошибка картирования или сортировки. См. {directory}/logs")
            created = count_creations(fd)
        finally:
            if fd is not None:
                os.close(fd)
    with (directory / "disks.tsv").open("w") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["elapsed_s", "device", "read_mib_s", "write_mib_s", "busy_pct", "await_ms"])
        writer.writerows(disk_rows)
    if created is not None and created < peaks["tmp_files"]:
        created = None
    result = read_time(directory / "logs/total.time")
    result.pop("rss_gib")
    for stage in STAGES:
        path = directory / f"logs/{stage}.time"
        if path.exists():
            result.update({stage+"_"+k: v for k, v in read_time(path).items()})
    result["mean_cpu"] = result["cpu_s"] / result["real_s"] if result["real_s"] else None
    return dict(**result, peak_rss_gib=peaks["total_kib"]/1024**2, peak_cpu=peaks["total_cpu"],
                peak_files_gib=peaks["files_bytes"]/GIB, peak_tmp_gib=peaks["tmp_bytes"]/GIB,
                tmp_created=created, max_tmp_files=peaks["tmp_files"],
                merge_s_approx=None if merge is None else max(0, result["real_s"]-merge))


def setup(cfg, root, plan):
    """Фиксируем одну среду и один набор входов на всю серию."""
    env = check_environment(cfg)
    source = sample_directory(cfg)
    samples = inputs(cfg, source, cfg["sizes"])
    manifest_hash = sha256_file(source / "manifest.json")
    if source != root / "samples" and (source.parent / "setup.json").exists():
        if read(source.parent / "setup.json")["samples_sha256"] != manifest_hash:
            raise ValueError("Манифест старой серии изменен")
    paths = [cfg["bwa"]["executable"], env["samtools"], GNU_TIME, str(Path(__file__).resolve())]
    paths.extend(cfg["index"] + ext for ext in (".amb", ".ann", ".bwt", ".pac", ".sa"))
    env.update(config=cfg, samples_sha256=manifest_hash, sample_directory=str(source),
               hashes={p: sha256_file(Path(p)) for p in paths}, plan=plan)
    path = root / "environment.json"
    if path.exists():
        if read(path) != env:
            raise ValueError(f"Изменилась среда, программа, план или входные файлы. Сравните с {path}")
    else:
        if (root / "runs").exists() or (root / "setup.json").exists():
            raise ValueError("Занятый каталог без environment.json")
        save(path, env)
    (root / "config.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    write_table(root / "plan.tsv", plan)
    return samples, env["samtools"], sha256_file(path)


def signature(row):
    return {k: row[k] for k in ("read_ids", "records", "records_sha256")}


def results(cfg, verify=False):
    """Для графиков сверяем метаданные. При продолжении проверяем также файлы."""
    root = Path(cfg["results_root"])
    if not (root / "environment.json").exists():
        if (root / "runs").exists():
            raise ValueError("Отсутствует environment.json")
        return []
    env = read(root / "environment.json")
    if env["config"] != cfg or env["plan"] != make_plan(cfg):
        raise ValueError("Конфигурация отличается от сохраненной")
    digest = sha256_file(root / "environment.json")
    rows = []
    for task in env["plan"]:
        directory = run_path(root, task)
        if not (directory / "result.json").exists():
            continue
        row = read(directory / "result.json")
        if (row["status"] != "PASS" or row["environment"] != digest or
                any(row[k] != v for k, v in task.items()) or row["read_ids"] != cfg["sizes"][task["size"]]
                or signature(row) != read(directory.parent / "reference.json")):
            raise ValueError(f"Несовместимый результат {directory}")
        files = row.pop("hashes")
        required = {"sorted.bam", "manifest.json", "command.sh", "resources.tsv", "disks.tsv",
                    "validation.json", "logs/total.time", "logs/validation.time"}
        if task["route"] == "bam":
            required.add("intermediate.bam")
        if not required.issubset(files) or signature(row) != read(directory / "validation.json"):
            raise ValueError(f"Неполный контроль результата {directory}")
        if verify:
            for name, checksum in files.items():
                if sha256_file(directory / name) != checksum:
                    raise ValueError(f"Изменен файл {directory / name}")
        rows.append(row)
    return rows


def archived_matches(cfg, rows, version="1.11"):
    """Сравниваем старые сводки только при совпадении входов и настроек BWA и sort."""
    if not rows or not cfg["archive"]:
        return []
    archive = Path(cfg["archive"])
    if not (archive / "setup.json").is_file():
        return []
    old = read(archive / "setup.json")
    new = read(Path(cfg["results_root"]) / "environment.json")
    bwa = cfg["bwa"]
    params = dict(bwa=bwa["executable"], bwa_args=bwa["parameters"], index=cfg["index"],
                  threads=bwa["threads"])
    index = {cfg["index"] + ext for ext in (".amb", ".ann", ".bwt", ".pac", ".sa")}
    if (old["samtools_version"].splitlines()[0] != f"samtools {version}" or
            old["parameters"] != params or set(old["index"]) != index or
            any(new["hashes"][k] != v for k, v in old["index"].items()) or
            old["binaries"][params["bwa"]] != new["hashes"][params["bwa"]]):
        return []
    digest = sha256_file(archive / "setup.json")
    matches = []
    for row in rows:
        if row["threads"] != 4:
            continue
        name = "{route}_m{memory}_ldefault".format(**row)
        path = archive / "runs" / row["size"] / name
        if not (path / "result.json").exists():
            continue
        other = read(path / "result.json")
        spec = read(path / "manifest.json")
        if (other["status"] != "PASS" or spec["setup_sha256"] != digest or
                spec["sample"]["sha256"] != row["fastq_sha256"] or
                other["logs"]["manifest.json"] != sha256_file(path / "manifest.json") or
                other["compression"] != "default" or spec["compression"] != "default" or
                any(other[k] != row[k] or spec[k] != row[k] for k in ("size", "route", "memory")) or
                signature(other) != read(path.parent / "reference.json")):
            raise ValueError(f"Несовместимая архивная запись {path}")
        match = dict(number=row["number"], size=row["size"], route=row["route"], memory=row["memory"],
                     same_records=signature(row) == signature(other))
        for key in ("real_s", "cpu_s", "peak_rss_gib", "peak_files_gib", "bam_gib"):
            match["old_"+key] = other[key]
            match["new_"+key] = row[key]
        matches.append(match)
    return matches


def summary(root, rows):
    if rows:
        keys = dict.fromkeys(k for row in rows for k in row)
        write_table(root / "results.tsv", [dict(keys, **row) for row in rows])


def log(root, message):
    line = f"{datetime.now().astimezone().isoformat(timespec='seconds')}  {message}"
    with (root / "progress.log").open("a") as out:
        print(line, file=out)
    try:
        print(line, flush=True)
    except BrokenPipeError:
        sys.stdout = open(os.devnull, "w")  # Консоль закрыта. Продолжаем вести progress.log.


def run_experiment(cfg, task, sample, sam, digest):
    root = Path(cfg["results_root"])
    directory = run_path(root, task)
    if directory.exists():
        if (directory / "result.json").exists():
            raise ValueError(f"Уже есть результат {directory}")
        # Сохраняем незавершенный каталог целиком. Готовые измерения не перемещаем.
        backup = root / "interrupted" / str(time.time_ns()) / task["size"]
        backup.mkdir(parents=True)
        directory.rename(backup / directory.name)
        log(root, f"Незавершенная попытка сохранена в {backup}")
    (directory / "logs").mkdir(parents=True)
    memory = {line.split(":")[0]: int(line.split()[1]) for line in Path("/proc/meminfo").read_text().splitlines()
              if line.startswith(("MemTotal:", "MemAvailable:"))}
    save(directory / "manifest.json", dict(task=task, sample=sample, samtools=sam, environment=digest,
         host=os.uname().nodename, cpus=sorted(os.sched_getaffinity(0)), memory_kib=memory,
         disk_free_bytes=shutil.disk_usage(root).free))
    (directory / "command.sh").write_text(build_command(cfg, task, sample["path"], sam))
    started = datetime.now().astimezone().isoformat()
    measured = measure(directory, cfg["monitoring"])
    log(root, f"Проверка BAM {directory.name} / {task['size']}")
    with (directory / "logs/validation.log").open("wb") as out:
        subprocess.run([GNU_TIME, "-v", "-o", "logs/validation.time", sys.executable,
                        str(Path(__file__).resolve()), "_validate", str(directory)],
                       check=True, env=ENV, cwd=directory, stdout=out, stderr=out)
    validation = read_time(directory / "logs/validation.time")
    check = read(directory / "validation.json")
    ref = directory.parent / "reference.json"
    if ref.exists() and read(ref) != check:
        raise ValueError(f"Записи BAM отличаются от контроля {ref}")
    if not ref.exists():
        save(ref, check)
    intermediate = directory / "intermediate.bam"
    row = dict(**task, **measured, **check, environment=digest, status="PASS", started=started,
               finished=datetime.now().astimezone().isoformat(), fastq_sha256=sample["sha256"],
               fastq_gib=sample["bytes"]/GIB, bam_gib=(directory / "sorted.bam").stat().st_size/GIB,
               intermediate_gib=intermediate.stat().st_size/GIB if task["route"] == "bam" else 0,
               validation_s=validation["real_s"], validation_cpu_s=validation["cpu_s"],
               validation_max_rss_gib=validation["rss_gib"])
    hashes = {str(f.relative_to(directory)): sha256_file(f) for f in directory.rglob("*") if f.is_file()}
    save(directory / "result.json", dict(**row, hashes=hashes))
    return row


def run(cfg, plan, selected):
    root = Path(cfg["results_root"])
    log(root, "Проверка среды, FASTQ, индекса и сохраненных результатов")
    missing = set(cfg["monitoring"]["devices"]) - disk_snapshot(cfg["monitoring"]["devices"]).keys()
    if missing:
        log(root, f"Нет счетчиков для дисков {sorted(missing)}. Их графики будут неполными.")
    samples, sam, digest = setup(cfg, root, plan)
    rows = results(cfg, verify=True)
    summary(root, rows)
    done = {r["number"] for r in rows}
    for task in selected:
        if task["number"] in done:
            continue
        label = "{size} {route} -@ {threads} -m {memory}".format(**task)
        log(root, f"[{len(rows)}/{len(plan)}] RUN {label}")
        row = run_experiment(cfg, task, samples[task["size"]], sam, digest)
        rows.append(row)
        summary(root, rows)
        log(root, f"[{len(rows)}/{len(plan)}] PASS {label}  Real {row['real_s']} с")
    log(root, f"Выбранные задачи завершены. Всего готово {len(rows)} из {len(plan)}")


def main():
    if sys.argv[1:2] == ["_validate"]:
        validate_bam(Path(sys.argv[2]))
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["plan", "prepare", "run", "status"])
    parser.add_argument("--config", type=Path, default=HERE / "config.yaml")
    parser.add_argument("--size")
    parser.add_argument("--route", choices=["pipe", "bam"])
    parser.add_argument("--threads", type=int)
    parser.add_argument("--memory")
    parser.add_argument("--repeat", type=int, help="Положительный номер независимого повтора")
    args = parser.parse_args()
    cfg = load_config(args.config)
    root = Path(cfg["results_root"])
    if args.repeat is not None:
        if args.repeat < 1:
            parser.error("Номер повтора должен быть положительным")
        if (root / "samples/manifest.json").is_file():
            cfg["archive"] = str(root)
        root = root / "repeats" / str(args.repeat)
        cfg["results_root"] = str(root)
    plan = make_plan(cfg)
    filters = {k: v for k, v in vars(args).items() if k in plan[0] and v is not None}
    selected = [task for task in plan if all(task[k] == v for k, v in filters.items())]
    if not selected:
        parser.error("В плане нет таких сочетаний")
    if args.action == "plan":
        env = check_environment(cfg)
        print(env["samtools"], *env["samtools_version"].splitlines()[:2])
        for task in selected:
            print(*task.values())
        print("Выбрано", len(selected), "из", len(plan))
        return
    if args.action == "status":
        rows = results(cfg)
        print(f"Готово {len(rows)} из {len(plan)}")
        if (root / ".lock").exists():
            with (root / ".lock").open() as lock:
                try:
                    fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
                    print("Сейчас скрипт не запущен")
                except BlockingIOError:
                    print("Скрипт работает")
        if (root / "progress.log").exists():
            lines = (root / "progress.log").read_text().splitlines()
            if lines:
                print("Последнее событие:", lines[-1])
        for task in plan:
            directory = run_path(root, task)
            bwa_log = directory / "logs/bwa.stderr.log"
            if not (directory / "result.json").exists() and bwa_log.is_file():
                counts = re.findall(rb"mem_process_seqs\] Processed (\d+) reads", bwa_log.read_bytes())
                print("Незавершённый запуск:", directory)
                if counts:
                    print("Обработано BWA:", sum(map(int, counts)), "из", cfg["sizes"][task["size"]])
        return
    root.mkdir(exist_ok=True, parents=True)
    with (root / ".lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.error("В этом каталоге уже идет запуск")
        if args.action == "prepare":
            if not sample_directory(cfg).exists():
                with TemporaryDirectory(dir=root) as tmp:
                    target = Path(tmp) / "samples"
                    target.mkdir()
                    prepare(cfg, target)
                    target.rename(root / "samples")
            inputs(cfg, sample_directory(cfg), cfg["sizes"])
            print("Проверены выборки:", sample_directory(cfg))
            return
        try:
            run(cfg, plan, selected)
        except BaseException as exc:
            log(root, f"STOP {type(exc).__name__} {exc}")
            raise


if __name__ == "__main__":
    main()
