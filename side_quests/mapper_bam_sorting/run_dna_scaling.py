#!/usr/bin/env python3
"""Вложенные выборки GRID-seq DNA, четыре этапа сравнения BWA-MEM k17 и samtools sort."""
import argparse
import ctypes
import fcntl
import hashlib
import json
import os
import re
import shlex
import shutil
import struct
import subprocess
import sys
from contextlib import ExitStack
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import yaml

from run_bwa_benchmark import GNU_TIME, measure, resource_snapshot, sha256_file, timed

HERE = Path(__file__).resolve().parent
ROUTES = ("pipe", "sam", "bam")
ENV = dict(os.environ, LC_ALL="C")
GIB = 1024 ** 3


def load_config(path=HERE / "scaling.yaml", datasets=HERE.parents[1] / "configs/datasets.yaml"):
    cfg = yaml.safe_load(Path(path).read_text())
    cfg["results_root"] = str(Path(cfg["results_root"]).expanduser().resolve())
    data = yaml.safe_load(Path(datasets).read_text())["ATA"][cfg["dataset"]]
    cfg["first_fastq"] = data["dna_fastq"]
    cfg["index"] = data["indices"]["bwa_mem"]
    cfg["run"] = data["pairing"]["dna_run"]
    cfg["sizes"] = {"1M": data["n_reads_input"], **cfg["additional_sizes"], "full": cfg["full_reads"]}
    sizes = list(cfg["sizes"].values())
    if sizes != sorted(set(sizes)) or sizes[0] <= 0 or cfg["threads"] < 1:
        raise ValueError("Проверьте число потоков и возрастание размеров подвыборок")
    return cfg


def save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n")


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
    for key, item in samples.items():
        path = directory / item["path"]
        if path.stat().st_size != item["bytes"] or (key in verify and sha256_file(path) != item["sha256"]):
            raise ValueError(f"Изменен FASTQ: {path}")
        item["path"] = str(path)
    return samples


def plan(cfg, stage, route=None, memory=None, compression=None, size=None, probe=False):
    """Возвращает ключи запусков. Номер этапа не входит в ключ повторного использования."""
    if stage == 1:
        tasks = list(product(cfg["stage_1_sizes"], ROUTES, ["256M"], ["default"]))
    elif stage == 2:
        if route not in ROUTES:
            raise ValueError("Для этапа II выберите --route pipe, sam или bam")
        tasks = list(product(cfg["stage_2_sizes"], [route], cfg["sort_memory"], cfg["compression"]))
        if probe:
            tasks.append(("1M", route, "256M", "0"))
    elif stage in (3, 4):
        if memory not in cfg["sort_memory"] or compression not in cfg["compression"]:
            raise ValueError("Выберите проверенные --memory и --compression (default или 1)")
        if route not in ROUTES or (stage == 3 and route == "pipe"):
            raise ValueError("Для III выберите --route sam или bam, для IV — pipe, sam или bam")
        if stage == 3:
            tasks = [("full", r, memory, compression) for r in ("pipe", route)]
        else:
            tasks = [(s, route, memory, compression) for s in cfg["sizes"]]
    else:
        raise ValueError(stage)
    if size:
        tasks = [task for task in tasks if task[0] == size]
    if not tasks:
        raise ValueError("Такого размера нет в выбранном этапе")
    return tasks


def command_for(cfg, fastq_path, samtools, route, memory, compression):
    threads = str(cfg["threads"])
    mapper = timed("bwa", [cfg["bwa"], "mem", "-t", threads, *map(str, cfg["bwa_args"]),
                           cfg["index"], str(fastq_path)])
    extra = [] if compression == "default" else ["-l", compression]
    source = "-" if route == "pipe" else f"intermediate.{route}"
    sort = timed("sort", [samtools, "sort", "-n", "-@", threads, "-m", memory, *extra,
                          "-T", "./sort_tmp", "-o", "sorted.bam", source])
    if route == "pipe":
        return mapper + " | " + sort
    if route == "bam":
        mapper += " | " + timed("view", [samtools, "view", "-hb", "-"])
    return mapper + " > " + source + "\n" + sort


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


def validate(directory):
    spec = json.loads((directory / "manifest.json").read_text())
    samtools = spec["samtools"]
    bam = directory / "sorted.bam"
    subprocess.run([samtools, "quickcheck", "-v", bam], check=True)
    header = subprocess.check_output([samtools, "view", "-H", bam])
    if not any(b"SO:queryname" in line.split(b"\t") for line in header.splitlines() if line.startswith(b"@HD\t")):
        raise ValueError("Нет SO:queryname")
    with subprocess.Popen([samtools, "view", bam], stdout=subprocess.PIPE, bufsize=1024 ** 2) as proc:
        signature = record_signature(proc.stdout, spec["sample"])
        if proc.wait():
            raise RuntimeError("Ошибка чтения BAM")
    save(directory / "validation.json", dict(**signature, bam_sha256=sha256_file(bam)))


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
    cpu = float(fields["User time (seconds)"]) + float(fields["System time (seconds)"])
    return real, cpu, int(fields["Maximum resident set size (kbytes)"]) * 1024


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


def mapping_parameters(cfg):
    return {key: cfg[key] for key in ("bwa", "bwa_args", "index", "threads")}


def setup(cfg, root):
    """Одна версия программ и индекса на всю серию. Хеширование вне таймера."""
    for name in (cfg["bwa"], "samtools", "ps", GNU_TIME):
        if not shutil.which(name):
            raise FileNotFoundError(name)
    samtools = str(Path(shutil.which("samtools")).absolute())
    version = subprocess.run([cfg["bwa"]], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             env=ENV, text=True).stdout.strip()
    index = [Path(cfg["index"] + ext) for ext in (".amb", ".ann", ".bwt", ".pac", ".sa")]
    info = dict(parameters=mapping_parameters(cfg), bwa_version=version,
                samtools=samtools, samtools_version=subprocess.check_output(
                    [samtools, "--version"], text=True, errors="replace", env=ENV),
                index={str(f): sha256_file(f) for f in index},
                scripts={p.name: sha256_file(p) for p in [Path(__file__), HERE / "run_bwa_benchmark.py"]},
                binaries={path: sha256_file(Path(path)) for path in [cfg["bwa"], samtools]},
                samples_sha256=sha256_file(root / "samples/manifest.json"))
    path = root / "setup.json"
    if path.exists():
        if json.loads(path.read_text()) != info:
            raise ValueError(f"Код, выборки, параметры, индекс или программы изменены. См. {path}")
    else:
        save(path, info)
    return samtools, sha256_file(path)


def run_path(root, task):
    size, route, memory, level = task
    return root / "runs" / size / f"{route}_m{memory}_l{level}"


def run_measurement(directory, spec):
    save(directory / "manifest.json", spec)
    save(directory / "host_resources.json", resource_snapshot(directory))
    fd = watch_creations(directory)
    try:
        resources = measure(spec["command"], directory, ENV, track_sort=True)
        created = count_creations(fd)
    finally:
        if fd is not None:
            os.close(fd)
    if created is not None and created < resources["tmp_files_observed"]:
        created = None
    real, cpu, _ = read_time(directory / "total.time.txt")
    _, _, bwa_peak = read_time(directory / "bwa.time.txt")
    sort_s, _, sort_peak = read_time(directory / "sort.time.txt")
    if spec["route"] == "bam":
        read_time(directory / "view.time.txt")

    # Валидация запускается отдельной группой процессов и измеряется отдельно.
    checks = directory / "check"
    checks.mkdir()
    validation_cmd = shlex.join([sys.executable, str(Path(__file__).resolve()), "validate", str(directory)])
    checked = measure(validation_cmd, checks, ENV, mapper_label="check")
    check_s, check_cpu, check_peak = read_time(checks / "total.time.txt")
    v = json.loads((directory / "validation.json").read_text())
    sample = spec["sample"]
    bam_bytes = (directory / "sorted.bam").stat().st_size
    return dict(**v, size=spec["size"], route=spec["route"], memory=spec["memory"],
                compression=spec["compression"], fastq_gib=sample["bytes"] / GIB,
                real_s=real, cpu_s=cpu, sort_s=sort_s, peak_rss_gib=resources["sampled_peak_sum_rss_kib"] / 1024**2,
                bwa_rss_gib=bwa_peak / GIB, sort_rss_gib=sort_peak / GIB,
                peak_files_gib=resources["sampled_peak_directory_bytes"] / GIB,
                bam_gib=bam_bytes / GIB, tmp_created=created, tmp_observed=resources["tmp_files_observed"],
                peak_tmp_gib=resources["peak_tmp_bytes"] / GIB, merge_s_approx=resources["merge_s_approx"],
                records_per_read=v["records"] / v["read_ids"], validation_s=check_s,
                validation_cpu_s=check_cpu, validation_rss_gib=checked["sampled_peak_sum_rss_kib"] / 1024**2,
                validation_max_rss_gib=check_peak / GIB)


def signature(row):
    return {key: row[key] for key in ("records", "read_ids", "records_sha256")}


def check_cached(directory, spec):
    if not (directory / "result.json").is_file():
        raise RuntimeError(f"Незавершенный запуск {directory}. Проверьте журналы, сохраните каталог отдельно.")
    saved = json.loads((directory / "manifest.json").read_text())
    if saved != spec:
        raise ValueError(f"Не совпадает manifest.json в {directory}")
    row = json.loads((directory / "result.json").read_text())
    keys = ("size", "route", "memory", "compression")
    if row["status"] != "PASS" or any(row[key] != spec[key] for key in keys):
        raise ValueError(f"Несовместимый результат в {directory}")
    if sha256_file(directory / "sorted.bam") != row["bam_sha256"]:
        raise ValueError(f"BAM изменился в {directory}")
    for name, digest in row["logs"].items():
        if sha256_file(directory / name) != digest:
            raise ValueError(f"Изменен журнал {directory / name}")
    return row


def run_tasks(cfg, tasks, root):
    if not (root / "samples/manifest.json").is_file():
        raise FileNotFoundError("Сначала подготовьте подвыборки в разделе 2 или командой prepare --run")
    samples = inputs(cfg, root / "samples", {task[0] for task in tasks})
    samtools, setup_hash = setup(cfg, root)
    for task in tasks:
        size, route, memory, compression = task
        sample = samples[size]
        command = command_for(cfg, sample["path"], samtools, route, memory, compression)
        spec = dict(size=size, sample=sample, setup_sha256=setup_hash, samtools=samtools, command=command,
                    route=route, memory=memory, compression=compression)
        directory = run_path(root, task)
        reference = directory.parent / "reference.json"
        if directory.exists():
            row = check_cached(directory, spec)
            state = "REUSE"
        else:
            directory.mkdir(parents=True)
            print("RUN", *task, "Свободно, ГиБ:", round(shutil.disk_usage(directory).free / GIB, 1), flush=True)
            row = run_measurement(directory, spec)
            row["logs"] = {str(p.relative_to(directory)): sha256_file(p) for p in directory.rglob("*")
                           if p.is_file() and p.suffix in (".tsv", ".json", ".sh", ".txt", ".log")}
            row["status"] = "PASS"
            state = "PASS"

        if reference.exists():
            if json.loads(reference.read_text()) != signature(row):
                raise ValueError(f"Состав BAM отличается от контроля {reference}. Проверьте {directory}")
        elif state == "PASS" and not list(directory.parent.glob("*/result.json")):
            save(reference, signature(row))
        else:
            raise ValueError(f"Отсутствует исходный контроль {reference}")
        if state == "PASS":
            save(directory / "result.json", row)
        print(state, *task, "Real, с:", row["real_s"], "записей:", row["records"], flush=True)


def results(cfg, tasks=None):
    """Быстрое чтение сохраненных измерений, без запуска утилит и хеширования BAM."""
    root = Path(cfg["results_root"])
    if not (root / "runs").exists():
        return []
    setup_file = root / "setup.json"
    setup_hash = sha256_file(setup_file)
    info = json.loads(setup_file.read_text())
    manifest = root / "samples/manifest.json"
    if (info["parameters"] != mapping_parameters(cfg)
            or json.loads(manifest.read_text())["spec"] != sample_spec(cfg)
            or sha256_file(manifest) != info["samples_sha256"]):
        raise ValueError("Настройки отличаются от сохраненной серии. Проверьте results_root.")
    if tasks is None:
        directories = [d for size in cfg["sizes"] for d in sorted((root / "runs" / size).glob("*"))
                       if d.is_dir()]
    else:
        directories = [run_path(root, task) for task in tasks]
    rows = []
    for directory in directories:
        if not directory.exists():
            continue
        if not (directory / "result.json").is_file():
            raise RuntimeError(f"Нет успешного результата: {directory}. Проверьте журналы.")
        row = json.loads((directory / "result.json").read_text())
        ref = json.loads((directory.parent / "reference.json").read_text())
        spec = json.loads((directory / "manifest.json").read_text())
        task = tuple(row[k] for k in ("size", "route", "memory", "compression"))
        if (run_path(root, task) != directory or row["read_ids"] != cfg["sizes"][row["size"]]
                or spec["setup_sha256"] != setup_hash):
            raise ValueError(f"Несовместимые результаты в {directory}")
        if row["status"] != "PASS" or signature(row) != ref:
            raise ValueError(f"Ошибка проверки эквивалентности {directory}")
        rows.append({key: val for key, val in row.items() if key != "logs"})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "1", "2", "3", "4", "validate"))
    parser.add_argument("directory", nargs="?", type=Path, help="Каталог для отдельной проверки BAM")
    parser.add_argument("--config", type=Path, default=HERE / "scaling.yaml")
    parser.add_argument("--datasets", type=Path, default=HERE.parents[1] / "configs/datasets.yaml")
    parser.add_argument("--route", choices=ROUTES)
    parser.add_argument("--memory")
    parser.add_argument("--compression")
    parser.add_argument("--size", help="Только один размер из плана этапа, например 1M")
    parser.add_argument("--probe", action="store_true", help="Дополнительный тест -l 0 на 1M в этапе II")
    parser.add_argument("--run", action="store_true", help="Без этого ключа выводится только план")
    args = parser.parse_args()
    if args.action == "validate":
        if not args.directory:
            parser.error("Укажите каталог запуска")
        validate(args.directory)
        return
    cfg = load_config(args.config, args.datasets)
    root = Path(cfg["results_root"]).resolve()
    samples = root / "samples"
    if args.action == "prepare":
        print("Выборки:", cfg["sizes"], "\nКаталог:", samples)
    else:
        tasks = plan(cfg, int(args.action), args.route, args.memory, args.compression, args.size, args.probe)
        for task in tasks:
            done = (run_path(root, task) / "result.json").is_file()
            print("CHECK" if done else "PLAN", *task)
    if not args.run:
        return
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if args.action == "prepare":
            if samples.exists():
                inputs(cfg, samples, cfg["sizes"])
                print("REUSE", samples)
            else:
                with TemporaryDirectory(dir=root) as temp:
                    stage = Path(temp) / "samples"
                    stage.mkdir()
                    prepare(cfg, stage)
                    stage.rename(samples)
                print("PASS", samples)
        else:
            run_tasks(cfg, tasks, root)


if __name__ == "__main__":
    main()
