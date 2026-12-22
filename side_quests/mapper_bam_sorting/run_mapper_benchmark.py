#!/usr/bin/env python3
"""Раздел 10. Три схемы сортировки для HISAT2, Bowtie2 и STAR на DNA и RNA."""
import argparse
import hashlib
import json
import os
import shlex
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import yaml

from run_bwa_benchmark import (measure, resource_snapshot, sample_fastq, sha256_file,
                               timed, validate_bam)


HERE = Path(__file__).resolve().parent
SCHEMES = {"legacy": (0, "768M"), "direct_0": (0, "256M"), "direct_4": (4, "256M")}
PARTS = ("dna", "rna")
MAPPERS = ("hisat2", "bowtie2", "star")


def save(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n")


def chromosome_hashes(stream):
    # hisat2-inspect выводит не-ACGT основания как N. Описания и переносы
    # строк не участвуют в сравнении. Для сопоставления допускаем 1 и chr1.
    table = bytes(b if b in b"ACGT" else ord("N") for b in range(256))
    result = {}
    name = None
    for line in stream:
        if line.startswith(b">"):
            if name is not None:
                result[name] = (length, digest.hexdigest())
            name = line[1:].split()[0].decode().removeprefix("chr")
            if not name or name in result:
                raise ValueError(f"Пустое или повторное имя хромосомы: {name}")
            digest = hashlib.sha256()
            length = 0
        elif line.strip():
            if name is None:
                raise ValueError("Не найден заголовок FASTA")
            seq = line.strip().upper().translate(table)
            length += len(seq)
            digest.update(seq)
    if name is not None:
        result[name] = (length, digest.hexdigest())
    if not result or any(length == 0 for length, _ in result.values()):
        raise ValueError("Пустой FASTA или хромосома")
    return result


def check_reference(genome, hisat, versions, env):
    inspect = Path(hisat["executable"]).with_name("hisat2-inspect")
    summary = subprocess.check_output([inspect, "-s", hisat["index"]], text=True, env=env)
    version = next((line.split()[-1] for line in summary.splitlines() if line.startswith("Index version")), None)
    if not version or version not in versions["hisat2"].splitlines()[0].split():
        raise ValueError(f"Проверьте версию индекса HISAT2 ({version}) и картировщика ({versions['hisat2'].splitlines()[0]})")
    versions["hisat2_index"] = version
    print("Версия индекса HISAT2", version, flush=True)
    print("Сверяю хромосомы FASTA и индекса HISAT2 до замеров...", flush=True)
    with genome.open("rb") as stream:
        expected = chromosome_hashes(stream)
    with subprocess.Popen([inspect, "-a", "4096", hisat["index"]],
                          stdout=subprocess.PIPE, env=env) as proc:
        actual = chromosome_hashes(proc.stdout)
        if proc.wait():
            raise RuntimeError("Ошибка hisat2-inspect")
    if actual != expected:
        extra = sorted(actual.keys() - expected.keys())
        missing = sorted(expected.keys() - actual.keys())
        changed = sorted(k for k in actual.keys() & expected.keys() if actual[k] != expected[k])
        raise ValueError(f"Индекс HISAT2 отличается от FASTA. Лишних хромосом: {len(extra)} "
                         f"(первые 10: {extra[:10]}), отсутствуют: {missing}, изменены: {changed}")
    print(f"Совпали все хромосомы ({len(expected)}).", flush=True)
    return {name: {"length": n, "sha256": h} for name, (n, h) in expected.items()}


def index_files(mapper, index):
    if mapper == "hisat2":
        return [Path(f"{index}.{i}.ht2") for i in range(1, 9)]
    if mapper == "bowtie2":
        return [Path(f"{index}.{suffix}.bt2") for suffix in ("1", "2", "3", "4", "rev.1", "rev.2")]
    root = Path(index)
    for name in ("Genome", "SA", "SAindex", "genomeParameters.txt", "chrNameLength.txt"):
        if not (root / name).is_file():
            raise FileNotFoundError(root / name)
    return sorted(p for p in root.iterdir() if p.is_file() and p.name != "Log.out")


def build_command(mapper, settings, part, reads, samtools, scheme):
    params = shlex.split(settings["common"]) + shlex.split(settings[part])
    program, index = settings["executable"], settings["index"]
    threads, memory = SCHEMES[scheme]
    legacy = scheme == "legacy"
    source = "-"
    if mapper == "star":
        args = [program, "--genomeDir", index, "--readFilesIn", str(reads),
                "--runThreadN", "4", "--outFileNamePrefix", "./", *params]
        if legacy:
            source = "Aligned.out.bam"
        else:
            args += ["--outStd", "BAM_Unsorted"]
    else:
        args = [program, "-x", index, "-U", str(reads), "-p", "4", *params]
        if mapper == "hisat2":
            args += ["--summary-file", "hisat2_summary.txt"]

    mapping = timed("mapper", args)
    sorting = timed("sort", [samtools, "sort", "-n", "-@", str(threads), "-m", memory,
                             "-T", "./sort_tmp", "-o", "sorted.bam", source])
    if legacy and mapper == "star":
        return mapping + "\n" + sorting
    if legacy:
        mapping += " | " + timed("view", [samtools, "view", "-hb", "-"])
    return mapping + " | " + sorting


def run_scheme(directory, command, names, samtools, env):
    result_file = directory / "result.json"
    bam = directory / "sorted.bam"
    logs = ["resources.tsv", "total.time.txt", "mapper.time.txt", "sort.time.txt"]
    if "view.time.txt" in command:
        logs.append("view.time.txt")
    if directory.exists():
        if not result_file.is_file():
            raise RuntimeError(f"Незавершенный запуск в {directory}. Сохраните его отдельно перед повтором.")
        previous = json.loads(result_file.read_text())
        if ((directory / "command.sh").read_text() != command + "\n"
                or previous["returncode"] != 0 or previous["bam_sha256"] != sha256_file(bam)):
            raise ValueError(f"Изменена команда или BAM в {directory}")
        for log in logs:
            if previous["log_sha256"][log] != sha256_file(directory / log):
                raise ValueError(f"Изменен журнал {directory / log}")
        print("Повторно использую проверенный BAM", flush=True)
        return previous

    directory.mkdir(parents=True)
    local_env = dict(env, TMPDIR=str(directory))
    resources = measure(command, directory, local_env, mapper_label="mapper")
    validation = validate_bam(directory, samtools, names, local_env)
    result = {**resources, **validation, "bam_sha256": sha256_file(bam),
              "log_sha256": {log: sha256_file(directory / log) for log in logs}}
    save(result_file, result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--reads", type=int, help="Первые N ридов каждой части, по умолчанию весь FASTQ")
    args = parser.parse_args()
    dataset = yaml.safe_load((HERE.parents[1] / "configs/datasets.yaml").read_text())["ATA"]["GRID-seq_Sus_scrofa"]
    config = yaml.safe_load((HERE / "mappers.yaml").read_text())
    full = dataset["n_reads_input"]
    n = full if args.reads is None else args.reads
    if not 0 < n <= full:
        parser.error(f"Число ридов должно быть от 1 до {full}")
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, LC_ALL="C")
    for program in ("samtools", "ps", "sort", "/usr/bin/time"):
        if not shutil.which(program):
            raise FileNotFoundError(program)
    samtools = str(Path(shutil.which("samtools")).absolute())
    versions = {}
    files = {}
    for name in MAPPERS:
        program = config[name]["executable"]
        files[name] = index_files(name, config[name]["index"])
        for path in files[name]:
            if not path.is_file() or path.stat().st_size == 0:
                raise FileNotFoundError(f"Нет файла индекса или он пуст: {path}")
        versions[name] = subprocess.check_output([program, "--version"], env=env, text=True).strip()
        print(name, versions[name].splitlines()[0], flush=True)
    versions["samtools"] = subprocess.check_output([samtools, "--version"], env=env, text=True).strip()
    genome = Path(dataset["genome"])
    reference = check_reference(genome, config["hisat2"], versions, env)
    print("Вычисляю SHA-256 индексов и готовлю FASTQ...", flush=True)
    manifest = {"n_reads": n, "full_input": n == full, "mappers": config, "versions": versions,
                "genome": str(genome), "chromosomes": reference, "inputs": {},
                "index_sha256": {str(p): sha256_file(p) for paths in files.values() for p in paths}}
    names = {}
    manifest_path = out / "manifest.json"
    # Подготовка и повторная проверка входов не входят в Real time.
    with TemporaryDirectory(dir=out) as tmp:
        for part in PARTS:
            source = Path(dataset[part + "_fastq"])
            sample = Path(tmp) / f"{part}.fastq"
            names[part], digest = sample_fastq(source, sample, n, n == full)
            manifest["inputs"][part] = {"path": str(source), "sha256": digest}
        if manifest_path.exists():
            if json.loads(manifest_path.read_text()) != manifest:
                raise ValueError("Изменились входы, версии или параметры. Укажите новый каталог.")
            for part in PARTS:
                if sha256_file(out / f"{part}.fastq") != manifest["inputs"][part]["sha256"]:
                    raise ValueError(f"Изменена копия {part}.fastq")
        else:
            if any(p != Path(tmp) for p in out.iterdir()):
                raise ValueError(f"Каталог без manifest.json не пуст: {out}")
            for sample in Path(tmp).iterdir():
                sample.rename(out / sample.name)
            save(manifest_path, manifest)
            save(out / "host_resources.json", resource_snapshot(out))

    runs = []
    for mapper in MAPPERS:
        for part in PARTS:
            group = out / f"{mapper}_{part}"
            control = None
            print(mapper, part, "свободно ГиБ", round(shutil.disk_usage(out).free / 1024**3, 1), flush=True)
            for scheme in SCHEMES:
                print(f"[{len(runs) + 1}/18] {mapper} {part} {scheme}", flush=True)
                command = build_command(mapper, config[mapper], part, out / f"{part}.fastq", samtools, scheme)
                run = run_scheme(group / scheme, command, names[part], samtools, env)
                if control is None:
                    control = run
                if run["read_ids"] != n or any(run[k] != control[k] for k in ("records", "records_sha256")):
                    raise ValueError(f"Содержимое BAM отличается от контроля: {group / scheme}")
                runs.append({"mapper": mapper, "part": part, "scheme": scheme, **run})
            print("PASS", mapper, part, flush=True)

    summary = {"status": "PASS", "manifest_sha256": sha256_file(manifest_path), "runs": runs}
    if (out / "summary.json").exists():
        if json.loads((out / "summary.json").read_text()) != summary:
            raise ValueError("Сводка отличается от ранее сохраненной")
    else:
        save(out / "summary.json", summary)
    print("PASS", out, flush=True)


if __name__ == "__main__":
    main()
