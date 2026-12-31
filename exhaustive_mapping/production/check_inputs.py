#!/usr/bin/env python3
"""Audit paired ATA input FASTQs and reference before whole-genome mapping."""
import argparse
import gzip
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

import yaml

ALPHABET = frozenset("ACGTN")
OTHER_BASES = re.compile(r"[^ACGTN]")


def open_text(path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def pair_id(rid, policy, arm):
    """Preserve exact IDs by default; normalize only explicitly configured runs."""
    mode = policy.get("mode", "exact")
    if mode == "exact":
        return rid
    if mode != "sra_spot_suffix":
        raise ValueError(f"Unsupported pairing mode: {mode}")
    run = policy.get(f"{arm}_run")
    if not isinstance(run, str) or not re.fullmatch(r"(?:SRR|ERR|DRR)[0-9]+", run):
        raise ValueError(f"Invalid configured {arm} run accession")
    match = re.fullmatch(re.escape(run) + r"\.([1-9][0-9]*)", rid)
    if not match:
        raise ValueError(f"Expected {run}.<positive spot number>, found {rid}")
    return match.group(1)


def fastq_stats(path, min_length, max_length, policy, arm):
    ids, pair_ids, sequences = set(), set(), set()
    lengths, n_counts, other = Counter(), Counter(), Counter()
    order, pair_order = hashlib.sha256(), hashlib.sha256()
    records = duplicates = pair_duplicates = outside = invalid_pair_ids = 0
    invalid_pair_examples = []
    example_ids = []
    with open_text(path) as f:
        while True:
            header = f.readline()
            if not header:
                break
            fields = header[1:].split()
            seq = f.readline().rstrip("\r\n").upper()
            plus = f.readline()
            quality = f.readline().rstrip("\r\n")
            records += 1
            if not header.startswith("@") or not fields or not plus.startswith("+") or not seq or len(seq) != len(quality):
                raise ValueError(f"{path}: malformed FASTQ record {records}")
            rid = fields[0]
            if records <= 5:
                example_ids.append(rid)
            order.update((rid + "\n").encode())
            duplicates += rid in ids
            ids.add(rid)
            try:
                pid = pair_id(rid, policy, arm)
            except ValueError as exc:
                invalid_pair_ids += 1
                if len(invalid_pair_examples) < 5:
                    invalid_pair_examples.append(str(exc))
            else:
                pair_duplicates += pid in pair_ids
                pair_ids.add(pid)
                pair_order.update((pid + "\n").encode())
            sequences.add(seq)
            lengths[len(seq)] += 1
            n_counts[seq.count("N")] += 1
            outside += not min_length <= len(seq) <= max_length
            if not set(seq) <= ALPHABET:
                other.update(b for b in seq if b not in ALPHABET)
    return {
        "path": str(path), "records": records, "distinct_ids": len(ids),
        "duplicate_id_records": duplicates, "example_ids": example_ids,
        "ordered_ids_sha256": order.hexdigest(),
        "distinct_pair_ids": len(pair_ids),
        "duplicate_pair_id_records": pair_duplicates,
        "invalid_pair_id_records": invalid_pair_ids,
        "invalid_pair_id_examples": invalid_pair_examples,
        "ordered_pair_ids_sha256": pair_order.hexdigest(),
        "distinct_sequences": len(sequences),
        "length_counts": dict(sorted(lengths.items())),
        "distinct_sequences_by_length": dict(sorted(Counter(map(len, sequences)).items())),
        "n_count_distribution": dict(sorted(n_counts.items())),
        "reads_with_n": records - n_counts[0],
        "reads_outside_validated_lengths": outside,
        "other_bases": dict(other),
    }, pair_ids


def reference_stats(path):
    contigs, other = {}, Counter()
    name = None
    n_total = 0
    with open_text(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                fields = line[1:].split()
                if not fields or fields[0] in contigs:
                    raise ValueError(f"{path}: empty or duplicate FASTA ID")
                name = fields[0]
                contigs[name] = 0
            else:
                if name is None:
                    raise ValueError(f"{path}: sequence before FASTA header")
                seq = line.upper()
                contigs[name] += len(seq)
                n_total += seq.count("N")
                if OTHER_BASES.search(seq):
                    other.update(b for b in seq if b not in ALPHABET)
    if not contigs or not all(contigs.values()):
        raise ValueError(f"{path}: no contigs or empty contig")
    return {
        "path": str(path), "contig_lengths": contigs,
        "total_bases": sum(contigs.values()),
        "max_contig_length": max(contigs.values()),
        "n_bases": n_total, "other_bases": dict(other),
    }


def audit(dataset, settings):
    mapping = settings["mapping"]
    low, high = mapping["min_length"], mapping["max_length"]
    expected = dataset["n_reads_input"]
    if not isinstance(expected, int) or expected <= 0:
        raise ValueError("n_reads_input must be a positive integer")
    paths = {key: Path(dataset[key]) for key in ("genome", "gtf", "rna_fastq", "dna_fastq")}
    for key in ("genome", "rna_fastq", "dna_fastq"):
        if not paths[key].is_file():
            raise FileNotFoundError(paths[key])
    policy = dataset.get("pairing", {"mode": "exact"})
    # Reject unknown modes or invalid run accessions before scanning input.
    if policy.get("mode", "exact") not in ("exact", "sra_spot_suffix"):
        raise ValueError("Unsupported pairing mode")
    if policy.get("mode") == "sra_spot_suffix":
        for arm in ("rna", "dna"):
            run = policy.get(f"{arm}_run")
            if not isinstance(run, str) or not re.fullmatch(r"(?:SRR|ERR|DRR)[0-9]+", run):
                raise ValueError(f"Invalid configured {arm} run accession")
    rna, rna_ids = fastq_stats(paths["rna_fastq"], low, high, policy, "rna")
    dna, dna_ids = fastq_stats(paths["dna_fastq"], low, high, policy, "dna")
    rna_only, dna_only = rna_ids - dna_ids, dna_ids - rna_ids
    same_order = (rna["ordered_pair_ids_sha256"] == dna["ordered_pair_ids_sha256"]
                  and not rna["invalid_pair_id_records"] and not dna["invalid_pair_id_records"])
    ref = reference_stats(paths["genome"])
    blockers, warnings = [], []
    for arm, stats in (("rna", rna), ("dna", dna)):
        if stats["records"] != expected:
            blockers.append(f"{arm}: expected {expected}, found {stats['records']} records")
        if stats["duplicate_id_records"]:
            blockers.append(f"{arm}: duplicate read IDs")
        if stats["invalid_pair_id_records"]:
            blockers.append(f"{arm}: read IDs do not match configured pairing rule")
        if stats["duplicate_pair_id_records"]:
            blockers.append(f"{arm}: duplicate normalized pair IDs")
        if stats["other_bases"]:
            blockers.append(f"{arm}: bases outside ACGTN")
        if stats["reads_outside_validated_lengths"]:
            warnings.append(f"{arm}: reads outside validated length range; explicit policy required before sampling")
    if rna_only or dna_only:
        blockers.append("RNA/DNA normalized pair ID sets differ; establish a verified pairing rule before sampling")
    elif not same_order:
        warnings.append("RNA/DNA normalized ID order differs; pair by normalized ID, not record number")
    if ref["other_bases"]:
        blockers.append("Reference contains bases outside ACGTN")
    if not paths["gtf"].is_file():
        warnings.append("GTF missing; required for later splice-aware comparison")
    return {
        "status": "BLOCKED" if blockers else "PASS_WITH_WARNINGS" if warnings else "PASS",
        "expected_records_per_arm": expected,
        "validated_length_range": [low, high],
        "rna": rna, "dna": dna,
        "pairing": {
            "shared_ids": len(rna_ids & dna_ids),
            "rna_only_ids": len(rna_only), "dna_only_ids": len(dna_only),
            "same_id_order": same_order,
            "rna_only_examples": sorted(rna_only)[:5],
            "dna_only_examples": sorted(dna_only)[:5],
            "id_policy": policy,
            "raw_id_order_matches": rna["ordered_ids_sha256"] == dna["ordered_ids_sha256"],
        },
        "reference": ref,
        "gtf": {"path": str(paths["gtf"]), "exists": paths["gtf"].is_file()},
        "blockers": blockers, "warnings": warnings,
    }


def preparation_issues(report, expected_contigs):
    """Check assumptions of prepare_reads.py without changing the general audit."""
    issues = list(report["blockers"])
    if not report["pairing"]["same_id_order"]:
        issues.append("Порядок номеров пар не совпадает. Проверьте соответствие до отбора.")
    if any(report[arm]["reads_outside_validated_lengths"] for arm in ("rna", "dna")):
        issues.append("Есть риды вне проверенного диапазона длин.")
    actual = set(report["reference"]["contig_lengths"])
    expected = set(expected_contigs)
    if actual != expected:
        issues.append(f"Отсутствуют хромосомы {sorted(expected - actual)}, "
                      f"лишние хромосомы {sorted(actual - expected)}.")
    return issues


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--datasets", type=Path, required=True)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--out", type=Path, required=True, help="New JSON report")
    a = p.parse_args()
    if a.out.exists():
        p.error(f"Output already exists: {a.out}")
    with a.datasets.open() as f:
        datasets = yaml.safe_load(f)
    with a.config.open() as f:
        settings = yaml.safe_load(f)
    result = audit(datasets["ATA"][a.dataset], settings)
    result["dataset"] = a.dataset
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("x") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    print(f"{result['status']}: {a.out}")
    for message in result["blockers"] + result["warnings"]:
        print(message)
    return 1 if result["blockers"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
