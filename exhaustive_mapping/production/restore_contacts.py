#!/usr/bin/env python3
"""Restore read and contact classifications from completed adaptive mapping."""
import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter
from itertools import product, zip_longest
from pathlib import Path

import yaml
from prepare_reads import records
from check_inputs import pair_id
from run_adaptive import KS, read_completed_batch

ARMS = ("rna", "dna")
KINDS = ("all_hits", "best_hit")
STATES = ("Unmapped", "Unique", "Multi")
LINK_FIELDS = ("pair_id", "rna_read_id", "dna_read_id", "rna_seq_id", "dna_seq_id")
STATUS_KEYS = tuple(product(KINDS, KS))
STATUS_FIELDS = tuple(f"{kind}_k{k}" for kind, k in STATUS_KEYS)


def load_json(path):
    return json.loads(path.read_text())


def writer(f):
    return csv.writer(f, delimiter="\t", lineterminator="\n")


def compact(saved, rid):
    states = tuple(saved[k][rid][i][0] for i in range(2) for k in KS)
    final = saved[KS[-1]][rid]
    return states, final[2], final[1][1]


def load_classifications(source, mapping, summary):
    manifest = load_json(source / "manifest.json")
    meta = load_json(mapping / "manifest.json")
    if summary["status"] != "PASS" or any(summary.get(k) != v for k, v in meta.items()) or meta["input_manifest"] != manifest:
        raise ValueError("Run manifest/summary/input mismatch or non-PASS run")
    if manifest["actual_pairs"] != manifest["expected_input_pairs"]:
        raise ValueError("Expected a complete prepared input")
    groups = {(g["arm"], g["length"]): g for g in summary["groups"]}
    expected = {(arm, int(length)): n for arm in ARMS for length, n in
                manifest["unique_sequences_by_length"][arm].items()}
    if len(groups) != len(summary["groups"]) or set(groups) != set(expected):
        raise ValueError("Missing, extra or duplicate mapping groups")
    catalog = {}
    sequences = {}
    n_batches = 0
    for (arm, length), n in sorted(expected.items()):
        reads = dict(records(source / arm / f"L{length}.fastq"))
        group = groups[(arm, length)]
        if len(reads) != n or len(set(reads.values())) != n or group["n_sequences"] != n:
            raise ValueError(f"Group size mismatch: {arm} L{length}")
        if any(len(seq) != length or not set(seq) <= set("ACGTN") or not rid.startswith(f"{arm}_L{length}_")
               for rid, seq in reads.items()):
            raise ValueError(f"Unexpected prepared record: {arm} L{length}")
        group_dir = mapping / arm / f"L{length}"
        if load_json(group_dir / "group_summary.json") != group:
            raise ValueError(f"Group summary mismatch: {group_dir}")
        batch_size = meta["mapping"]["production_batch_size"]
        ids = list(reads)
        names = [f"batch_{i:04d}" for i in range(1, (n + batch_size - 1)//batch_size + 1)]
        if len(names) != group["n_batches"] or set(names) != {p.name for p in group_dir.glob("batch_*") if p.is_dir()}:
            raise ValueError(f"Unexpected batch directories: {group_dir}")
        totals = Counter()
        for i, name in enumerate(names):
            batch = {rid: reads[rid] for rid in ids[i*batch_size:(i+1)*batch_size]}
            result, saved = read_completed_batch(group_dir / name, batch, return_signatures=True)
            for k in KS:
                for kind in KINDS:
                    for state in STATES:
                        totals[k, kind, state] += result["stages"][k]["classification_counts"][kind][state]
            for rid, seq in batch.items():
                if rid in catalog:
                    raise ValueError(f"Duplicate sequence ID: {rid}")
                catalog[rid] = (arm, length, *compact(saved, rid))
                sequences[rid] = seq
            n_batches += 1
        for k, kind, state in product(KS, KINDS, STATES):
            if totals[k, kind, state] != group["stages"][str(k)]["classification_counts"][kind][state]:
                raise ValueError(f"Group classification totals differ: {group_dir}")
        print(f"Verified {arm} L{length}: {n} sequences", flush=True)
    if any(sum(v[0] == arm for v in catalog.values()) != manifest["unique_sequences"][arm] for arm in ARMS):
        raise ValueError("Arm totals differ from input manifest")
    return catalog, sequences, n_batches, manifest


def restore_pairs(source, dataset, manifest, catalog, sequences, out):
    multiplicity = Counter()
    patterns = Counter()
    seen = set()
    digest = hashlib.sha256()
    policy = manifest["pairing_policy"]
    if dataset.get("pairing", {"mode": "exact"}) != policy:
        raise ValueError("Dataset pairing policy differs")
    if dataset["n_reads_input"] != manifest["actual_pairs"]:
        raise ValueError("Configured pair count differs")
    with (source / "pair_links.tsv").open(newline="") as f, \
         gzip.open(out / "contacts.tsv.gz", "wt", newline="", compresslevel=1) as dest:
        reader = csv.DictReader(f, delimiter="\t")
        if tuple(reader.fieldnames or ()) != LINK_FIELDS:
            raise ValueError("Unexpected pair_links columns")
        w = writer(dest)
        w.writerow((*LINK_FIELDS, "rna_length", "dna_length", "rna_min_mm", "dna_min_mm",
                    *(f"{arm}_{field}" for arm in ARMS for field in STATUS_FIELDS)))
        # Full-input run: verify original read IDs, pairing and sequence assignment in original order.
        for link, rna, dna in zip_longest(reader, records(Path(dataset["rna_fastq"])),
                                           records(Path(dataset["dna_fastq"]))):
            if link is None or rna is None or dna is None or None in link or any(v is None for v in link.values()):
                raise ValueError("Missing/extra/malformed pair link or original read")
            pid = link["pair_id"]
            if pid in seen or not pid:
                raise ValueError(f"Duplicate/empty pair ID: {pid}")
            seen.add(pid)
            digest.update((pid + "\n").encode())
            entries = []
            for arm, raw in zip(ARMS, (rna, dna)):
                rid = link[f"{arm}_seq_id"]
                if raw[0] != link[f"{arm}_read_id"] or pair_id(raw[0], policy, arm) != pid:
                    raise ValueError(f"Original read/pair ID mismatch: {pid}")
                if rid not in catalog or catalog[rid][0] != arm or sequences[rid] != raw[1]:
                    raise ValueError(f"Sequence assignment mismatch: {pid}, {arm}")
                entries.append(catalog[rid])
                multiplicity[rid] += 1
            r, d = entries
            # Each original pair contributes once, even if its sequences repeat.
            patterns[r[2], d[2]] += 1
            w.writerow((*(link[key] for key in LINK_FIELDS), r[1], d[1], r[3], d[3], *r[2], *d[2]))
    if len(seen) != manifest["actual_pairs"] or digest.hexdigest() != manifest["selected_pair_ids_sha256"]:
        raise ValueError("Pair count or ordered ID digest differs")
    if set(multiplicity) != set(catalog):
        raise ValueError("Unreferenced or missing classified sequence")
    return multiplicity, patterns


def write_sequence_stats(catalog, multiplicity, out, n_pairs):
    stats, denominators = Counter(), Counter()
    with gzip.open(out / "sequences.tsv.gz", "wt", newline="", compresslevel=1) as f:
        w = writer(f)
        w.writerow(("seq_id", "arm", "length", "multiplicity", *STATUS_FIELDS, "min_mm",
                    "best_chr", "best_start", "best_end", "best_strand", "best_mm"))
        for rid, (arm, length, states, mm, hit) in catalog.items():
            m = multiplicity[rid]
            w.writerow((rid, arm, length, m, *states, mm, *(hit or ("",)*5)))
            for group in (length, "ALL"):
                for unit, weight in (("distinct_sequence", 1), ("original_read", m)):
                    denominators[arm, group, unit] += weight
                    for index, state in enumerate(states):
                        kind, k = STATUS_KEYS[index]
                        stats[arm, group, unit, kind, k, state] += weight
    if any(denominators[arm, "ALL", "original_read"] != n_pairs for arm in ARMS):
        raise ValueError("Weighted read totals do not equal original pair count")
    overall = []
    with (out / "arm_stats.tsv").open("w", newline="") as f:
        w = writer(f)
        w.writerow(("arm", "length", "unit", "definition", "k", "status", "count", "denominator", "percent"))
        for (arm, length, unit), n in sorted(denominators.items(), key=lambda x: (x[0][0], str(x[0][1]), x[0][2])):
            for kind, k, state in product(KINDS, KS, STATES):
                count = stats[arm, length, unit, kind, k, state]
                row = (arm, length, unit, kind, k, state, count, n, 100*count/n)
                w.writerow(row)
                if length == "ALL" and unit == "original_read":
                    overall.append(dict(zip(("arm","length","unit","definition","k","status","count","denominator","percent"),row)))
    return overall


def pair_counts(patterns, rkind, dkind, kr, kd):
    i = STATUS_KEYS.index((rkind, kr))
    j = STATUS_KEYS.index((dkind, kd))
    counts = Counter()
    for (r, d), n in patterns.items():
        counts[r[i], d[j]] += n
    return counts


def write_pair_stats(patterns, out, n_pairs):
    matrices = {}
    with (out / "contact_status_stats.tsv").open("w", newline="") as f, \
         (out / "contact_unique_matrix.tsv").open("w", newline="") as m:
        w, mw = writer(f), writer(m)
        w.writerow(("rna_definition","dna_definition","k_rna","k_dna","rna_status","dna_status","count","denominator","percent"))
        mw.writerow(("rna_definition","dna_definition","k_rna","k_dna","both_unique","denominator","percent"))
        for rkind, dkind in product(KINDS, repeat=2):
            rows = []
            for kr in KS:
                row = []
                for kd in KS:
                    counts = pair_counts(patterns, rkind, dkind, kr, kd)
                    if sum(counts.values()) != n_pairs:
                        raise ValueError("Pair status counts do not sum to input")
                    for rs, ds in product(STATES, repeat=2):
                        n = counts[rs, ds]
                        w.writerow((rkind, dkind, kr, kd, rs, ds, n, n_pairs, 100*n/n_pairs))
                    n = counts["Unique", "Unique"]
                    row.append(n)
                    mw.writerow((rkind, dkind, kr, kd, n, n_pairs, 100*n/n_pairs))
                rows.append(row)
            matrices[f"{rkind}__{dkind}"] = rows
    return matrices


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--datasets", type=Path, required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--mapping", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    dataset = yaml.safe_load(a.datasets.read_text())["ATA"][a.dataset]
    summary = load_json(a.mapping / "run_summary.json")
    if summary["dataset"] != a.dataset:
        p.error("Dataset mismatch")
    if a.out.exists():
        p.error("Output must be new")
    catalog, sequences, n_batches, manifest = load_classifications(a.input, a.mapping, summary)
    a.out.mkdir(parents=True)
    multiplicity, patterns = restore_pairs(a.input, dataset, manifest, catalog, sequences, a.out)
    del sequences
    n = manifest["actual_pairs"]
    arm_stats = write_sequence_stats(catalog, multiplicity, a.out, n)
    matrices = write_pair_stats(patterns, a.out, n)
    result = {"status":"PASS", "dataset":a.dataset, "n_pairs":n,
              "n_distinct_sequences":len(catalog), "n_original_reads":2*n,
              "verified_batches":n_batches, "thresholds":list(KS),
              "matrix_axes":{"rows":"k_rna","columns":"k_dna"},
              "reference_sha256":summary["reference_sha256"],
              "mapper_sha256":summary["mapper_sha256"],
              "mapping":summary["mapping"], "input_manifest":manifest,
              "original_read_stats":arm_stats, "both_unique_contact_counts":matrices}
    with (a.out / "summary.json").open("x") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    print(f"PASS: {a.out / 'summary.json'}", flush=True)


if __name__ == "__main__":
    main()
