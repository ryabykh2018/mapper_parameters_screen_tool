#!/usr/bin/env python3
"""Prepare paired pilot or full-input reads, collapsed separately by arm and length."""
import argparse
import csv
import hashlib
import json
import random
from collections import Counter, defaultdict
from itertools import zip_longest
from pathlib import Path

import yaml
from check_inputs import ALPHABET, open_text, pair_id


def records(path):
    with open_text(path) as f:
        while True:
            header = f.readline()
            if not header:
                return
            fields = header[1:].split()
            seq = f.readline().rstrip("\r\n").upper()
            plus = f.readline()
            quality = f.readline().rstrip("\r\n")
            if not header.startswith("@") or not fields or not plus.startswith("+") or not seq or len(seq) != len(quality):
                raise ValueError(f"Malformed FASTQ in {path}: {header.rstrip()}")
            yield fields[0], seq


def prepare(dataset, mapping, seed, requested, out):
    expected = dataset["n_reads_input"]
    if not isinstance(requested, int) or requested <= 0 or expected <= 0:
        raise ValueError("Positive sample sizes required")
    actual = min(requested, expected)
    selected = set(random.Random(seed).sample(range(expected), actual))
    policy = dataset.get("pairing", {"mode": "exact"})
    low, high = mapping["min_length"], mapping["max_length"]
    # Retain original IDs in the link table, never collapse contacts.
    groups = {"rna": defaultdict(dict), "dna": defaultdict(dict)}
    links = []
    seen = set()
    digest = hashlib.sha256()
    n = 0
    for i, (rna, dna) in enumerate(zip_longest(records(Path(dataset["rna_fastq"])),
                                               records(Path(dataset["dna_fastq"])))):
        if rna is None or dna is None:
            raise ValueError("Unequal FASTQ record counts")
        n += 1
        rid = pair_id(rna[0], policy, "rna")
        did = pair_id(dna[0], policy, "dna")
        if rid != did or rid in seen:
            raise ValueError(f"Nonmatching or duplicate pair ID at record {n}")
        seen.add(rid)
        for _, seq in (rna, dna):
            if not low <= len(seq) <= high or not set(seq) <= ALPHABET:
                raise ValueError(f"Unsupported length or alphabet at pair {rid}")
        if i not in selected:
            continue
        digest.update((rid + "\n").encode())
        ids = []
        for arm, (raw_id, seq) in (("rna", rna), ("dna", dna)):
            length = len(seq)
            seq_id = f"{arm}_L{length}_{len(groups[arm][length])+1:09d}"
            seq_id = groups[arm][length].setdefault(seq, seq_id)
            ids.append((raw_id, seq_id))
        links.append((rid, ids[0][0], ids[1][0], ids[0][1], ids[1][1]))
    if n != expected or len(links) != actual:
        raise ValueError(f"Expected {expected} pairs and {actual} selected; found {n} and {len(links)}")
    out.mkdir(parents=True, exist_ok=False)
    counts = {}
    for arm in ("rna", "dna"):
        counts[arm] = {}
        (out / arm).mkdir()
        for length, seqs in sorted(groups[arm].items()):
            counts[arm][length] = len(seqs)
            with (out / arm / f"L{length}.fastq").open("x") as f:
                for seq, seq_id in seqs.items():
                    # Ungapped RazerS does not use base qualities for scoring.
                    # Synthetic qualities are NOT original sequencing qualities.
                    f.write(f"@{seq_id}\n{seq}\n+\n{'I'*length}\n")
    with (out / "pair_links.tsv").open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(("pair_id", "rna_read_id", "dna_read_id", "rna_seq_id", "dna_seq_id"))
        w.writerows(links)
    result = {
        "expected_input_pairs": expected, "requested_pairs": requested,
        "actual_pairs": actual, "seed": seed, "selected_pair_ids_sha256": digest.hexdigest(),
        "unique_sequences_by_length": counts,
        "unique_sequences": {arm: sum(c.values()) for arm, c in counts.items()},
        "quality_policy": "synthetic uniform I; RazerS only; original FASTQs unchanged",
        "pairing_policy": policy,
    }
    with (out / "manifest.json").open("x") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--datasets", type=Path, required=True)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--size", type=int, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    with a.datasets.open() as f:
        dataset = yaml.safe_load(f)["ATA"][a.dataset]
    with a.config.open() as f:
        cfg = yaml.safe_load(f)
    if a.out.exists():
        p.error("Output directory already exists")
    if a.size not in cfg["sampling"]["sizes"]:
        p.error("Size not configured")
    print(json.dumps(prepare(dataset, cfg["mapping"], cfg["sampling"]["seed"], a.size, a.out), indent=2))


if __name__ == "__main__":
    main()
