#!/usr/bin/env python3
"""Adaptive ungapped RazerS classification, with bounded batches and pilot comparison."""
import argparse
import csv
import json
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import yaml
from run_pilot import dump, sha256, run_mapping, counts
from check_inputs import reference_stats
from check_cap import classify
from brute_force_mapping import fasta_records, fastq_records, unique_records
from compare_alignments import normalize_razers

KS = (0, 1, 2, 3)
UNMAPPED = (("Unmapped", None), ("Unmapped", None), None)
RANK = {"Unmapped": 0, "Unique": 1, "Multi": 2}


def advance(previous, current):
    """Combine independent threshold results; stopped reads inherit their signature."""
    expected = {rid for rid, s in previous.items() if s[0][0] != "Multi"}
    if set(current) != expected:
        raise ValueError("Unexpected active ID set")
    result = dict(previous)
    for rid, cur in current.items():
        prev = previous[rid]
        if RANK[cur[0][0]] < RANK[prev[0][0]]:
            raise ValueError(f"{rid}: all-hits classification regressed")
        if prev[1][0] != "Unmapped" and (cur[1], cur[2]) != (prev[1], prev[2]):
            raise ValueError(f"{rid}: previously determined best hit changed")
        if prev[0][0] == cur[0][0] == "Unique" and prev[0] != cur[0]:
            raise ValueError(f"{rid}: previously unique locus changed")
        result[rid] = cur
    return result


def parse(path, reads, reference, k, invalid_path):
    hits, invalid, duplicates, _, records = normalize_razers(path, reads, reference, k)
    if invalid:
        with invalid_path.open("x", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(("line", "read_id", "reason", "record"))
            w.writerows(invalid)
        raise ValueError(f"{len(invalid)} invalid alignments: {invalid_path}")
    signatures = classify(hits, reads, k)
    return signatures, {"valid_records": records, "distinct_hits": len(hits),
                        "duplicate_records": duplicates}


def hit_fields(s):
    return (s[0], *(s[1] if s[1] is not None else ("", "", "", "", "")))


def write_rows(writer, signatures, k):
    for rid, (a, b, minimum) in signatures.items():
        writer.writerow((rid, k, *hit_fields(a), *hit_fields(b),
                         "" if minimum is None else minimum))


FIELDS = ("seq_id", "k", "all_status", "all_chr", "all_start", "all_end",
          "all_strand", "all_mm", "best_status", "best_chr", "best_start",
          "best_end", "best_strand", "best_mm", "min_mm")


def run_batch(cfg, ref_path, reference, reads, length, repeat_length, out, baseline=None):
    out.mkdir(parents=True)
    previous = dict.fromkeys(reads, UNMAPPED)
    stats, differences = {}, {}
    start = time.monotonic()
    with (out / "classifications.tsv").open("x", newline="") as f, \
         (out / "disagreements.tsv").open("x", newline="") as d:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        dw = csv.writer(d, delimiter="\t", lineterminator="\n")
        w.writerow(FIELDS)
        dw.writerow(("k", "seq_id", "adaptive", "independent"))
        for k in KS:
            active = {rid: reads[rid] for rid, s in previous.items() if s[0][0] != "Multi"}
            # Each N consumes one mismatch, including N-N.
            eligible = {rid: seq for rid, seq in active.items() if seq.count("N") <= k}
            current = dict.fromkeys(active, UNMAPPED)
            stat = {"active_sequences": len(active), "mapped_input_sequences": len(eligible)}
            if eligible:
                fq = out / f"reads_k{k}.fastq"
                with fq.open("x") as stream:
                    for rid, seq in eligible.items():
                        stream.write(f"@{rid}\n{seq}\n+\n{'I'*length}\n")
                directory = out / f"k{k}"
                stat["execution"] = run_mapping(cfg, ref_path, fq, length, k,
                                                cfg["max_hits"], repeat_length, directory)
                observed, details = parse(directory / "alignments.razers", eligible,
                                          reference, k, directory / "invalid.tsv")
                current.update(observed)
                stat.update(details)
            previous = advance(previous, current)
            stat["classification_counts"] = counts(previous)
            stats[k] = stat
            write_rows(w, previous, k)
            if baseline is not None:
                independent, _ = parse(baseline / f"k{k}" / "alignments.razers",
                                       reads, reference, k, out / f"baseline_invalid_k{k}.tsv")
                n = 0
                for rid, sig in previous.items():
                    if sig != independent[rid]:
                        dw.writerow((k, rid, json.dumps(sig), json.dumps(independent[rid])))
                        n += 1
                differences[k] = n
            f.flush()
            print(f"{out.name} k={k}: active={len(active)}, submitted={len(eligible)}, "
                  f"all={stat['classification_counts']['all_hits']}, "
                  f"disagreements={differences.get(k, 'not checked')}", flush=True)
    result = {"status": "FAIL" if any(differences.values()) else "PASS",
              "n_sequences": len(reads), "stages": stats,
              "disagreements": differences, "wall_seconds": round(time.monotonic()-start, 3)}
    dump(out / "batch_summary.json", result)
    if result["status"] != "PASS":
        raise RuntimeError(f"Pilot classifications disagree: {out}")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--datasets", type=Path, required=True)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int)
    p.add_argument("--arm", choices=("rna", "dna"))
    p.add_argument("--length", type=int)
    p.add_argument("--baseline", type=Path, help="Existing independent pilot group")
    p.add_argument("--require-pilot", type=Path, help="Successful adaptive pilot run_summary.json")
    a = p.parse_args()
    dataset = yaml.safe_load(a.datasets.read_text())["ATA"][a.dataset]
    cfg = yaml.safe_load(a.config.read_text())["mapping"]
    if a.threads is not None:
        cfg["threads"] = a.threads
    if not 1 <= cfg["threads"] or cfg["production_batch_size"] <= 0:
        p.error("Positive thread count and batch size required")
    if (a.arm is None) != (a.length is None):
        p.error("Specify both --arm and --length, or neither")
    if bool(a.baseline) == bool(a.require_pilot):
        p.error("Specify exactly one of --baseline (pilot) or --require-pilot (production)")
    if a.baseline and not a.arm:
        p.error("Pilot comparison requires a single arm and length")
    if cfg["mismatch_thresholds"] != list(KS) or not cfg["no_gaps"] or cfg["output_format"] != "razers" or cfg["recognition_rate"] != 100 or cfg["distance"] != "hamming" or cfg["n_policy"] != "mismatch_including_N_N":
        p.error("Expected validated ungapped native mapping settings")
    source = a.input.resolve()
    manifest = json.loads((source / "manifest.json").read_text())
    if a.require_pilot and manifest["actual_pairs"] != dataset["n_reads_input"]:
        p.error("Production input must contain all configured pairs")
    ref_path = Path(dataset["genome"]).resolve()
    info = reference_stats(ref_path)
    if info["other_bases"]:
        p.error("Reference contains unsupported bases")
    repeat = cfg["repeat_length"] or info["max_contig_length"] + 1
    if repeat <= info["max_contig_length"]:
        p.error("Repeat threshold must exceed longest contig")
    reference_sha = sha256(ref_path)
    executable_sha = sha256(Path(cfg["executable"]))
    v = subprocess.run([cfg["executable"], "--version"], capture_output=True, text=True, check=True)
    version = (v.stdout + v.stderr).strip()
    if cfg["version"] not in version:
        p.error(f"Unexpected mapper version: {version}")
    metadata = {"dataset": a.dataset, "reference_sha256": reference_sha,
                "mapper_sha256": executable_sha, "mapper_version": version,
                "mapping": cfg, "repeat_length": repeat,
                "input_manifest": manifest}
    if a.baseline:
        baseline = a.baseline.resolve()
        bm = json.loads((baseline / "manifest.json").read_text())
        bs = json.loads((baseline / "pilot_summary.json").read_text())
        if bs["status"] != "PASS" or bm["dataset"] != a.dataset or bm["arm"] != a.arm or bm["length"] != a.length or bm["reference_sha256"] != reference_sha or bm["mapper_sha256"] != executable_sha:
            p.error("Independent pilot does not match requested inputs")
        for key in ("max_hits", "filter", "recognition_rate", "no_gaps", "distance", "n_policy"):
            if bm["mapping"][key] != cfg[key]:
                p.error(f"Independent pilot mapping differs: {key}")
        path = source / a.arm / f"L{a.length}.fastq"
        if sha256(path) != bm["reads_sha256"] or bm["repeat_length"] != repeat:
            p.error("Independent pilot FASTQ or repeat threshold differs")
    else:
        baseline = None
        verified = json.loads(a.require_pilot.read_text())
        if (verified["status"] != "PASS" or not verified["pilot_compared"]
                or verified["dataset"] != a.dataset
                or verified["reference_sha256"] != reference_sha
                or verified["mapper_sha256"] != executable_sha
                or verified["mapping"] != cfg or verified["repeat_length"] != repeat):
            p.error("Production requires a matching successful adaptive pilot")
    # Load once; mapper process has its own measured RSS and address-space limit.
    reference = unique_records(fasta_records(ref_path), "reference")
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    dump(out / "manifest.json", metadata)
    groups = []
    run_start = time.monotonic()
    for arm in ("rna", "dna"):
        if a.arm and arm != a.arm:
            continue
        for length_s, expected in sorted(manifest["unique_sequences_by_length"][arm].items(), key=lambda x: int(x[0])):
            length = int(length_s)
            if a.length is not None and length != a.length:
                continue
            group = unique_records(fastq_records(source / arm / f"L{length}.fastq"), "reads")
            if len(group) != expected or len(set(group.values())) != expected or any(len(s) != length or not set(s) <= set("ACGTN") for s in group.values()):
                raise ValueError(f"Prepared group disagrees with manifest: {arm} L{length}")
            batch_size = cfg["production_batch_size"]
            if baseline and len(group) > batch_size:
                raise ValueError("Pilot comparison must fit one batch")
            group_out = out / arm / f"L{length}"
            group_out.mkdir(parents=True)
            ids = list(group)
            group_stats = []
            for index, begin in enumerate(range(0, len(ids), batch_size), 1):
                batch = {rid: group[rid] for rid in ids[begin:begin+batch_size]}
                result = run_batch(cfg, ref_path, reference, batch, length, repeat,
                                   group_out / f"batch_{index:04d}", baseline)
                group_stats.append(result)
            totals = {}
            for k in KS:
                stages = [b["stages"][k] for b in group_stats]
                totals[k] = {"active_sequences": sum(s["active_sequences"] for s in stages),
                    "mapped_input_sequences": sum(s["mapped_input_sequences"] for s in stages),
                    "mapper_wall_seconds": sum(s.get("execution", {}).get("wall_seconds", 0) for s in stages),
                    "peak_mapper_rss_gib": max(s.get("execution", {}).get("peak_rss_gib", 0) for s in stages),
                    "classification_counts": {kind: {status: sum(s["classification_counts"][kind][status] for s in stages)
                         for status in RANK} for kind in ("all_hits", "best_hit")},
                    "disagreements": sum(b["disagreements"].get(k, 0) for b in group_stats) if baseline else None}
            group_result = {"arm": arm, "length": length, "n_sequences": len(group),
                            "n_batches": len(group_stats), "stages": totals}
            dump(group_out / "group_summary.json", group_result)
            groups.append(group_result)
    if not groups:
        raise ValueError("No requested groups")
    result = {**metadata, "status": "PASS", "pilot_compared": bool(baseline),
              "groups": groups, "wall_seconds": round(time.monotonic()-run_start,3)}
    dump(out / "run_summary.json", result)
    print(f"PASS: {out / 'run_summary.json'}", flush=True)


if __name__ == "__main__":
    main()
