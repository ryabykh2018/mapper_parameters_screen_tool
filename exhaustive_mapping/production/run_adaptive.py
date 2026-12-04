#!/usr/bin/env python3
"""Adaptive ungapped RazerS classification, with bounded batches and pilot comparison."""
import argparse
import csv
import json
import tempfile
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


def prepare_mapper_query(out, k, eligible, length):
    """Keep FASTQ provenance; avoid the observed singleton FASTQ parser failure."""
    fq = out / f"reads_k{k}.fastq"
    with fq.open("x") as stream:
        for rid, seq in eligible.items():
            if len(seq) != length:
                raise ValueError(f"Unexpected sequence length for {rid}")
            stream.write(f"@{rid}\n{seq}\n+\n{'I'*length}\n")
    if len(eligible) != 1:
        return fq
    fa = out / f"reads_k{k}.fa"
    with fa.open("x") as stream:
        for rid, seq in eligible.items():
            stream.write(f">{rid}\n{seq}\n")
    return fa


def read_completed_batch(out, reads, return_signatures=False):
    """Reuse a PASS only after checking saved inputs, signatures and execution metadata.

    Historical batches have no content checksums for raw alignments; they are not
    re-normalized here. A damaged or inconsistent completion record blocks resume.
    """
    result = json.loads((out / "batch_summary.json").read_text())
    if result["status"] != "PASS" or result["n_sequences"] != len(reads) or any(result["disagreements"].values()):
        raise ValueError(f"Invalid completed batch: {out}")
    stages = result["stages"]
    if set(stages) != set(map(str, KS)):
        raise ValueError(f"Incomplete stage summaries: {out}")
    saved = {k: {} for k in KS}
    def parse_hit(row, prefix):
        state = row[prefix + "_status"]
        values = [row[prefix + "_" + field] for field in ("chr", "start", "end", "strand", "mm")]
        if state not in RANK:
            raise ValueError(f"Invalid status in {out}")
        if state == "Unique":
            chrom, start, end, strand, mm = values
            if not chrom or strand not in ("+", "-") or int(start) < 0 or int(end) - int(start) != len(reads[row["seq_id"]]):
                raise ValueError(f"Invalid unique interval in {out}")
            return (state, (chrom, int(start), int(end), strand, int(mm)))
        if any(values):
            raise ValueError(f"Unexpected coordinates in {out}")
        return state, None
    with (out / "classifications.tsv").open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if tuple(reader.fieldnames or ()) != FIELDS:
            raise ValueError(f"Unexpected classifications columns: {out}")
        for row in reader:
            rid, k = row["seq_id"], int(row["k"])
            if rid not in reads or k not in saved or rid in saved[k] or None in row or any(v is None for v in row.values()):
                raise ValueError(f"Unexpected classification record: {out}")
            a, b = parse_hit(row, "all"), parse_hit(row, "best")
            mm = int(row["min_mm"]) if row["min_mm"] else None
            if ((a[0] == "Unmapped") != (b[0] == "Unmapped")
                    or (mm is None) != (a[0] == "Unmapped")
                    or (mm is not None and not 0 <= mm <= k)
                    or (a[0] == "Unique" and a != b)
                    or (b[0] == "Unique" and b[1][-1] != mm)):
                raise ValueError(f"Inconsistent classification signature: {out}")
            saved[k][rid] = (a, b, mm)
    previous = dict.fromkeys(reads, UNMAPPED)
    for k in KS:
        stat = stages[str(k)]
        current = saved[k]
        if set(current) != set(reads) or counts(current) != stat["classification_counts"]:
            raise ValueError(f"Classification coverage/count mismatch: {out}, k={k}")
        active = {rid: reads[rid] for rid, s in previous.items() if s[0][0] != "Multi"}
        eligible = {rid: seq for rid, seq in active.items() if seq.count("N") <= k}
        if stat["active_sequences"] != len(active) or stat["mapped_input_sequences"] != len(eligible):
            raise ValueError(f"Stage input count mismatch: {out}, k={k}")
        if advance(previous, {rid: current[rid] for rid in active}) != current:
            raise ValueError(f"Stopped classifications changed: {out}, k={k}")
        if any(current[rid] != UNMAPPED for rid in active if rid not in eligible):
            raise ValueError(f"Ineligible N-containing read classified as mapped: {out}, k={k}")
        if eligible:
            fq = out / f"reads_k{k}.fastq"
            if list(fastq_records(fq)) != list(eligible.items()):
                raise ValueError(f"Saved FASTQ differs from prepared input: {fq}")
            if stat.get("query_format") == "fasta":
                fa = out / f"reads_k{k}.fa"
                if list(fasta_records(fa)) != list(eligible.items()):
                    raise ValueError(f"Saved FASTA differs from prepared input: {fa}")
            directory = out / f"k{k}"
            execution = json.loads((directory / "execution.json").read_text())
            if execution != stat["execution"] or execution["returncode"] != 0 or execution["k"] != k or (directory / "alignments.razers").stat().st_size != execution["output_bytes"]:
                raise ValueError(f"Invalid completed mapper execution: {directory}")
        elif "execution" in stat:
            raise ValueError(f"Unexpected mapper execution for empty query: {out}, k={k}")
        previous = current
    result["stages"] = {int(k): s for k, s in stages.items()}
    result["disagreements"] = {int(k): n for k, n in result["disagreements"].items()}
    return (result, saved) if return_signatures else result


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
                query = prepare_mapper_query(out, k, eligible, length)
                stat["query_format"] = "fasta" if query.suffix == ".fa" else "fastq"
                directory = out / f"k{k}"
                stat["execution"] = run_mapping(cfg, ref_path, query, length, k,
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
    p.add_argument("--resume", action="store_true", help="Reuse verified completed batches in an existing full run")
    a = p.parse_args()
    if a.resume and (a.baseline or a.arm or a.length is not None or not a.require_pilot):
        p.error("--resume is only supported for a complete production run")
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
    if a.resume:
        if json.loads((out / "manifest.json").read_text()) != metadata:
            p.error("Resume manifest differs from current input, mapper or settings")
        if (out / "run_summary.json").exists():
            p.error("Run already has a final summary; do not resume a completed run")
    else:
        out.mkdir(parents=True, exist_ok=False)
        dump(out / "manifest.json", metadata)
    groups = []
    resumed_batches = 0
    batch_wall_seconds = 0.0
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
            group_out.mkdir(parents=True, exist_ok=a.resume)
            ids = list(group)
            group_stats = []
            for index, begin in enumerate(range(0, len(ids), batch_size), 1):
                batch = {rid: group[rid] for rid in ids[begin:begin+batch_size]}
                batch_out = group_out / f"batch_{index:04d}"
                if a.resume and (batch_out / "batch_summary.json").is_file():
                    result = read_completed_batch(batch_out, batch)
                    resumed_batches += 1
                    print(f"RESUME: verified {arm}/L{length}/{batch_out.name}; skipped mapping", flush=True)
                else:
                    if a.resume and batch_out.exists():
                        archive_root = out / "_incomplete"
                        archive_root.mkdir(exist_ok=True)
                        archive = Path(tempfile.mkdtemp(prefix=f"{arm}_L{length}_{batch_out.name}_", dir=archive_root))
                        batch_out.rename(archive / batch_out.name)
                        print(f"RESUME: archived incomplete batch in {archive}", flush=True)
                    result = run_batch(cfg, ref_path, reference, batch, length, repeat, batch_out, baseline)
                batch_wall_seconds += result["wall_seconds"]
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
            group_summary = group_out / "group_summary.json"
            if a.resume and group_summary.exists():
                if json.loads(group_summary.read_text()) != json.loads(json.dumps(group_result)):
                    raise ValueError(f"Completed group summary mismatch: {group_summary}")
            else:
                dump(group_summary, group_result)
            groups.append(group_result)
    if not groups:
        raise ValueError("No requested groups")
    result = {**metadata, "status": "PASS", "pilot_compared": bool(baseline),
              "groups": groups, "wall_seconds": round(time.monotonic()-run_start,3),
              "resumed_batches": resumed_batches,
              "total_batch_wall_seconds": round(batch_wall_seconds, 3)}
    dump(out / "run_summary.json", result)
    print(f"PASS: {out / 'run_summary.json'}", flush=True)


if __name__ == "__main__":
    main()
