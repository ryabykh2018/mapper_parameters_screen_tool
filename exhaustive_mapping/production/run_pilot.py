#!/usr/bin/env python3
"""Pilot RazerS mapping on real genome; compare classifications, not full hit lists."""
import argparse
import csv
import hashlib
import json
import resource
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import yaml

from check_inputs import reference_stats
from check_cap import classify
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation"))
from brute_force_mapping import fasta_records, fastq_records, unique_records
from compare_alignments import normalize_razers
from validation_runner import percent_identity


def dump(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2)
        f.write("\n")


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def run_mapping(cfg, ref, reads, length, k, cap, repeat_length, directory):
    directory.mkdir()
    cmd = [cfg["executable"], "--version-check", "0",
           "--percent-identity", percent_identity(length, k),
           "--recognition-rate", str(cfg["recognition_rate"]), "--no-gaps",
           "--dont-shrink-alignments", "--max-hits", str(cap),
           "--thread-count", str(cfg["threads"]), "--filter", cfg["filter"],
           "--repeat-length", str(repeat_length), "--overabundance-cut", "1",
           "--position-format", "0", "--read-naming", "0", "--genome-naming", "0",
           "-o", str(directory / "alignments.razers"), str(ref), str(reads)]
    dump(directory / "command.json", cmd)
    limit = cfg.get("hard_address_space_limit_gib")
    def restrict_address_space():
        size = int(limit * 1024**3)
        resource.setrlimit(resource.RLIMIT_AS, (size, size))
    start = time.monotonic()
    print(f"{directory.name}: L={length}, k={k}, max_hits={cap}", flush=True)
    with (directory / "stdout.log").open("w") as so, (directory / "stderr.log").open("w") as se:
        proc = subprocess.run(
            ["/usr/bin/time", "-v", "-o", str(directory / "time.txt"), *cmd],
            stdout=so, stderr=se, cwd=directory, check=False,
            timeout=cfg.get("timeout_seconds"),
            preexec_fn=restrict_address_space if limit is not None else None)
    seconds = time.monotonic() - start
    rss = None
    for line in (directory / "time.txt").read_text().splitlines():
        if "Maximum resident set size (kbytes):" in line:
            rss = int(line.rsplit(":", 1)[1].strip())
    output = directory / "alignments.razers"
    result = {"k": k, "max_hits": cap, "returncode": proc.returncode,
              "wall_seconds": round(seconds, 3), "peak_rss_kib": rss,
              "peak_rss_gib": round(rss / 1048576, 3) if rss is not None else None,
              "output_bytes": output.stat().st_size if output.is_file() else None}
    dump(directory / "execution.json", result)
    if proc.returncode or not output.is_file() or rss is None:
        raise RuntimeError(f"Mapping or resource measurement failed: {directory}")
    if rss / 1048576 > cfg["memory_budget_gib"]:
        raise RuntimeError(f"Advisory RAM budget exceeded: {directory}; further runs stopped")
    return result


def counts(signatures):
    return {key: {s: c[s] for s in ("Unmapped", "Unique", "Multi")}
            for key, c in (("all_hits", Counter(v[0][0] for v in signatures.values())),
                           ("best_hit", Counter(v[1][0] for v in signatures.values())))}


def analyze(directory, reads, reference, k, cap):
    hits, invalid, duplicates, _, records = normalize_razers(
        directory / "alignments.razers", reads, reference, k)
    signatures = {t: classify(hits, reads, t) for t in range(k + 1)}
    per_read = Counter(h[0] for h in hits)
    report = {"valid_records": records, "distinct_hits": len(hits),
              "duplicate_records": duplicates, "invalid_records": len(invalid),
              "reads_with_at_least_cap_distinct_hits": sum(v >= cap for v in per_read.values()),
              "classification_counts": {t: counts(s) for t,s in signatures.items()}}
    if invalid:
        with (directory / "invalid.tsv").open("x", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(("line", "read_id", "reason", "record"))
            w.writerows(invalid)
    dump(directory / "analysis.json", report)
    return signatures, report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--datasets", type=Path, required=True)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--arm", choices=("rna", "dna"), required=True)
    p.add_argument("--length", type=int, required=True)
    p.add_argument("--out", type=Path, required=True, help="New per-group output directory")
    a = p.parse_args()
    with a.datasets.open() as f:
        dataset = yaml.safe_load(f)["ATA"][a.dataset]
    with a.config.open() as f:
        cfg = yaml.safe_load(f)["mapping"]
    if cfg["mismatch_thresholds"] != [0,1,2,3] or cfg["pilot_control_max_hits"] <= cfg["max_hits"]:
        p.error("Expected thresholds 0,1,2,3 and larger pilot control cap")
    if not cfg["no_gaps"] or cfg["output_format"] != "razers" or cfg["recognition_rate"] != 100:
        p.error("Expected validated ungapped native mapping settings")
    reads_path = (a.input / a.arm / f"L{a.length}.fastq").resolve()
    ref_path = Path(dataset["genome"]).resolve()
    with (a.input / "manifest.json").open() as f:
        manifest = json.load(f)
    reads = unique_records(fastq_records(reads_path), "reads")
    if len(reads) != manifest["unique_sequences_by_length"][a.arm][str(a.length)] or any(len(s) != a.length or not set(s) <= set("ACGTN") for s in reads.values()):
        p.error("Prepared FASTQ disagrees with manifest or length/alphabet")
    reference_info = reference_stats(ref_path)
    if reference_info["other_bases"]:
        p.error("Reference contains unsupported bases")
    repeat_length = cfg["repeat_length"] or reference_info["max_contig_length"] + 1
    if repeat_length <= reference_info["max_contig_length"]:
        p.error("Repeat-length threshold must exceed longest contig")
    version = subprocess.run([cfg["executable"], "--version"], capture_output=True, text=True, check=True)
    version_text = version.stdout + version.stderr
    if cfg["version"] not in version_text:
        p.error(f"Unexpected mapper version: {version_text}")
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    dump(out / "manifest.json", {"dataset": a.dataset, "arm": a.arm, "length": a.length,
        "n_sequences": len(reads), "reads_path": str(reads_path),
        "reads_sha256": sha256(reads_path), "reference": reference_info,
        "reference_sha256": sha256(ref_path), "mapper_version": version_text.strip(),
        "mapper_sha256": sha256(Path(cfg["executable"])), "mapping": cfg,
        "repeat_length": repeat_length})
    specs = [(f"k{k}", k, cfg["max_hits"]) for k in range(4)]
    specs.append(("k3_control", 3, cfg["pilot_control_max_hits"]))
    execution = {}
    for name,k,cap in specs:
        execution[name] = run_mapping(cfg, ref_path, reads_path, a.length, k, cap, repeat_length, out / name)
    # Load reference after mapping to keep parent reference memory out of mapper runs.
    reference = unique_records(fasta_records(ref_path), "reference")
    sigs, analyses = {}, {}
    for name,k,cap in specs:
        sigs[name], analyses[name] = analyze(out / name, reads, reference, k, cap)
    disagreements = {}
    with (out / "disagreements.tsv").open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(("comparison", "k", "seq_id", "left_signature", "right_signature"))
        for label, left, right, thresholds in (
            ("independent_vs_k3", None, "k3", range(3)),
            ("cap100_vs_control", "k3", "k3_control", range(4))):
            disagreements[label] = {}
            for k in thresholds:
                x = sigs[left or f"k{k}"][k]
                y = sigs[right][k]
                n = 0
                for rid in reads:
                    if x[rid] != y[rid]:
                        n += 1
                        w.writerow((label,k,rid,json.dumps(x[rid]),json.dumps(y[rid])))
                disagreements[label][k] = n
    passed = not any(a["invalid_records"] for a in analyses.values()) and not any(n for d in disagreements.values() for n in d.values())
    result = {"status": "PASS" if passed else "FAIL", "arm": a.arm, "length": a.length,
              "n_sequences": len(reads), "execution": execution, "analysis": analyses,
              "disagreements": disagreements}
    dump(out / "pilot_summary.json", result)
    print(json.dumps(result, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
