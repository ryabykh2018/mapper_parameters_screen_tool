#!/usr/bin/env python3
"""Check classification and unique coordinates with max-hits=100 on a small oracle."""
import argparse
import json
import random
import subprocess
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation"))
from brute_force_mapping import all_hits
from compare_alignments import normalize_razers
from validation_runner import command_for


def classify(hits, read_ids, k):
    groups = {rid: set() for rid in read_ids}
    for rid, chrom, start, end, strand, mm in hits:
        if mm <= k:
            groups[rid].add((chrom, start, end, strand, mm))
    result = {}
    for rid, loci in groups.items():
        best = {h for h in loci if h[-1] == min(x[-1] for x in loci)} if loci else set()
        def summarize(values):
            return ("Unmapped", None) if not values else ("Unique", next(iter(values))) if len(values) == 1 else ("Multi", None)
        result[rid] = (summarize(loci), summarize(best), min((h[-1] for h in loci), default=None))
    return result


def fixture():
    rng = random.Random(42)
    reads = {name: "".join(rng.choices("ACGT", k=18)) for name in
             ("unique_best_many_worse", "many_best", "unique_only", "unmapped", "two_best", "one_n")}
    reads["one_n"] = reads["one_n"][:8] + "N" + reads["one_n"][9:]
    def mutate(seq, positions):
        s = list(seq)
        for i in positions:
            s[i] = "ACGT"[("ACGT".index(s[i]) + 1) % 4]
        return "".join(s)
    ref = {
        "unique_best": reads["unique_best_many_worse"],
        "unique_only": reads["unique_only"],
        "two_best_1": reads["two_best"],
        "two_best_2": reads["two_best"],
        "one_n": reads["one_n"].replace("N", "A"),
    }
    for i in range(130):
        ref[f"worse_{i}"] = mutate(reads["unique_best_many_worse"], [i % 18])
        ref[f"best_{i}"] = reads["many_best"]
    return reads, ref


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    with a.config.open() as f:
        cfg = yaml.safe_load(f)["mapping"]
    reads, ref = fixture()
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    reference, fastq = out / "reference.fa", out / "reads.fastq"
    reference.write_text("".join(f">{r}\n{s}\n" for r,s in ref.items()))
    fastq.write_text("".join(f"@{r}\n{s}\n+\n{'I'*len(s)}\n" for r,s in reads.items()))
    oracle = {(rid, *hit) for rid, seq in reads.items() for hit in all_hits(seq, ref, 3)}
    # Guard against a vacuous test of the cap.
    assert sum(h[0]=="many_best" and h[-1]==0 for h in oracle) > cfg["max_hits"]
    assert sum(h[0]=="unique_best_many_worse" and h[-1]<=1 for h in oracle) > cfg["max_hits"]
    assert sum(h[0]=="unique_best_many_worse" and h[-1]==0 for h in oracle) == 1
    summary, observed = [], {}
    for k in cfg["mismatch_thresholds"]:
        run = out / f"k{k}"
        run.mkdir()
        cmd = command_for("razers3", cfg["executable"], reference, fastq, 18, k,
                          cfg["threads"], ref, 8, cfg["filter"], "razers")
        cmd[cmd.index("--max-hits")+1] = str(cfg["max_hits"])
        cmd = list(map(str, cmd))
        (run / "command.json").write_text(json.dumps(cmd, indent=2))
        with (run / "stdout.log").open("w") as so, (run / "stderr.log").open("w") as se:
            subprocess.run(cmd, cwd=run, stdout=so, stderr=se, check=True)
        hits, invalid, duplicates, _, mapped = normalize_razers(run / "alignments.razers", reads, ref, k)
        observed[k] = hits
        expected = classify(oracle, reads, k)
        actual = classify(hits, reads, k)
        differences = [r for r in reads if expected[r] != actual[r]]
        extra = hits - oracle
        summary.append({"k": k, "records": mapped, "duplicates": duplicates,
                        "invalid": len(invalid), "extra": len(extra),
                        "classification_disagreements": differences})
    derived = {k: [rid for rid in reads if classify(observed[3], reads, k)[rid] != classify(observed[k], reads, k)[rid]]
               for k in (0,1,2)}
    passed = not any(row["invalid"] or row["extra"] or row["classification_disagreements"] for row in summary) and not any(derived.values())
    result = {"status": "PASS" if passed else "FAIL", "max_hits": cfg["max_hits"],
              "runs": summary, "derived_disagreements": derived}
    (out / "cap_summary.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
