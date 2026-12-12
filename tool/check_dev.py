#!/usr/bin/env python3
"""Check VCF integrity and compute a development-only normalized-allele proxy."""

import argparse
import bisect
import gzip
import importlib.util
import sys
from pathlib import Path


def load_scorer(path):
    spec = importlib.util.spec_from_file_location("scorer", path)
    scorer = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = scorer
    spec.loader.exec_module(scorer)
    return scorer


def normalize(pos, r, a, reference):
    # Strip shared sequence and rotate pure gaps to a common starting base.
    while r and a and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    while r and a and r[0] == a[0]:
        pos += 1
        r, a = r[1:], a[1:]
    if not r or not a:
        allele = r or a
        if not allele:
            return
        while pos > 0 and reference[pos - 1] == allele[-1]:
            pos -= 1
            allele = allele[-1] + allele[:-1]
        r, a = (allele, "") if r else ("", allele)
    if len(r) == len(a):
        for i, (x, y) in enumerate(zip(r, a)):
            if x != y:
                yield "SNP", (pos + i, x, y)
    else:
        yield "INDEL", (pos, r, a)


def collect(handle, reference, intervals):
    starts = [start for start, _ in intervals]
    result = {"SNP": {}, "INDEL": {}}
    for line in handle:
        if line.startswith("#"):
            continue
        _, pos, _, r, alts, _, filt, _, fmt, data = line.strip().split("\t")
        if filt not in ("PASS", "."):
            continue
        genotype = data.split(":")[fmt.split(":").index("GT")]
        used = genotype.replace("|", "/").split("/")
        for i, a in enumerate(alts.split(","), 1):
            copies = used.count(str(i))
            if a in ("*", ".") or not copies:
                continue
            for kind, key in normalize(int(pos) - 1, r.upper(), a.upper(), reference):
                p = key[0]
                interval = bisect.bisect_right(starts, p) - 1
                if interval >= 0 and p + max(1, len(key[1])) <= intervals[interval][1]:
                    result[kind][key] = (copies, line.strip())
    return result


def print_metrics(out_path, truth, query, errors):
    for kind in ("SNP", "INDEL"):
        t, q = truth[kind], query[kind]
        shared = t.keys() & q.keys()
        tp = {key for key in shared if t[key][0] == q[key][0]}
        print(out_path, kind, "truth", len(t), "query", len(q), "tp", len(tp),
              "GT", len(shared - tp), "precision", round(len(tp) / max(1, len(q)), 6),
              "recall", round(len(tp) / max(1, len(t)), 6),
              "F1", round(2 * len(tp) / max(1, len(t) + len(q)), 6))
        if errors is None:
            continue
        with open(f"{errors}.{kind}", "w", encoding="utf-8") as out:
            for key in sorted((t.keys() | q.keys()) - tp):
                a = t.get(key)
                b = q.get(key)
                state = "GT" if a and b else "FN" if a else "FP"
                print(state, key, "-", "|".join(record[1] for record in (a, b) if record), file=out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dev", type=Path)
    parser.add_argument("scorer", type=Path)
    parser.add_argument("vcf", type=Path)
    parser.add_argument("--errors", type=Path)
    parser.add_argument("--validate-only", action="store_true")
    args = parser.parse_args()

    scorer = load_scorer(args.scorer)
    reference = scorer.read_contig(args.dev / "ref.fa", "chr20").upper()
    scorer.validate_vcf(args.vcf, reference)
    if args.validate_only:
        print(f"{args.vcf} passed VCF integrity checks")
        return

    with (args.dev / "confident.bed").open(encoding="utf-8") as handle:
        confidence = [tuple(map(int, line.split()[1:3])) for line in handle]
    with gzip.open(args.dev / "truth.vcf.gz", "rt", encoding="utf-8") as handle:
        truth = collect(handle, reference, confidence)
    with args.vcf.open(encoding="utf-8") as handle:
        query = collect(handle, reference, confidence)
    print_metrics(args.vcf, truth, query, args.errors)


if __name__ == "__main__":
    main()
