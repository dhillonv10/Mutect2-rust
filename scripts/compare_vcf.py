#!/usr/bin/env python3
"""compare_vcf.py GATK.vcf RUST.vcf [--examples N] [--tol 0.011]
Record-level and field-level concordance between two Mutect2 VCFs (reference = first)."""
import sys, argparse, collections
from vcfutil import read_vcf

def num(x):
    try: return float(x)
    except Exception: return None

def cmp_val(a, b, tol):
    """returns 'exact', 'close' or 'diff'"""
    if a == b: return "exact"
    if a is None or b is None: return "diff"
    xa, xb = a.split(","), b.split(",")
    if len(xa) != len(xb): return "diff"
    for p, q in zip(xa, xb):
        if p == q: continue
        fp, fq = num(p), num(q)
        if fp is None or fq is None: return "diff"
        if abs(fp - fq) > tol * max(1.0, abs(fp)): return "diff"
    return "close"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a"); ap.add_argument("b")
    ap.add_argument("--examples", type=int, default=5)
    ap.add_argument("--tol", type=float, default=0.011)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()
    _, na, ra = read_vcf(args.a); _, nb, rb = read_vcf(args.b)
    da = {r.key(): r for r in ra}; db = {r.key(): r for r in rb}
    shared = [k for k in da if k in db]
    onlya = [k for k in da if k not in db]; onlyb = [k for k in db if k not in da]
    # site-level (position only) agreement to separate allele disagreements from missing sites
    pa = {(k[0], k[1]) for k in da}; pb = {(k[0], k[1]) for k in db}
    print(f"records: ref={len(ra)} test={len(rb)} identical-key={len(shared)} only-ref={len(onlya)} only-test={len(onlyb)}  (site-level: shared={len(pa&pb)} only-ref={len(pa-pb)} only-test={len(pb-pa)})")
    if na != nb: print(f"SAMPLE COLUMNS DIFFER: {na} vs {nb}")
    stats = collections.defaultdict(lambda: collections.Counter()); ex = collections.defaultdict(list)
    for k in shared:
        x, y = da[k], db[k]
        for f in sorted(set(x.info) | set(y.info)):
            c = cmp_val(x.info.get(f), y.info.get(f), args.tol); stats["INFO/" + f][c] += 1
            if c == "diff": ex["INFO/" + f].append((k, x.info.get(f), y.info.get(f)))
        if x.fmt != y.fmt:
            stats["FORMAT-keys"]["diff"] += 1; ex["FORMAT-keys"].append((k, ":".join(x.fmt), ":".join(y.fmt)))
        else: stats["FORMAT-keys"]["exact"] += 1
        for s in na:
            if s not in y.samples: continue
            for f in sorted(set(x.samples[s]) | set(y.samples[s])):
                c = cmp_val(x.samples[s].get(f), y.samples[s].get(f), args.tol); stats["FMT/" + f][c] += 1
                if c == "diff": ex["FMT/" + f].append((k, s, x.samples[s].get(f), y.samples[s].get(f)))
    print(f"{'field':24s} {'exact':>7s} {'close':>7s} {'diff':>7s}")
    tot_diff = 0
    for f in sorted(stats):
        c = stats[f]; tot_diff += c["diff"]
        print(f"{f:24s} {c['exact']:7d} {c['close']:7d} {c['diff']:7d}")
    if not args.quiet:
        for f in sorted(ex):
            print(f"-- {f} examples:")
            for e in ex[f][:args.examples]: print("   ", e)
        for name, ks, d in (("only-ref", onlya, da), ("only-test", onlyb, db)):
            if ks: print(f"-- {name}:")
            for k in sorted(ks)[:args.examples * 4]:
                r = d[k]; print("   ", k, "TLOD=" + r.info.get("TLOD", "?"), "DP=" + r.info.get("DP", "?"))
    print(f"SUMMARY identical_records={len(shared)} only_ref={len(onlya)} only_test={len(onlyb)} field_diffs={tot_diff}")

main()
