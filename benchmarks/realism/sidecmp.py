#!/usr/bin/env python3
"""sidecmp.py tar A B | bam A B : compare side outputs. tar: member names + contents (f1r2 alt histograms compared up to column order). bam: header (minus @PG) + decoded records."""
import sys, tarfile, io
def tarmembers(p):
    out = {}
    with tarfile.open(p) as t:
        for m in t.getmembers():
            if m.isfile(): out[m.name] = t.extractfile(m).read()
    return out
def canon_hist(b):
    # picard MetricsFile histogram: columns after first may be permuted
    lines = b.decode().split("\n"); res = []; i = 0
    while i < len(lines):
        if lines[i].startswith("## HISTOGRAM"):
            res.append(lines[i]); j = i + 1; rows = []
            while j < len(lines) and lines[j].strip(): rows.append(lines[j].split("\t")); j += 1
            if rows:
                cols = list(zip(*rows)); cols = [cols[0]] + sorted(cols[1:])
                res += ["\t".join(r) for r in zip(*cols)]
            i = j
        else:
            if not lines[i].startswith("# ") : res.append(lines[i])
            i += 1
    return "\n".join(res)
def main():
    kind, a, b = sys.argv[1:4]
    if kind == "tar":
        A = tarmembers(a); B = tarmembers(b); notes = []
        if sorted(A) != sorted(B): print(f"SIDE tar DIFFERS members {sorted(A)} vs {sorted(B)}"); return 1
        for k in sorted(A):
            if A[k] == B[k]: continue
            if canon_hist(A[k]) == canon_hist(B[k]): notes.append(f"{k}: identical up to histogram column order/comment lines"); continue
            print(f"SIDE tar DIFFERS in {k}"); return 1
        print(f"SIDE tar IDENTICAL ({len(A)} members) " + "; ".join(notes)); return 0
    if kind == "bam":
        import pysam
        x = pysam.AlignmentFile(a, check_sq=False); y = pysam.AlignmentFile(b, check_sq=False)
        hx = [l for l in str(x.header).split("\n") if not l.startswith("@PG")]; hy = [l for l in str(y.header).split("\n") if not l.startswith("@PG")]
        n = 0
        ix = x.fetch(until_eof=True); iy = y.fetch(until_eof=True)
        while True:
            r = next(ix, None); s = next(iy, None)
            if r is None and s is None: break
            if r is None or s is None or r.to_string() != s.to_string(): print(f"SIDE bam DIFFERS at record {n}: {r.to_string() if r else None} | {s.to_string() if s else None}"[:600]); return 1
            n += 1
        print(f"SIDE bam {'IDENTICAL' if hx == hy else 'records identical, HEADER DIFFERS'} ({n} records)"); return 0 if hx == hy else 1
sys.exit(main())
