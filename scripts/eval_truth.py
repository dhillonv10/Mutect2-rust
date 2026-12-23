#!/usr/bin/env python3
"""eval_truth.py TRUTH.vcf CALLS.vcf [--mask mask.list] [--pass-only] [--label X]
Sensitivity / precision of calls against a truth VCF (allele-level, after allele trimming);
calls and truth inside masked intervals are ignored (as GATK's Concordance does with -XL)."""
import argparse
from vcfutil import read_vcf, read_masks, masked, trim

def alleles(recs, masks, pass_only):
    out = {}
    for r in recs:
        if pass_only and not r.passed(): continue
        for a in r.alts:
            if a in ("*", "<NON_REF>") or a.startswith("<"): continue
            pos, ref, alt = trim(r.pos, r.ref, a)
            if masked(masks, r.chrom, pos, pos + len(ref) - 1): continue
            out[(r.chrom, pos, ref, alt)] = r
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("truth"); ap.add_argument("calls"); ap.add_argument("--mask"); ap.add_argument("--pass-only", action="store_true")
    ap.add_argument("--label", default=""); ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    masks = read_masks(a.mask)
    t = alleles(read_vcf(a.truth)[2], masks, False); c = alleles(read_vcf(a.calls)[2], masks, a.pass_only)
    for kind, sel in (("SNV", lambda k: len(k[2]) == len(k[3])), ("INDEL", lambda k: len(k[2]) != len(k[3])), ("ALL", lambda k: True)):
        tk = {k for k in t if sel(k)}; ck = {k for k in c if sel(k)}
        tp, fn, fp = len(tk & ck), len(tk - ck), len(ck - tk)
        sens = tp / (tp + fn) if tp + fn else float("nan"); prec = tp / (tp + fp) if tp + fp else float("nan")
        f1 = 2 * sens * prec / (sens + prec) if sens + prec > 0 else float("nan")
        print(f"EVAL\t{a.label}\t{kind}\tTP={tp}\tFN={fn}\tFP={fp}\tsens={sens:.4f}\tprec={prec:.4f}\tF1={f1:.4f}")
        if a.list and kind == "ALL":
            for k in sorted(tk - ck): print("  FN", k)
            for k in sorted(ck - tk): print("  FP", k, c[k].info.get("TLOD"))
main()
