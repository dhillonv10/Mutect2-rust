#!/usr/bin/env python3
"""pipecmp.py A_DIR B_DIR: compare the workflow outputs of two runs (non-## VCF lines, tables, PASS sets)."""
import sys, os, subprocess
S=os.path.dirname(os.path.abspath(__file__)); A,B=sys.argv[1],sys.argv[2]
def body(f): return [l for l in open(f) if not l.startswith("##")]
def passset(f): return {tuple(l.split("\t")[i] for i in (0,1,3,4)) for l in open(f) if not l.startswith("#") and l.split("\t")[6]=="PASS"}
out=[]
for f in ("unfiltered.vcf","unfiltered.vcf.stats","t.pileups.table","n.pileups.table","contamination.table","segments.table","filtered.vcf","filtered.vcf.filteringStats.tsv"):
    a,b=body(f"{A}/{f}"),body(f"{B}/{f}"); nd=sum(1 for x,y in zip(a,b) if x!=y)+abs(len(a)-len(b))
    out.append(f"{f}:{'same' if a==b else f'DIFF({nd} lines, {len(a)} vs {len(b)})'}")
t=subprocess.run([S+"/sidecmp.py","tar",f"{A}/priors.tar.gz",f"{B}/priors.tar.gz"],capture_output=True,text=True).stdout.strip().split("\n")[-1]
pa,pb=passset(f"{A}/filtered.vcf"),passset(f"{B}/filtered.vcf")
print(f"PIPECMP {os.path.basename(A)} vs {os.path.basename(B)}: "+" ".join(out)+f" priors:[{t}] PASS {len(pa)} vs {len(pb)} (only A {len(pa-pb)}, only B {len(pb-pa)})")
