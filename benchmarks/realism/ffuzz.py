#!/usr/bin/env python3
"""ffuzz.py SEED N: FilterMutectCalls with random argument combinations on unfiltered GATK VCFs already in out/."""
import sys, os, random, subprocess, glob
S=os.path.dirname(os.path.abspath(__file__)); B37="/home/user/data/human_g1k_v37.20.21.fasta"; H38="/home/user/data/extra/gatk-lfs/Homo_sapiens_assembly38.fasta.gz"
MT="/home/user/ref/gatk-src/src/test/resources/org/broadinstitute/hellbender/tools/mutect/mito/Homo_sapiens_assembly38.mt_only.fasta"
def inputs():
    out=[]
    for st in sorted(glob.glob(S+"/out/*.gatk.vcf.stats")):
        v=st[:-6]; lab=os.path.basename(v)[:-9]
        if "filt" in lab or lab.startswith("rb_") or not os.path.exists(v): continue
        n=0; ref=None; gvcf=False
        for l in open(v):
            if l.startswith("##contig=<ID=chr1,"): ref=H38
            elif l.startswith("##contig=<ID=20,"): ref=B37
            elif l.startswith("##contig=<ID=chrM,") and ref is None: ref=MT
            elif "<NON_REF>" in l and not l.startswith("#"): gvcf=True
            elif not l.startswith("#"): n+=1
        if ref and n>=5 and n<50000 and not gvcf: out.append((lab,v,ref,n))
    return out
F=lambda *v:(lambda r:[str(r.choice(v))])
ARGS={"--threshold-strategy":F("CONSTANT","FALSE_DISCOVERY_RATE","OPTIMAL_F_SCORE"),"--f-score-beta":F(0.5,1,2),"--false-discovery-rate":F(0.01,0.05,0.2),"--initial-threshold":F(0.05,0.1,0.5),
 "--max-events-in-region":F(1,2,3,10),"--max-events-in-haplotype":F(1,2,5),"--max-alt-allele-count":F(1,2,3),"--unique-alt-read-count":F(0,1,3),"--min-median-mapping-quality":F(-1,20,30,50),
 "--min-median-base-quality":F(10,20,30),"--max-median-fragment-length-difference":F(50,1000,10000),"--min-median-read-position":F(1,5,10),"--max-n-ratio":F(0.05,0.5,"Infinity"),
 "--min-reads-per-strand":F(0,1,2),"--min-allele-fraction":F(0,0.01,0.1),"--contamination-estimate":F(0,0.01,0.1),"--log-snv-prior":F(-14,-10,-5),"--log-indel-prior":F(-16,-8),"--log-artifact-prior":F(-4,-2.302585092994046,-1),
 "--normal-p-value-threshold":F(0.0001,0.001,0.05),"--min-slippage-length":F(4,8,12),"--pcr-slippage-rate":F(0.01,0.1,0.3),"--distance-on-haplotype":F(10,100,500),"--long-indel-length":F(2,5,10),
 "--mitochondria-mode":None,"--microbial-mode":None}
ins=inputs(); seed=int(sys.argv[1]); n=int(sys.argv[2]); print(len(ins),"inputs",flush=True)
for k in range(n):
    r=random.Random(seed*7919+k); lab,v,ref,nrec=r.choice(ins); args=["-R",ref,"-V",v]
    for name in r.sample(list(ARGS),r.choice([0,1,2,3,4,6,8])):
        g=ARGS[name]; args+=[name]+(g(r) if g else (["true"] if r.random()<0.2 else []))
    if r.random()<0.15:
        first=next(l for l in open(v) if not l.startswith("#")).split("\t"); args+=["-L",f"{first[0]}:{max(1,int(first[1])-1000)}-{int(first[1])+r.choice([0,500,100000,5000000])}"]
    subprocess.run([S+"/m2cmp.py","--tsv",S+"/ffuzz.tsv","--timeout","900",f"ff{seed}_{k:04d}","FilterMutectCalls"]+args)
