import pysam, os, sys, glob
pysam.set_verbosity(0)
ROOT="/home/user/ref/gatk-src/src/test/resources"; X="/home/user/data/extra/gatk-lfs"
T=ROOT+"/org/broadinstitute/hellbender/tools"
refs={"b37_20_21":"/home/user/data/human_g1k_v37.20.21.fasta","hg19":X+"/Homo_sapiens_assembly19.fasta.gz","hg38":X+"/Homo_sapiens_assembly38.fasta.gz","hg38_20_21":X+"/Homo_sapiens_assembly38.20.21.fasta","mt":T+"/mutect/mito/Homo_sapiens_assembly38.mt_only.fasta"}
for d in glob.glob(ROOT+"/**/*.fasta",recursive=True)+glob.glob(ROOT+"/**/*.fa",recursive=True):
    if os.path.exists(d+".fai") and os.path.getsize(d)>300 and not open(d,"rb").read(8).startswith(b"version"): refs.setdefault(os.path.relpath(d,ROOT),d)
rd={}
for k,p in refs.items():
    try: rd[k]={l.split("\t")[0]:int(l.split("\t")[1]) for l in open(p+".fai")}
    except Exception as e: pass
out=open("bams.tsv","w")
files=[f for pat in ("*.bam","*.cram","*.sam") for f in glob.glob(ROOT+"/**/"+pat,recursive=True)]+[f for pat in ("*.bam","*.cram") for f in glob.glob(X+"/**/"+pat,recursive=True)]
for f in sorted(files):
    if os.path.getsize(f)<400: continue
    try:
        a=pysam.AlignmentFile(f,check_sq=False); h=a.header.to_dict()
    except Exception as e: print("unreadable",f,str(e)[:60]); continue
    sq={s['SN']:s['LN'] for s in h.get('SQ',[])}
    if not sq: continue
    sms=sorted(set(r.get('SM','') for r in h.get('RG',[])))
    idx=any(os.path.exists(p) for p in (f+".bai",f[:-4]+".bai",f+".crai",f+".csi"))
    used=set(); n=0
    try:
        for r in a.fetch(until_eof=True):
            n+=1
            if not r.is_unmapped: used.add(r.reference_name)
            if n>=3000000: break
    except Exception as e: print("readerr",f,str(e)[:80]); continue
    # exact dictionary match preferred, else superset containing used contigs with same lengths
    cands=[k for k,d in rd.items() if all(c in d and d[c]==sq[c] for c in used)] if used else []
    exact=[k for k in cands if list(rd[k].items())==list(sq.items())]
    out.write("\t".join([f,str(n),str(len(sq)),",".join(sms),str(int(idx)),",".join(sorted(used))[:60],",".join(exact) or "-",",".join(cands[:4]) or "-",h.get('HD',{}).get('SO','?')])+"\n")
print("done")
