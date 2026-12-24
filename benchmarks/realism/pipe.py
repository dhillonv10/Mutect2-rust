#!/usr/bin/env python3
"""pipe.py NAME WHO(gatk|rust) NSHARDS : whole somatic workflow on a tumour/normal pair:
Mutect2 (--f1r2-tar-gz, germline resource) per shard -> concatenate VCFs -> MergeMutectStats -> LearnReadOrientationModel
-> GetPileupSummaries (tumour, normal) -> CalculateContamination (+segments) -> FilterMutectCalls.  Outputs in pipe/NAME.WHO.N/ ."""
import sys, os, subprocess, time
S=os.path.dirname(os.path.abspath(__file__)); D="/home/user/data"; JAR="/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar"
RS=os.environ.get("M2RS","/home/user/wt/realism/target/release/mutect2-rs"); R=D+"/human_g1k_v37.20.21.fasta"; G=D+"/very-small-gnomad.vcf"
CFG={"hcc":dict(t=D+"/hcc/HCC1143.20_21.bam",n=D+"/hcc/HCC1143_normal.20_21.bam",normal="HCC1143_BL",contigs=[("20",63025520),("21",48129895)]),
     "dream4":dict(t=D+"/tumor_4.bam",n=D+"/normal_4.bam",normal="synthetic.challenge.set4.normal",contigs=[("20",63025520)])}
name,who,ns=sys.argv[1],sys.argv[2],int(sys.argv[3]); c=CFG[name]; O=f"{S}/pipe/{name}.{who}.{ns}"; os.makedirs(O,exist_ok=True)
def run(tool,*args):
    cmd=(["java","-Xmx6g","-jar",JAR,tool] if who=="gatk" else [RS,tool])+list(args)
    if who=="rust" and tool=="Mutect2": cmd+=["--threads","4"]
    t=time.time(); p=subprocess.run(cmd,capture_output=True,text=True)
    if p.returncode!=0: print("FAILED",tool,p.stderr[-800:]); sys.exit(1)
    return time.time()-t
total=sum(l for _,l in c["contigs"]); per=-(-total//ns); shards=[]; cur=[]; room=per
for ctg,ln in c["contigs"]:
    s=1
    while s<=ln:
        e=min(ln,s+room-1); cur.append(f"{ctg}:{s}-{e}"); room-=e-s+1; s=e+1
        if room==0: shards.append(cur); cur=[]; room=per
if cur: shards.append(cur)
tm=0; vcfs=[]
for i,sh in enumerate(shards):
    v=f"{O}/s{i}.vcf"; vcfs.append(v)
    if not os.path.exists(v+".done"):
        tm+=run("Mutect2","-R",R,"-I",c["t"],"-I",c["n"],"-normal",c["normal"],"--germline-resource",G,"--f1r2-tar-gz",f"{O}/s{i}.f1r2.tar.gz","-O",v,*sum((["-L",x] for x in sh),[]))
        open(v+".done","w").close()
hdr=[l for l in open(vcfs[0]) if l.startswith("#")]
with open(f"{O}/unfiltered.vcf","w") as f:
    f.writelines(hdr)
    for v in vcfs: f.writelines(l for l in open(v) if not l.startswith("#"))
run("MergeMutectStats",*sum((["-stats",v+".stats"] for v in vcfs),[]),"-O",f"{O}/unfiltered.vcf.stats")
run("LearnReadOrientationModel",*sum((["-I",f"{O}/s{i}.f1r2.tar.gz"] for i in range(len(shards))),[]),"-O",f"{O}/priors.tar.gz")
run("GetPileupSummaries","-R",R,"-I",c["t"],"-V",G,"-L",G,"-O",f"{O}/t.pileups.table")
run("GetPileupSummaries","-R",R,"-I",c["n"],"-V",G,"-L",G,"-O",f"{O}/n.pileups.table")
run("CalculateContamination","-I",f"{O}/t.pileups.table","-matched",f"{O}/n.pileups.table","-O",f"{O}/contamination.table","--tumor-segmentation",f"{O}/segments.table")
run("FilterMutectCalls","-R",R,"-V",f"{O}/unfiltered.vcf","--contamination-table",f"{O}/contamination.table","--tumor-segmentation",f"{O}/segments.table","--orientation-bias-artifact-priors",f"{O}/priors.tar.gz","-O",f"{O}/filtered.vcf")
print(f"PIPE {name} {who} shards={len(shards)} mutect2_seconds={tm:.0f} done")
