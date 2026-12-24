#!/usr/bin/env python3
"""fuzz.py SEED N [tsv]: random datasets x random small regions x random argument combinations; GATK vs mutect2-rs (m2cmp.py),
then mutect2-rs again with another thread count (must be byte-identical to its first run)."""
import sys, os, random, subprocess, pysam, json
pysam.set_verbosity(0)
S=os.path.dirname(os.path.abspath(__file__)); D="/home/user/data"; X=D+"/extra"; T="/home/user/ref/gatk-src/src/test/resources/org/broadinstitute/hellbender/tools"
RS=os.environ.get("M2RS","/home/user/wt/realism/target/release/mutect2-rs")
B37=D+"/human_g1k_v37.20.21.fasta"; HG38=X+"/gatk-lfs/Homo_sapiens_assembly38.fasta.gz"; MT=T+"/mutect/mito/Homo_sapiens_assembly38.mt_only.fasta"
G=D+"/very-small-gnomad.vcf"; H=X+"/gatk-best-practices-hg38"
N={1:"synthetic.challenge.set1.normal",2:"synthetic.challenge.set2.normal",3:"G15512.prenormal.sorted",4:"synthetic.challenge.set4.normal"}
DS={}
for i in range(1,5):
    DS[f"tn{i}"]=dict(ref=B37,bams=[f"{D}/tumor_{i}.bam",f"{D}/normal_{i}.bam"],normal=[N[i]],res=G,w=3)
    DS[f"to{i}"]=dict(ref=B37,bams=[f"{D}/tumor_{i}.bam"],normal=[],res=G,w=2)
DS["multi34"]=dict(ref=B37,bams=[f"{D}/tumor_3.bam",f"{D}/tumor_4.bam",f"{D}/normal_3.bam"],normal=[N[3]],res=G,w=2)
DS["wgs"]=dict(ref=B37,bams=[D+"/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam"],normal=[],res=G,w=5)
DS["wex"]=dict(ref=B37,bams=[D+"/NexPond-377866.NA12878.WEX.20.21.with.unmapped.bam"],normal=[],res=G,w=4)
DS["hcc_tn"]=dict(ref=B37,bams=[D+"/hcc/HCC1143.20_21.bam",D+"/hcc/HCC1143_normal.20_21.bam"],normal=["HCC1143_BL"],res=G,w=5)
DS["hcc_to"]=dict(ref=B37,bams=[D+"/hcc/HCC1143.20_21.bam"],normal=[],res=G,w=2)
DS["mito"]=dict(ref=MT,bams=[T+"/mutect/mito/NA12878.bam"],normal=[],res=None,w=2)
DS["hapmap"]=dict(ref=B37,bams=[T+"/read_orientation_filter/hapmap-20-plex-chr-20-21-read-orientation.bam"],normal=[],res=G,w=1)
DS["hg38_tn"]=dict(ref=HG38,bams=[H+"/hcc1143_T.slice.bam",H+"/hcc1143_N.slice.bam"],normal=["HCC1143_normal"],res=H+"/af-only-gnomad.hg38.vcf.gz",w=4,maxw=4000)
DS["hg38_multi"]=dict(ref=HG38,bams=[X+"/gatk-lfs/multiSampleSubsetted.bam"],normal=["NA12891","NA12892"],res=H+"/af-only-gnomad.hg38.vcf.gz",w=2)
def anchors(bam):
    c=S+"/anchors_"+os.path.basename(bam)+".json"
    if os.path.exists(c): return json.load(open(c))
    a=pysam.AlignmentFile(bam); out=[]; st=[s for s in a.get_index_statistics() if s.mapped>0]
    for s in st:
        step=max(1,s.mapped//max(1,min(400,s.mapped//50)))
        for i,r in enumerate(a.fetch(s.contig)):
            if i%step==0: out.append((s.contig,r.reference_start+1,a.get_reference_length(s.contig)))
    json.dump(out,open(c,"w")); return out
F=lambda *v: (lambda r: [str(r.choice(v))])
ARGS={ # name -> value generator (None = flag)
 "--tumor-lod-to-emit":F(0,2,3,5,10),"--normal-lod":F(0,1,2.2,5),"--af-of-alleles-not-in-resource":F(1e-6,1e-3,0.01),"--max-mnp-distance":F(0,1,2,5),
 "--allele-informative-reads-overlap-margin":F(0,2,10),"--phred-scaled-global-read-mismapping-rate":F(20,45,60),"--initial-tumor-lod":F(0,1,2,4),"--max-population-af":F(0.001,0.01,0.5),
 "--active-probability-threshold":F(0.001,0.002,0.01,0.1),"--max-prob-propagation-distance":F(0,10,50,100),"--min-assembly-region-size":F(1,50,100),"--max-assembly-region-size":F(100,300,500),
 "--assembly-region-padding":F(0,50,100,200),"--force-active":None,"--max-reads-per-alignment-start":F(0,5,20,50),"--downsampling-stride":F(1,5,20),"--max-suspicious-reads-per-alignment-start":F(0,5),
 "--callable-depth":F(5,10,30),"--base-qual-correction-factor":F(0,5,10),"--pcr-snv-qual":F(20,40),"--pcr-indel-qual":F(20,40),"--ignore-itr-artifacts":None,"--minimum-mapping-quality":F(0,10,20,30),
 "--min-read-length":F(10,30,76),"--kmer-size":F(10,15,25,31),"--dont-increase-kmer-sizes-for-cycles":None,"--allow-non-unique-kmers-in-ref":None,"--max-num-haplotypes-in-population":F(8,32,128),
 "--min-dangling-branch-length":F(2,4,8),"--recover-all-dangling-branches":None,"--disable-adaptive-pruning":None,"--min-pruning":F(1,2,4),"--adaptive-pruning-initial-error-rate":F(0.0005,0.001,0.01),
 "--pruning-lod-threshold":F(1.0,2.302585092994046,4),"--pruning-seeding-lod-threshold":F(5,9.210340371976184),"--max-unpruned-variants":F(50,100,200),"--min-base-quality-score":F(6,10,20),
 "--dont-use-soft-clipped-bases":None,"--smith-waterman-dangling-end-match-value":F(10,25),"--smith-waterman-haplotype-to-reference-gap-open-penalty":F(-260,-100),"--smith-waterman-read-to-haplotype-mismatch-penalty":F(-15,-5),
 "--linked-de-bruijn-graph":None,"--pileup-detection":None,"--soft-clip-low-quality-ends":None,"--native-pair-hmm-use-double-precision":None,"--enable-dynamic-read-disqualification-for-genotyping":None,
 "--enable-legacy-assembly-region-trimming":None,"--pair-hmm-implementation":F("LOGLESS_CACHING","AVX_LOGLESS_CACHING"),"--pair-hmm-gap-continuation-penalty":F(8,10,12),
 "--pcr-indel-model":F("NONE","HOSTILE","AGGRESSIVE","CONSERVATIVE"),"--base-quality-score-threshold":F(6,18,25),"--disable-cap-base-qualities-to-map-quality":None,
 "--expected-mismatch-rate-for-read-disqualification":F(0.01,0.02,0.05),"--independent-mates":None,"--mitochondria-mode":None,"--genotype-germline-sites":None,"--genotype-pon-sites":None,
 "--emit-ref-confidence":F("GVCF","BP_RESOLUTION"),"--annotation":F("AS_StrandBiasMutectAnnotation","BaseQualityHistogram","OriginalAlignment","StrandBiasBySample","ReferenceBases","UniqueAltReadCount","AssemblyComplexity","CountNs","GcContent","TandemRepeat","ChromosomeCounts","MappingQualityZero","FragmentDepthPerAlleleBySample","AlleleFraction","Coverage","ReadPosRankSumTest","AS_FisherStrand","HaplotypeFilteringAnnotation","OrientationBiasReadCounts"),
 "--annotation-group":F("StandardAnnotation","AS_StandardAnnotation","StandardHCAnnotation","AlleleSpecificAnnotation"),"--annotations-to-exclude":F("Coverage","TandemRepeat","StrandBiasBySample","BaseQuality","FragmentLength","MappingQuality","ReadPosition"),
 "--disable-read-filter":F("NotDuplicateReadFilter","MappingQualityAvailableReadFilter","MappingQualityNotZeroReadFilter","PassesVendorQualityCheckReadFilter","NonChimericOriginalAlignmentReadFilter","NotSecondaryAlignmentReadFilter","GoodCigarReadFilter","WellformedReadFilter","ReadLengthReadFilter"),
 "--read-filter":F("PairedReadFilter","ProperlyPairedReadFilter","FirstOfPairReadFilter","NotSupplementaryAlignmentReadFilter","OverclippedReadFilter","MateOnSameContigOrNoMappedMateReadFilter","NonZeroFragmentLengthReadFilter","AmbiguousBaseReadFilter","MateDifferentStrandReadFilter"),
 "--interval-padding":F(0,50,200),"--padding-around-indels":F(20,75,150),"--padding-around-snps":F(5,20,50),"--padding-around-strs":F(20,75),"--f1r2-min-bq":F(10,20,30),
 "--minimum-allele-fraction":F(0.0,0.01,0.05),"--interval-merging-rule":F("ALL","OVERLAPPING_ONLY"),"--pileup-detection-enable-indel-pileup-calling":None,"--error-correct-reads":None,
 "--disable-tool-default-read-filters":None,"--disable-symmetric-hmm-normalizing":None,"--num-pruning-samples":F(1,2),"--override-fragment-softclip-check":None,"--max-read-length":F(100,150,10000),"--maximum-mapping-quality":F(50,59,60),
}
def main():
    seed=int(sys.argv[1]); n=int(sys.argv[2]); tsv=sys.argv[3] if len(sys.argv)>3 else S+"/fuzz.tsv"
    names=list(DS); weights=[DS[k]["w"] for k in names]
    for k in range(n):
        r=random.Random(seed*100003+k); dn=r.choices(names,weights)[0]; d=DS[dn]; a=anchors(d["bams"][0])
        args=["-R",d["ref"]]
        for b in d["bams"]: args+=["-I",b]
        for s in d["normal"]: args+=["-normal",s]
        for _ in range(r.choice([1,1,1,2,3])):
            c,p,ln=r.choice(a); w=r.choice([300,1000,3000,8000,d.get("maxw",20000)]); w=min(w,d.get("maxw",w)); s=max(1,p-r.randint(0,w)); e=min(ln,s+w)
            args+=["-L",f"{c}:{s}-{e}" if r.random()<0.9 else f"{c}:{s}"]
        if d["res"]:
            if r.random()<0.4: args+=["--germline-resource",d["res"]]
            if r.random()<0.2: args+=["--panel-of-normals",d["res"]]
            if r.random()<0.15 and d["res"]==G: args+=["--alleles",d["res"]]
        side=[]
        if r.random()<0.12: args+=["--f1r2-tar-gz","{OUT}.f1r2.tar.gz"]; side.append(("tar",".f1r2.tar.gz"))
        if r.random()<0.12: args+=["--bam-output","{OUT}.bo.bam"]; side.append(("bam",".bo.bam"))
        for name in r.sample(list(ARGS),r.choice([0,1,1,2,2,3,4,6])):
            g=ARGS[name]
            if g is None: args+=[name]+(["true"] if r.random()<0.15 else [])
            else: args+=[name]+g(r)
        t1=r.choice([1,2,3,4]); t2=r.choice([x for x in [1,2,3,4,7] if x!=t1]); lab=f"fz{seed}_{k:04d}_{dn}"
        subprocess.run([S+"/m2cmp.py","--tsv",tsv,"--threads",str(t1),"--timeout","1800",lab,"Mutect2"]+args)
        o1=f"{S}/out/{lab}.rust.vcf"
        if os.path.exists(o1):
            o2=f"{S}/out/{lab}.rust_t{t2}.vcf"; a2=[x.replace("{OUT}",f"{S}/out/{lab}.rust_t{t2}") for x in args]
            p=subprocess.run([RS,"Mutect2"]+a2+["-O",o2,"--threads",str(t2)],capture_output=True)
            strip=lambda f:[l for l in open(f,"rb").read().split(b"\n") if not l.startswith(b"##Mutect2RsCommandLine")]
            same=p.returncode==0 and strip(o1)==strip(o2) and open(o1+".stats","rb").read()==open(o2+".stats","rb").read()
            notes=[]
            for kind,sfx in side:
                q=subprocess.run([S+"/sidecmp.py",kind,f"{S}/out/{lab}.gatk{sfx}",f"{S}/out/{lab}.rust{sfx}"],capture_output=True,text=True).stdout.strip().split("\n")[-1]
                notes.append(q)
                q2=subprocess.run([S+"/sidecmp.py",kind,f"{S}/out/{lab}.rust{sfx}",f"{S}/out/{lab}.rust_t{t2}{sfx}"],capture_output=True,text=True).stdout.strip().split("\n")[-1]
                if "IDENTICAL" not in q2: same=False
            line=f"{lab}\tthreads:{t1}v{t2}\t{'IDENTICAL' if same else 'THREAD_DIFF'}\t\t\t\t{'; '.join(notes)}\t\n"
            open(tsv,"a").write(line); print("   threads",t1,t2,"same" if same else "THREAD_DIFF"," | ".join(notes),flush=True)
            for f in os.listdir(S+"/out"):
                if f.startswith(lab) and (f.endswith(".bam") or f.endswith(".bai") or "rust_t" in f or f.endswith(".idx")): os.remove(S+"/out/"+f)
main()
