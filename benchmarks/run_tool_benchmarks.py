#!/usr/bin/env python3
"""Benchmarks of everything beyond the default caller path: the companion tools, the Mutect2 modes, and the tools of
the surrounding workflows (DRAGstr, workflow utilities, GenomicsDB, Funcotator; group "wtool").

Every configuration is run with real GATK 4.6.1.0 (java -Xmx8g) and with mutect2-rs on the same arguments; one row
per run goes to benchmarks/results/tools_runs.tsv (wall/user/sys time, peak RSS, output size, identity with GATK's
output). Inputs that a tool needs from an earlier step (unfiltered calls, F1R2 counts, pileup tables, a BWA index
image, a multi-sample VCF of normals) are made with GATK once, untimed, and given to both programs.
Figures and tables: benchmarks/make_tool_figures.py.

usage: run_tool_benchmarks.py [--reps N] [--only LABEL[,LABEL]] [--tools gatk,rust] [--threads 1,4]
Runs already present in tools_runs.tsv (same label, tool, threads, rep) are skipped, so the script can be resumed.
"""
import argparse, csv, datetime, os, re, shutil, subprocess, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
D = os.environ.get("M2_DATA", "/home/user/data")
GATK_JAR = os.environ.get("GATK_JAR", "/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar")
GATK_SRC = os.environ.get("GATK_SRC", "/home/user/ref/gatk-src")
RUST = os.environ.get("M2RS", os.path.join(ROOT, "target/release/mutect2-rs"))
OUT = os.environ.get("M2_TOOLBENCH_OUT", "/home/user/bench/tools"); PREP = os.path.join(OUT, "prep")
RES = os.path.join(HERE, "results"); TSV = os.path.join(RES, "tools_runs.tsv")
REF = f"{D}/human_g1k_v37.20.21.fasta"; GNOMAD = f"{D}/very-small-gnomad.vcf"
HG38 = f"{D}/extra/gatk-lfs/Homo_sapiens_assembly38.fasta.gz"
MT_REF = f"{GATK_SRC}/src/test/resources/org/broadinstitute/hellbender/tools/mutect/mito/Homo_sapiens_assembly38.mt_only.fasta"
FUNCO_DS = os.environ.get("FUNCO_DS", f"{D}/extra/funco_ds_full")   # GENCODE v19 + XSV + gnomAD sources, with GATK's index files
HCC_T, HCC_N = f"{D}/hcc/HCC1143.20_21.bam", f"{D}/hcc/HCC1143_normal.20_21.bam"
WGS = f"{D}/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam"; WEX = f"{D}/NexPond-377866.NA12878.WEX.20.21.with.unmapped.bam"
NORMALS = {1: "synthetic.challenge.set1.normal", 2: "synthetic.challenge.set2.normal", 3: "G15512.prenormal.sorted", 4: "synthetic.challenge.set4.normal"}
COLS = ["timestamp", "label", "group", "name", "dataset", "tool", "threads", "rep", "rc", "wall_s", "user_s", "sys_s", "maxrss_mb", "records", "identical_to_gatk", "compared"]

def gatk(*args, log):
    """untimed GATK step of the input preparation"""
    with open(log, "w") as lf:
        if subprocess.run(["java", "-Xmx8g", "-jar", GATK_JAR, *args], stdout=lf, stderr=lf).returncode != 0: sys.exit(f"GATK preparation step failed, see {log}")

def prep(name, *args, out=None):
    """make PREP/<name> with one GATK command unless it exists; {o} in args is the output path"""
    o = os.path.join(PREP, name)
    if not os.path.exists(o + ".done"):
        print(f"prepare {name}", flush=True); gatk(*[a.replace("{o}", o) for a in args], log=o + ".log"); open(o + ".done", "w").close()
    return o

def prepare():
    os.makedirs(PREP, exist_ok=True); P = {}
    TN = ["-I", HCC_T, "-I", HCC_N, "-normal", "HCC1143_BL", "-L", "20", "-L", "21"]
    P["hcc_unf"] = prep("hcc_tn.vcf", "Mutect2", "-R", REF, *TN, "--f1r2-tar-gz", PREP + "/hcc_tn.f1r2.tar.gz", "-O", "{o}"); P["hcc_f1r2"] = PREP + "/hcc_tn.f1r2.tar.gz"
    P["hcc_t_pile"] = prep("hcc_t.pileups.table", "GetPileupSummaries", "-I", HCC_T, "-V", GNOMAD, "-L", GNOMAD, "-O", "{o}")
    P["hcc_n_pile"] = prep("hcc_n.pileups.table", "GetPileupSummaries", "-I", HCC_N, "-V", GNOMAD, "-L", GNOMAD, "-O", "{o}")
    P["hcc_contam"] = prep("hcc.contamination.table", "CalculateContamination", "-I", P["hcc_t_pile"], "-matched", P["hcc_n_pile"], "-O", "{o}", "--tumor-segmentation", PREP + "/hcc.segments.table")
    P["hcc_segments"] = PREP + "/hcc.segments.table"
    P["hcc_priors"] = prep("hcc.priors.tar.gz", "LearnReadOrientationModel", "-I", P["hcc_f1r2"], "-O", "{o}")
    P["hcc_filtered"] = prep("hcc_tn.filtered.vcf", "FilterMutectCalls", "-R", REF, "-V", P["hcc_unf"], "--contamination-table", P["hcc_contam"], "--tumor-segmentation", P["hcc_segments"],
                             "--orientation-bias-artifact-priors", P["hcc_priors"], "-O", "{o}")
    P["wex_unf"] = prep("wex_to.vcf", "Mutect2", "-R", REF, "-I", WEX, "-L", "20", "-L", "21", "-O", "{o}")
    P["wex_filtered"] = prep("wex_to.filtered.vcf", "FilterMutectCalls", "-R", REF, "-V", P["wex_unf"], "-O", "{o}")
    # panel of normals input: the eight DREAM BAMs called in tumor-only mode, merged through GenomicsDB into one multi-sample VCF
    vs = []
    for i in (1, 2, 3, 4):
        for k in ("normal", "tumor"):
            vs += ["-V", prep(f"pon_{k}_{i}.vcf", "Mutect2", "-R", REF, "-I", f"{D}/{k}_{i}.bam", "--max-mnp-distance", "0", "-L", "20", "-O", "{o}")]
    ws = PREP + "/pon_ws"
    if not os.path.exists(PREP + "/pon_merged.vcf.done"):
        shutil.rmtree(ws, ignore_errors=True)
        gatk("GenomicsDBImport", "-R", REF, "-L", "20", "--genomicsdb-workspace-path", ws, *vs, "--merge-input-intervals", log=PREP + "/pon_import.log")
    P["pon_merged"] = prep("pon_merged.vcf", "SelectVariants", "-R", REF, "-V", "gendb://" + ws, "-O", "{o}")
    P["pon_ws"] = ws; P["pon_vcfs"] = vs
    # inputs of the workflow tools: an STR table, the HCC1143 calls split by contig, a bamout BAM
    P["str"] = prep("b37.str.zip", "ComposeSTRTableFile", "-R", REF, "-O", "{o}")
    P["hcc_20"] = prep("hcc_tn.20.vcf", "SelectVariants", "-V", P["hcc_unf"], "-L", "20", "-O", "{o}")
    P["hcc_21"] = prep("hcc_tn.21.vcf", "SelectVariants", "-V", P["hcc_unf"], "-L", "21", "-O", "{o}")
    P["bamout"] = prep("hcc_to.bamout.bam", "Mutect2", "-R", REF, "-I", HCC_T, "-L", "20:30000000-45000000", "-O", PREP + "/hcc_to.bamout.vcf", "--bam-output", "{o}")
    return P

def cfgs(P):
    """label, group, name (figure label), dataset, tool, args ({O} = output prefix), outputs [(kind, path)], threads for Rust (None: the tool has no thread option)"""
    c = []
    def add(label, group, name, dataset, tool, args, outs, threaded=False, reps=None):
        c.append(dict(label=label, group=group, name=name, dataset=dataset, tool=tool, args=args, outs=outs, threaded=threaded, reps=reps))
    m2 = lambda ref, *a: ["-R", ref, *a, "-O", "{O}.vcf"]
    V = [("vcf", "{O}.vcf"), ("bytes", "{O}.vcf.stats")]
    W = ["-I", WGS, "-L", "20:9999000-10230000"]; WD = "NA12878 WGS, tumor-only, 231 kb"
    add("wgs_default", "mode", "default", WD, "Mutect2", m2(REF, *W), V, True)
    add("wgs_gvcf", "mode", "-ERC GVCF", WD, "Mutect2", m2(REF, *W, "-ERC", "GVCF"), V, True)
    add("wgs_linked", "mode", "--linked-de-bruijn-graph", WD, "Mutect2", m2(REF, *W, "--linked-de-bruijn-graph"), V, True)
    add("wgs_pileup", "mode", "--pileup-detection", WD, "Mutect2", m2(REF, *W, "--pileup-detection", "--pileup-detection-enable-indel-pileup-calling"), V, True)
    add("wgs_mito", "mode", "--mitochondria-mode", WD, "Mutect2", m2(REF, *W, "--mitochondria-mode"), V, True)
    H = ["-I", HCC_T, "-L", "20:30000000-45000000"]; HD = "HCC1143 exome, tumor-only, 15 Mb"
    add("hccto_default", "mode", "default", HD, "Mutect2", m2(REF, *H), V, True)
    add("hccto_bamout", "mode", "--bam-output", HD, "Mutect2", m2(REF, *H, "--bam-output", "{O}.bam"), V + [("bam", "{O}.bam")], True)
    T = ["-I", HCC_T, "-I", HCC_N, "-normal", "HCC1143_BL", "-L", "20", "-L", "21"]; TD = "HCC1143 exome, tumor-normal, chr20+21"
    add("hcctn_default", "mode", "default", TD, "Mutect2", m2(REF, *T), V, True)
    add("hcctn_f1r2", "mode", "--f1r2-tar-gz", TD, "Mutect2", m2(REF, *T, "--f1r2-tar-gz", "{O}.f1r2.tar.gz"), V + [("tar", "{O}.f1r2.tar.gz")], True)
    M = ["-I", f"{D}/extra/gatk-lfs/mutect/highDPMTsnippet.bam", "-L", "chrM", "--mitochondria-mode", "--read-filter", "MateOnSameContigOrNoMappedMateReadFilter",
         "--read-filter", "MateUnmappedAndUnmappedReadFilter", "--annotation", "StrandBiasBySample", "--max-reads-per-alignment-start", "75", "--max-mnp-distance", "0"]
    add("chrm_mito", "mode", "--mitochondria-mode", "chrM, GATK test BAM (11,135 reads)", "Mutect2", m2(MT_REF, *M), V, True)
    F = ["-I", f"{D}/flow/input_jukebox_for_test.bam", "-L", "chr9:81149486-81177047"]; FD = "Ultima test BAM, hg38 chr9, 28 kb"
    add("flow_default", "mode", "default", FD, "Mutect2", m2(HG38, *F), V, True)
    add("flow_standard", "mode", "--flow-mode STANDARD", FD, "Mutect2", m2(HG38, *F, "--flow-mode", "STANDARD"), V, True)
    add("flow_advanced", "mode", "--flow-mode ADVANCED", FD, "Mutect2", m2(HG38, *F, "--flow-mode", "ADVANCED"), V, True)
    # ---- companion tools
    add("gps_hcc_t", "tool", "GetPileupSummaries", "HCC1143 tumor exome, chr20+21", "GetPileupSummaries", ["-I", HCC_T, "-V", GNOMAD, "-L", GNOMAD, "-O", "{O}.table"], [("bytes", "{O}.table")])
    add("gps_wex", "tool", "GetPileupSummaries", "NA12878 exome, chr20+21", "GetPileupSummaries", ["-I", WEX, "-V", GNOMAD, "-L", GNOMAD, "-O", "{O}.table"], [("bytes", "{O}.table")])
    add("cc_hcc", "tool", "CalculateContamination", "HCC1143 tumor + matched normal", "CalculateContamination",
        ["-I", P["hcc_t_pile"], "-matched", P["hcc_n_pile"], "-O", "{O}.table", "--tumor-segmentation", "{O}.segments"], [("bytes", "{O}.table"), ("bytes", "{O}.segments")])
    add("lrom_hcc", "tool", "LearnReadOrientationModel", "HCC1143 T/N F1R2 counts", "LearnReadOrientationModel", ["-I", P["hcc_f1r2"], "-O", "{O}.tar.gz"], [("tar", "{O}.tar.gz")])
    add("pon_dream", "tool", "CreateSomaticPanelOfNormals", "8 DREAM samples, 5,396 sites", "CreateSomaticPanelOfNormals", ["-R", REF, "-V", P["pon_merged"], "-O", "{O}.vcf"], [("vcf", "{O}.vcf")])
    add("fmc_hcc", "tool", "FilterMutectCalls", "HCC1143 T/N, priors + contamination", "FilterMutectCalls",
        ["-R", REF, "-V", P["hcc_unf"], "--contamination-table", P["hcc_contam"], "--tumor-segmentation", P["hcc_segments"], "--orientation-bias-artifact-priors", P["hcc_priors"], "-O", "{O}.vcf"],
        [("vcf", "{O}.vcf"), ("bytes", "{O}.vcf.filteringStats.tsv")])
    add("fmc_wex", "tool", "FilterMutectCalls", "NA12878 exome tumor-only, 9,086 records", "FilterMutectCalls", ["-R", REF, "-V", P["wex_unf"], "-O", "{O}.vcf"],
        [("vcf", "{O}.vcf"), ("bytes", "{O}.vcf.filteringStats.tsv")])
    img = OUT + "/bwa_image.gatk.r0.img"
    add("bwa_image", "tool", "BwaMemIndexImageCreator", "b37 chr20+21 (111 Mb)", "BwaMemIndexImageCreator", ["-I", REF, "-O", "{O}.img"], [], reps=1)
    add("faa_hcc", "tool", "FilterAlignmentArtifacts", "HCC1143 T/N filtered calls", "FilterAlignmentArtifacts",
        ["-R", REF, "-V", P["hcc_filtered"], "-I", HCC_T, "--bwa-mem-index-image", img, "-O", "{O}.vcf"], [("vcf", "{O}.vcf")])
    add("faa_wex", "tool", "FilterAlignmentArtifacts", "NA12878 exome filtered calls", "FilterAlignmentArtifacts",
        ["-R", REF, "-V", P["wex_filtered"], "-I", WEX, "--bwa-mem-index-image", img, "-O", "{O}.vcf"], [("vcf", "{O}.vcf")])
    # ---- tools of the workflows around the caller (stages 8-12)
    def wt(label, name, dataset, tool, args, outs, threaded=False): add(label, "wtool", name, dataset, tool, args, outs, threaded)
    wt("str_b37", "ComposeSTRTableFile", "b37 chr20+21 (111 Mb)", "ComposeSTRTableFile", ["-R", REF, "-O", "{O}.zip"], [("zip", "{O}.zip")])
    wt("dragstr_wgs", "CalibrateDragstrModel", "NA12878 WGS, chr20+21", "CalibrateDragstrModel", ["-R", REF, "-I", WGS, "-str", P["str"], "-O", "{O}.txt"], [("params", "{O}.txt")])
    wt("split_b37", "SplitIntervals", "chr20+21 into 50 lists", "SplitIntervals", ["-R", REF, "-L", "20", "-L", "21", "-scatter", "50", "-O", "{O}.intervals"], [("dir", "{O}.intervals")])
    wt("gsn_hcc", "GetSampleName", "HCC1143 tumor BAM", "GetSampleName", ["-I", HCC_T, "-O", "{O}.txt", "-encode"], [("bytes", "{O}.txt")])
    wt("mergevcfs_hcc", "MergeVcfs", "HCC1143 calls, 2 shards", "MergeVcfs", ["-I", P["hcc_20"], "-I", P["hcc_21"], "-O", "{O}.vcf"], [("vcf", "{O}.vcf")])
    wt("gatherbam_wex", "GatherBamFiles", "NA12878 exome BAM (135 MB) + bamout BAM", "GatherBamFiles", ["-I", WEX, "-I", P["bamout"], "-O", "{O}.bam", "-R", REF], [("bam", "{O}.bam")])
    wt("sortsam_wex", "SortSam", "NA12878 exome BAM (135 MB)", "SortSam", ["-I", WEX, "-O", "{O}.bam", "--SORT_ORDER", "coordinate", "-VALIDATION_STRINGENCY", "LENIENT"], [("bam", "{O}.bam")])
    wt("bamindex_wex", "BuildBamIndex", "NA12878 exome BAM (135 MB)", "BuildBamIndex", ["-I", WEX, "-O", "{O}.bai", "-VALIDATION_STRINGENCY", "LENIENT"], [("bytes", "{O}.bai")])
    wt("vf_wex", "VariantFiltration", "NA12878 exome calls, 9,086 records", "VariantFiltration",
       ["-V", P["wex_unf"], "-O", "{O}.vcf", "--filter-expression", "DP < 20", "--filter-name", "lowDP", "--filter-expression", "TLOD < 6.3", "--filter-name", "lowTLOD"], [("vcf", "{O}.vcf")])
    wt("latv_wex", "LeftAlignAndTrimVariants", "NA12878 exome calls, 9,086 records", "LeftAlignAndTrimVariants",
       ["-R", REF, "-V", P["wex_unf"], "-O", "{O}.vcf", "--split-multi-allelics", "--dont-trim-alleles", "--keep-original-ac"], [("vcf", "{O}.vcf")])
    wt("sv_gnomad", "SelectVariants", "gnomAD subset, common biallelic SNPs", "SelectVariants",
       ["-V", GNOMAD, "-select-type", "SNP", "-restrict-alleles-to", "BIALLELIC", "-select", "AF > 0.05", "-O", "{O}.vcf"], [("vcf", "{O}.vcf")])
    wt("gdbimport_dream", "GenomicsDBImport", "8 DREAM samples, chr20", "GenomicsDBImport",
       ["-R", REF, "-L", "20", "--genomicsdb-workspace-path", "{O}.ws", *P["pon_vcfs"], "--merge-input-intervals", "--overwrite-existing-genomicsdb-workspace"], [("gendb", "{O}.ws")])
    wt("pon_gendb", "CreateSomaticPanelOfNormals", "gendb:// workspace, 8 DREAM samples", "CreateSomaticPanelOfNormals", ["-R", REF, "-V", "gendb://" + P["pon_ws"], "-O", "{O}.vcf"], [("vcf", "{O}.vcf")])
    FA = ["-R", REF, "-V", P["wex_unf"], "--data-sources-path", FUNCO_DS, "--ref-version", "hg19", "--force-b37-to-hg19-reference-contig-conversion", "--disable-sequence-dictionary-validation"]
    wt("funco_vcf", "Funcotator (VCF)", "NA12878 exome calls, GENCODE v19", "Funcotator", [*FA, "--output-file-format", "VCF", "-O", "{O}.vcf"], [("vcf", "{O}.vcf")])
    wt("funco_maf", "Funcotator (MAF)", "NA12878 exome calls, GENCODE v19", "Funcotator", [*FA, "--output-file-format", "MAF", "-O", "{O}.maf"], [("maf", "{O}.maf")])
    return c

def timed(label, cmd, log):
    with open(log, "w") as lf:
        p = subprocess.run([sys.executable, os.path.join(HERE, "timecmd.py"), label] + cmd, stdout=lf, stderr=subprocess.PIPE, text=True)
    t = {}
    for line in p.stderr.splitlines():
        if line.startswith("TIMING"):
            for kv in line.split("\t")[2:]:
                k, v = kv.split("="); t[k] = float(v)
    with open(log, "a") as lf: lf.write(p.stderr)
    return t

def same(kind, a, b):
    if kind == "vcf": return [l for l in open(a) if not l.startswith("##")] == [l for l in open(b) if not l.startswith("##")]
    if kind == "bytes": return open(a, "rb").read() == open(b, "rb").read()
    if kind == "dir":
        fa, fb = sorted(os.listdir(a)), sorted(os.listdir(b))
        return fa == fb and all(open(os.path.join(a, f), "rb").read() == open(os.path.join(b, f), "rb").read() for f in fa)
    if kind == "params":   # DRAGstr parameter file: all but the comment line with the command line
        return [l for l in open(a) if not l.startswith("# commandLine")] == [l for l in open(b) if not l.startswith("# commandLine")]
    if kind == "maf":      # all but the command-line header line; the date of the Funcotator line masked
        f = lambda p: [re.sub(r"\| Date [0-9T]* \|", "| Date |", l) for l in open(p) if not (l.startswith("## ") and "CommandLine=" in l.split("<")[0])]
        return f(a) == f(b)
    if kind == "zip":      # STR table: every member; summary.txt without its command line (the zip itself carries time stamps)
        za, zb = zipfile.ZipFile(a), zipfile.ZipFile(b)
        if za.namelist() != zb.namelist(): return False
        f = lambda n, d: b"\n".join(l for l in d.split(b"\n") if not l.startswith(b"# commandLine = ")) if n == "summary.txt" else d
        return all(f(n, za.read(n)) == f(n, zb.read(n)) for n in za.namelist())
    if kind == "gendb":    # GATK reads both workspaces: the exported VCFs must be equal
        v = []
        for w in (a, b):
            o = w + ".export.vcf"
            if not os.path.exists(o): gatk("SelectVariants", "-R", REF, "-V", "gendb://" + w, "-O", o, log=o + ".log")
            v.append([l for l in open(o) if not l.startswith("##")])
        return v[0] == v[1]
    # tar: member names and contents, F1R2 alt histograms up to column order; bam: header without @PG and every decoded record
    return subprocess.run([sys.executable, os.path.join(HERE, "realism", "sidecmp.py"), kind, a, b], capture_output=True).returncode == 0

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=3); ap.add_argument("--only"); ap.add_argument("--tools", default="gatk,rust"); ap.add_argument("--threads", default="1,4")
    a = ap.parse_args(); os.makedirs(OUT, exist_ok=True); os.makedirs(RES, exist_ok=True)
    if not os.path.exists(TSV): open(TSV, "w").write("\t".join(COLS) + "\n")
    done = {(r["label"], r["tool"], r["threads"], r["rep"]) for r in csv.DictReader(open(TSV), delimiter="\t")}
    only = set(a.only.split(",")) if a.only else None
    for c in cfgs(prepare()):
        L = c["label"]
        if only and L not in only: continue
        reps = c["reps"] or a.reps; runs = []
        if "gatk" in a.tools: runs += [("gatk", "default", r) for r in range(reps)]
        if "rust" in a.tools: runs += [("rust", t if c["threaded"] else "default", r) for t in (a.threads.split(",") if c["threaded"] else ["default"]) for r in range(reps)]
        for tool, th, rep in runs:
            if (L, tool, th, str(rep)) in done: continue
            O = f"{OUT}/{L}.{tool}.r{rep}" if tool == "gatk" else f"{OUT}/{L}.rust.t{th}.r{rep}"
            args = [x.replace("{O}", O) for x in c["args"]]
            if tool == "gatk": cmd = ["java", "-Xmx8g", "-jar", GATK_JAR, c["tool"]] + args
            else: cmd = [RUST, c["tool"]] + args + (["--threads", th] if c["threaded"] else [])
            row = dict(timestamp=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), label=L, group=c["group"], name=c["name"], dataset=c["dataset"], tool=tool, threads=th, rep=rep)
            t = timed(L, cmd, O + ".log")
            row.update(rc=int(t.get("rc", -1)), wall_s=t.get("wall"), user_s=t.get("user"), sys_s=t.get("sys"), maxrss_mb=t.get("maxrss_mb"))
            outs = [(k, p.replace("{O}", O)) for k, p in c["outs"]]
            if row["rc"] == 0 and outs:
                if outs[0][0] == "vcf": row["records"] = sum(1 for l in open(outs[0][1]) if not l.startswith("#"))
                elif outs[0][1].endswith(".table"): row["records"] = sum(1 for l in open(outs[0][1]) if not l.startswith("#")) - 1
                if tool == "rust":   # compare every output with GATK's first replicate
                    G = f"{OUT}/{L}.gatk.r0"; g = [(k, p.replace("{O}", G)) for k, p in c["outs"]]
                    if all(os.path.exists(p) for _, p in g):
                        row["identical_to_gatk"] = int(all(same(k, gp, rp) for (k, gp), (_, rp) in zip(g, outs))); row["compared"] = "+".join(k for k, _ in outs)
            open(TSV, "a").write("\t".join("" if row.get(k) is None else str(row.get(k)) for k in COLS) + "\n")
            print("\t".join(f"{k}={row.get(k)}" for k in ("label", "tool", "threads", "rep", "rc", "wall_s", "maxrss_mb", "records", "identical_to_gatk")), flush=True)
            for k, p in outs:   # keep GATK replicate 0 (inputs of later steps and the comparison); drop the other large side files
                if k == "bam" and not (tool == "gatk" and rep == 0) and os.path.exists(p): os.remove(p)
                if k == "gendb" and rep != 0: shutil.rmtree(p, ignore_errors=True)
main()
