#!/usr/bin/env python3
"""Benchmark + concordance harness: runs real GATK Mutect2 and mutect2-rs on the same inputs and appends one row
per run to benchmarks/results/runs.tsv (timings, memory, record counts, byte-identity vs GATK, accuracy vs truth,
per-stage breakdown). Figures in the README are generated from that file by benchmarks/make_figures.py.

usage: run_benchmarks.py [--reps N] [--only LABEL[,LABEL]] [--tools gatk,rust] [--threads 1,2,4] [--tag TAG]
"""
import argparse, json, os, platform, subprocess, sys, time, datetime
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from vcfutil import read_vcf, read_masks, masked, trim
D = os.environ.get("M2_DATA", "/home/user/data")
GATK_JAR = os.environ.get("GATK_JAR", "/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar")
RUST = os.path.join(ROOT, "target/release/mutect2-rs")
REF = f"{D}/human_g1k_v37.20.21.fasta"
OUT = os.environ.get("M2_BENCH_OUT", "/home/user/bench/runs"); os.makedirs(OUT, exist_ok=True)
RES = os.path.join(HERE, "results"); os.makedirs(RES, exist_ok=True)
NORMALS = {1: "synthetic.challenge.set1.normal", 2: "synthetic.challenge.set2.normal", 3: "G15512.prenormal.sorted", 4: "synthetic.challenge.set4.normal"}

def cfgs():
    c = []
    for i in (1, 2, 3, 4):
        c.append(dict(label=f"dream{i}_tn", dataset=f"DREAM {i}", mode="tumor-normal", truth=i,
                      args=["-I", f"{D}/tumor_{i}.bam", "-I", f"{D}/normal_{i}.bam", "-normal", NORMALS[i], "-L", "20"]))
    for i in (1, 2, 3, 4):
        c.append(dict(label=f"dream{i}_to", dataset=f"DREAM {i}", mode="tumor-only", truth=i, args=["-I", f"{D}/tumor_{i}.bam", "-L", "20"]))
    c.append(dict(label="dream4_tn_germline", dataset="DREAM 4", mode="tumor-normal + germline resource", truth=4,
                  args=["-I", f"{D}/tumor_4.bam", "-I", f"{D}/normal_4.bam", "-normal", NORMALS[4], "-L", "20", "--germline-resource", f"{D}/very-small-gnomad.vcf"]))
    c.append(dict(label="dream3_to_germline_pon", dataset="DREAM 3", mode="tumor-only + germline resource + PoN", truth=3,
                  args=["-I", f"{D}/tumor_3.bam", "-L", "20", "--germline-resource", f"{D}/very-small-gnomad.vcf", "--panel-of-normals", f"{D}/very-small-gnomad.vcf"]))
    c.append(dict(label="dream34_multi", dataset="DREAM 3+4", mode="2 tumors + 2 normals", truth=None,
                  args=["-I", f"{D}/tumor_3.bam", "-I", f"{D}/tumor_4.bam", "-I", f"{D}/normal_3.bam", "-I", f"{D}/normal_4.bam", "-normal", NORMALS[3], "-normal", NORMALS[4], "-L", "20"]))
    c.append(dict(label="dream2_tn_intervals", dataset="DREAM 2", mode="tumor-normal, 4 intervals", truth=None,
                  args=["-I", f"{D}/tumor_2.bam", "-I", f"{D}/normal_2.bam", "-normal", NORMALS[2], "-L", "20:1-10000000", "-L", "20:10000001-20000000", "-L", "20:25000000-25000500", "-L", "20:30000000-63025520"]))
    c.append(dict(label="na12878_wgs_to", dataset="NA12878 WGS", mode="tumor-only", truth=None, args=["-I", f"{D}/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam", "-L", "20:9999000-10230000"]))
    c.append(dict(label="na12878_wex_to", dataset="NA12878 exome", mode="tumor-only", truth=None, args=["-I", f"{D}/NexPond-377866.NA12878.WEX.20.21.with.unmapped.bam", "-L", "20", "-L", "21"]))
    c.append(dict(label="hcc1143_tn", dataset="HCC1143 exome", mode="tumor-normal", truth=None,
                  args=["-I", f"{D}/hcc/HCC1143.20_21.bam", "-I", f"{D}/hcc/HCC1143_normal.20_21.bam", "-normal", "HCC1143_BL", "-L", "20", "-L", "21"]))
    c.append(dict(label="hcc1143_to", dataset="HCC1143 exome", mode="tumor-only", truth=None, args=["-I", f"{D}/hcc/HCC1143.20_21.bam", "-L", "20:30000000-45000000"]))
    c.append(dict(label="hcc1143_tn_germline", dataset="HCC1143 exome", mode="tumor-normal + germline resource", truth=None,
                  args=["-I", f"{D}/hcc/HCC1143.20_21.bam", "-I", f"{D}/hcc/HCC1143_normal.20_21.bam", "-normal", "HCC1143_BL", "-L", "21", "--germline-resource", f"{D}/very-small-gnomad.vcf"]))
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

def body(path):
    return [l for l in open(path) if not l.startswith("##")]

def truth_eval(i, vcf, pass_only=False):
    masks = read_masks(f"{D}/dream/masks/mask{i}.list")
    def al(recs, po):
        o = set()
        for r in recs:
            if po and not r.passed(): continue
            for a in r.alts:
                if a == "*" or a.startswith("<"): continue
                pos, ref, alt = trim(r.pos, r.ref, a)
                if not masked(masks, r.chrom, pos, pos + len(ref) - 1): o.add((r.chrom, pos, ref, alt))
        return o
    t = al(read_vcf(f"{D}/dream/vcfs/sample_{i}.vcf")[2], False); c = al(read_vcf(vcf)[2], pass_only)
    return len(t & c), len(t - c), len(c - t)

def n_reads(args):
    import pysam
    n = 0
    for k, v in zip(args, args[1:]):
        if k == "-I": n += pysam.AlignmentFile(v).mapped
    return n

COLS = ["timestamp", "tag", "label", "dataset", "mode", "tool", "threads", "rep", "rc", "wall_s", "user_s", "sys_s", "maxrss_mb", "records",
        "identical_to_gatk", "diff_lines", "stats_identical", "input_reads", "regions", "active_regions", "callable_sites", "traversal_wall_s", "assembly_cpu_s", "likelihood_cpu_s",
        "genotyping_cpu_s", "truth_tp", "truth_fn", "truth_fp", "filt_tp", "filt_fn", "filt_fp"]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=3); ap.add_argument("--only"); ap.add_argument("--tools", default="gatk,rust")
    ap.add_argument("--threads", default="1,2,4"); ap.add_argument("--tag", default="main"); ap.add_argument("--filter", action="store_true", help="also run FilterMutectCalls + truth eval on rep 0")
    a = ap.parse_args()
    tsv = os.path.join(RES, "runs.tsv")
    if not os.path.exists(tsv): open(tsv, "w").write("\t".join(COLS) + "\n")
    json.dump(dict(cpu=[l.split(":")[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name")][:1], cores=os.cpu_count(),
                   mem_gb=round(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30, 1), kernel=platform.release(),
                   java=subprocess.run(["java", "-version"], capture_output=True, text=True).stderr.strip().splitlines()[-3:],
                   rustc=subprocess.run(["rustc", "--version"], capture_output=True, text=True).stdout.strip(), gatk="4.6.1.0"), open(os.path.join(RES, "machine.json"), "w"), indent=1)
    only = set(a.only.split(",")) if a.only else None
    for c in cfgs():
        if only and c["label"] not in only: continue
        L = c["label"]; reads = n_reads(c["args"]); gvcf = f"{OUT}/{L}.gatk.vcf"
        runs = []
        if "gatk" in a.tools: runs += [("gatk", 0, r) for r in range(a.reps)]
        if "rust" in a.tools: runs += [("rust", int(t), r) for t in a.threads.split(",") for r in range(a.reps)]
        for tool, th, rep in runs:
            row = dict(timestamp=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), tag=a.tag, label=L, dataset=c["dataset"], mode=c["mode"], tool=tool, threads=th or "default", rep=rep, input_reads=reads)
            if tool == "gatk":
                vcf = gvcf
                t = timed(L, ["java", "-Xmx8g", "-jar", GATK_JAR, "Mutect2", "-R", REF, "-O", vcf] + c["args"], f"{OUT}/{L}.gatk.log")
            else:
                vcf = f"{OUT}/{L}.rust.t{th}.vcf"; tj = vcf + ".timing.json"
                t = timed(L, [RUST, "-R", REF, "-O", vcf, "--threads", str(th), "--quiet", "--timing-json", tj] + c["args"], f"{OUT}/{L}.rust.log")
                if os.path.exists(tj):
                    j = json.load(open(tj)); row.update({k: j[k] for k in ("regions", "active_regions", "callable_sites", "traversal_wall_s", "assembly_cpu_s", "likelihood_cpu_s", "genotyping_cpu_s")})
            row.update(rc=int(t.get("rc", -1)), wall_s=t.get("wall"), user_s=t.get("user"), sys_s=t.get("sys"), maxrss_mb=t.get("maxrss_mb"))
            if row["rc"] == 0:
                b = body(vcf); row["records"] = len(b) - 1
                if tool == "rust" and os.path.exists(gvcf):
                    g = body(gvcf); d = sum(1 for x, y in zip(g, b) if x != y) + abs(len(g) - len(b))
                    row.update(identical_to_gatk=int(g == b), diff_lines=d, stats_identical=int(open(gvcf + ".stats").read() == open(vcf + ".stats").read()))
                if c["truth"]:
                    row["truth_tp"], row["truth_fn"], row["truth_fp"] = truth_eval(c["truth"], vcf)
                    if a.filter and rep == 0:
                        fv = vcf[:-4] + ".filtered.vcf"
                        if subprocess.run(["java", "-Xmx4g", "-jar", GATK_JAR, "FilterMutectCalls", "-R", REF, "-V", vcf, "-O", fv], capture_output=True).returncode == 0:
                            row["filt_tp"], row["filt_fn"], row["filt_fp"] = truth_eval(c["truth"], fv, True)
            open(tsv, "a").write("\t".join("" if row.get(k) is None else str(row.get(k)) for k in COLS) + "\n")
            print("\t".join(f"{k}={row.get(k)}" for k in ("label", "tool", "threads", "rep", "wall_s", "maxrss_mb", "records", "identical_to_gatk")), flush=True)
main()
