#!/usr/bin/env python3
"""Figures and summary tables of the companion-tool and Mutect2-mode benchmarks (benchmarks/results/tools_runs.tsv,
written by run_tool_benchmarks.py) -> docs/figures/{tools,wtools,modes}_{walltime,memory}.svg|png,
benchmarks/results/tools_summary.tsv, tools_summary.md. Same visual conventions as make_figures.py."""
import csv, os, statistics as st, collections
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
FIG = os.path.join(ROOT, "docs", "figures"); os.makedirs(FIG, exist_ok=True)
BLUE, ORANGE = "#257de0", "#f47230"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "svg.fonttype": "none", "figure.dpi": 150})
GATK, RUST = "GATK 4.6.1.0", "mutect2-rs"
# outputs that are not expected to be byte-identical (checked by hand against the files of the runs; see the README caveats)
NOTES = {"faa_wex": "6,887 of 6,888 records identical; 1 `NALIGNS` value differs (see caveats)",
         "bwa_image": "39 pointer bytes of 194.5 MB differ; `FilterAlignmentArtifacts` output is the same with either image",
         "str_b37": "every file inside the zip identical (the zip carries time stamps)",
         "gatherbam_wex": "header and every record identical (BAM bytes: other compressor)",
         "sortsam_wex": "header and every record identical (BAM bytes: other compressor)",
         "gdbimport_dream": "GATK exports the same VCF from either workspace",
         "funco_maf": "identical apart from the date in the header"}

def med(rs, k): return st.median(float(r[k]) for r in rs)
RESOLUTION = 0.01   # timecmd.py reports hundredths of a second; a run below that is shown as "< 0.01 s" and its speed-up as a lower bound
def fmt_s(x): return "< 0.01 s" if x < RESOLUTION else f"{x:.2f} s" if x < 10 else f"{x:.1f} s" if x < 100 else f"{x:.0f} s"
def speedup(s):
    r = s["gatk_wall"] / max(s["rust_wall"], RESOLUTION)
    return ("> " if s["rust_wall"] < RESOLUTION else "") + (f"{r:.1f}x" if r < 100 else f"{r:.0f}x")
def save(fig, n):
    fig.savefig(os.path.join(FIG, n + ".svg"), bbox_inches="tight"); fig.savefig(os.path.join(FIG, n + ".png"), bbox_inches="tight", dpi=600); plt.close(fig)

def load():
    g = collections.OrderedDict()
    for r in csv.DictReader(open(os.path.join(HERE, "results", "tools_runs.tsv")), delimiter="\t"):
        if r["rc"] == "0": g.setdefault(r["label"], collections.defaultdict(list))[(r["tool"], r["threads"])].append(r)
    S = []
    for l, d in g.items():
        if ("gatk", "default") not in d: continue
        ga = d[("gatk", "default")]; rk = [k for k in d if k[0] == "rust"]
        if not rk: continue
        top = ("rust", "default") if ("rust", "default") in d else ("rust", str(max(int(t) for _, t in rk)))
        ru = d[top]; r1 = d.get(("rust", "1"), []); allr = [r for k in rk for r in d[k]]; cmp_ = [r for r in allr if r["identical_to_gatk"] != ""]
        w = lambda rs: [float(r["wall_s"]) for r in rs]
        S.append(dict(label=l, group=ga[0]["group"], name=ga[0]["name"], dataset=ga[0]["dataset"], records=ga[0]["records"], rust_threads=top[1], reps_gatk=len(ga), reps_rust=len(ru),
                      gatk_wall=med(ga, "wall_s"), gatk_wall_min=min(w(ga)), gatk_wall_max=max(w(ga)), rust_wall=med(ru, "wall_s"), rust_wall_min=min(w(ru)), rust_wall_max=max(w(ru)),
                      rust1_wall=med(r1, "wall_s") if r1 else "", gatk_cpu=med(ga, "user_s") + med(ga, "sys_s"), rust_cpu=med(ru, "user_s") + med(ru, "sys_s"),
                      gatk_rss=med(ga, "maxrss_mb"), rust_rss=med(ru, "maxrss_mb"), compared=cmp_[0]["compared"] if cmp_ else "",
                      identical=("" if not cmp_ else all(r["identical_to_gatk"] == "1" for r in cmp_)), n_compared=len(cmp_)))
    return S

def tables(S):
    cols = ["label", "group", "name", "dataset", "records", "rust_threads", "reps_gatk", "reps_rust", "gatk_wall", "gatk_wall_min", "gatk_wall_max", "rust_wall", "rust_wall_min", "rust_wall_max",
            "rust1_wall", "gatk_cpu", "rust_cpu", "gatk_rss", "rust_rss", "compared", "identical", "n_compared"]
    with open(os.path.join(HERE, "results", "tools_summary.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for s in S: f.write("\t".join(str(round(s[c], 3)) if isinstance(s[c], float) else str(s[c]) for c in cols) + "\n")
    def ident(s):
        if s["label"] in NOTES: return NOTES[s["label"]]
        if s["identical"] == "": return "not compared"
        return (f"identical ({s['n_compared']} runs)" if s["identical"] else "DIFFERS")
    with open(os.path.join(HERE, "results", "tools_summary.md"), "w") as f:
        f.write("| Mode | Data | Records | GATK wall | mutect2-rs wall (4 thr) | Speed-up | mutect2-rs wall (1 thr) | GATK peak RSS | mutect2-rs peak RSS | Output vs GATK |\n|---|---|--:|--:|--:|--:|--:|--:|--:|---|\n")
        for s in S:
            if s["group"] == "mode":
                f.write(f'| `{s["name"]}` | {s["dataset"]} | {int(s["records"]):,} | {fmt_s(s["gatk_wall"])} | {fmt_s(s["rust_wall"])} | **{speedup(s)}** | {fmt_s(s["rust1_wall"])} | {s["gatk_rss"]:.0f} MB | {s["rust_rss"]:.0f} MB | {ident(s)} |\n')
        wrote_w = False
        f.write("\n| Tool | Data | GATK wall | mutect2-rs wall | Speed-up | GATK CPU | mutect2-rs CPU | GATK peak RSS | mutect2-rs peak RSS | Output vs GATK |\n|---|---|--:|--:|--:|--:|--:|--:|--:|---|\n")
        for s in S:
            if s["group"] == "wtool" and not wrote_w:
                wrote_w = True
                f.write("\n| Workflow tool | Data | GATK wall | mutect2-rs wall | Speed-up | GATK CPU | mutect2-rs CPU | GATK peak RSS | mutect2-rs peak RSS | Output vs GATK |\n|---|---|--:|--:|--:|--:|--:|--:|--:|---|\n")
            if s["group"] in ("tool", "wtool"):
                f.write(f'| `{s["name"]}` | {s["dataset"]} | {fmt_s(s["gatk_wall"])} | {fmt_s(s["rust_wall"])} | **{speedup(s)}** | {fmt_s(s["gatk_cpu"])} | {fmt_s(s["rust_cpu"])} | {s["gatk_rss"]:.0f} MB | {s["rust_rss"]:.0f} MB | {ident(s)} |\n')

def walltime(S, names, rust_label, title, out):
    y = list(range(len(S)))[::-1]; fig, ax = plt.subplots(figsize=(8.2, 0.55 * len(S) + 1.4))
    lo, hi = min(min(max(s["rust_wall"], RESOLUTION), s["gatk_wall"]) for s in S), max(max(s["rust_wall"], s["gatk_wall"]) for s in S)
    for yi, s in zip(y, S):
        a, b = max(s["rust_wall"], RESOLUTION), s["gatk_wall"]; ax.plot([a, b], [yi, yi], color=GRID, lw=2, zorder=1)
        left, right = (a, b) if a <= b else (b, a)   # value labels outside the pair, whichever side each marker is on
        ax.text(right * 1.14, yi, fmt_s(right), va="center", color=INK, fontsize=8.5); ax.text(left / 1.14, yi, fmt_s(s["rust_wall"] if a <= b else b), va="center", ha="right", color=INK, fontsize=8.5)
        ax.text(1.0, yi, speedup(s), transform=ax.get_yaxis_transform(), ha="right", va="center", color=INK, fontsize=9, fontweight="bold")
    # two markers closer than a marker width would hide each other: they are drawn one above the other
    off = [0.14 if 1 / 1.25 < s["gatk_wall"] / max(s["rust_wall"], RESOLUTION) < 1.25 else 0.0 for s in S]
    ax.scatter([s["gatk_wall"] for s in S], [v + o for v, o in zip(y, off)], s=60, color=BLUE, label=GATK, zorder=2, edgecolor="white", linewidth=1.5)
    ax.scatter([max(s["rust_wall"], RESOLUTION) for s in S], [v - o for v, o in zip(y, off)], s=60, color=ORANGE, marker="D", label=rust_label, zorder=2, edgecolor="white", linewidth=1.5)
    ax.set_xscale("log"); ax.set_yticks(y); ax.set_yticklabels(names, fontsize=8.5); ax.tick_params(length=0); ax.xaxis.grid(True, color=GRID); ax.set_axisbelow(True)
    ax.set_xlim(lo / 4.5, hi * 14); ax.set_ylim(-0.6, len(S) - 0.4)
    ax.text(1.0, len(S) - 0.38, "speed-up", transform=ax.get_yaxis_transform(), ha="right", va="bottom", color=INK2, fontsize=8.5)
    ax.set_xlabel("wall-clock time, seconds (log scale; lower is better), median of replicates"); ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    ax.set_title(title, loc="left", color=INK, fontsize=11, pad=28)
    save(fig, out)

def memory(S, names, rust_label, title, out):
    y = list(range(len(S)))[::-1]; fig, ax = plt.subplots(figsize=(8.2, 0.55 * len(S) + 1.4)); h = 0.36
    ax.barh([v + h / 2 + 0.01 for v in y], [s["gatk_rss"] for s in S], height=h, color=BLUE, label=GATK)
    ax.barh([v - h / 2 - 0.01 for v in y], [s["rust_rss"] for s in S], height=h, color=ORANGE, label=rust_label)
    m = max(max(s["gatk_rss"], s["rust_rss"]) for s in S)
    for yi, s in zip(y, S):
        ax.text(s["gatk_rss"] + m * 0.012, yi + h / 2, f'{s["gatk_rss"]:.0f} MB', va="center", fontsize=8.5, color=INK); ax.text(s["rust_rss"] + m * 0.012, yi - h / 2, f'{s["rust_rss"]:.0f} MB', va="center", fontsize=8.5, color=INK)
    ax.set_yticks(y); ax.set_yticklabels(names, fontsize=8.5); ax.tick_params(length=0); ax.xaxis.grid(True, color=GRID); ax.set_axisbelow(True); ax.set_xlim(0, m * 1.15); ax.set_ylim(-0.6, len(S) - 0.4)
    ax.set_xlabel("peak resident memory, MB (lower is better), median of replicates"); ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    ax.set_title(title, loc="left", color=INK, fontsize=11, pad=28)
    save(fig, out)

def main():
    S = load(); tables(S)
    T = [s for s in S if s["group"] == "tool"]; M = [s for s in S if s["group"] == "mode"]
    if T:
        n = [f'{s["name"]}\n{s["dataset"]}' for s in T]
        walltime(T, n, RUST, "Companion tools: wall-clock time, same arguments and inputs", "tools_walltime")
        memory(T, n, RUST, "Companion tools: peak memory", "tools_memory")
    Wt = [s for s in S if s["group"] == "wtool"]
    if Wt:
        n = [f'{s["name"]}\n{s["dataset"]}' for s in Wt]
        walltime(Wt, n, RUST, "DRAGstr, workflow, GenomicsDB and Funcotator tools: wall-clock time, same arguments and inputs", "wtools_walltime")
        memory(Wt, n, RUST, "DRAGstr, workflow, GenomicsDB and Funcotator tools: peak memory", "wtools_memory")
    if M:
        n = [f'{s["name"]}\n{s["dataset"]}' for s in M]; th = M[0]["rust_threads"]
        walltime(M, n, f"{RUST} ({th} threads)", "Mutect2 modes: wall-clock time, same arguments and inputs", "modes_walltime")
        memory(M, n, f"{RUST} ({th} threads)", "Mutect2 modes: peak memory", "modes_memory")
    print(open(os.path.join(HERE, "results", "tools_summary.md")).read())
main()
