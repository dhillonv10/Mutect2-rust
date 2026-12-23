#!/usr/bin/env python3
"""Generate the README figures and summary tables from benchmarks/results/runs.tsv.
usage: make_figures.py [--tag main]   -> docs/figures/*.svg|png, benchmarks/results/summary.tsv, summary.md"""
import argparse, csv, os, statistics as st, collections
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
FIG = os.path.join(ROOT, "docs", "figures"); os.makedirs(FIG, exist_ok=True)
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"   # validated categorical slots 1-4
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "svg.fonttype": "none", "figure.dpi": 150})
GATK, RUST = "GATK 4.6.1.0 Mutect2", "mutect2-rs"

def load(tag):
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, "results", "runs.tsv")), delimiter="\t") if r["tag"] == tag and r["rc"] == "0"]
    g = collections.OrderedDict()
    for r in rows: g.setdefault(r["label"], collections.defaultdict(list))[(r["tool"], r["threads"])].append(r)
    return g

def med(rs, k):
    v = [float(r[k]) for r in rs if r.get(k) not in (None, "")]
    return st.median(v) if v else None

def name(rs): r = rs[0]; return f'{r["dataset"]}\n{r["mode"]}'

def save(fig, n):
    fig.savefig(os.path.join(FIG, n + ".svg"), bbox_inches="tight"); fig.savefig(os.path.join(FIG, n + ".png"), bbox_inches="tight", dpi=600); plt.close(fig)

def fmt_s(x): return f"{x:.2f} s" if x < 10 else f"{x:.1f} s"

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--tag", default="main"); a = ap.parse_args()
    g = load(a.tag)
    tmax = str(max(int(t) for d in g.values() for (tool, t) in d if tool == "rust"))
    labels = [l for l, d in g.items() if ("gatk", "default") in d and ("rust", tmax) in d]
    S = []  # summary rows
    for l in labels:
        d = g[l]; ga, ru, r1 = d[("gatk", "default")], d[("rust", tmax)], d.get(("rust", "1"), [])
        S.append(dict(label=l, name=name(ga), dataset=ga[0]["dataset"], mode=ga[0]["mode"], reads=int(ga[0]["input_reads"]), records=int(ga[0]["records"]),
                      gatk_wall=med(ga, "wall_s"), rust_wall=med(ru, "wall_s"), rust1_wall=med(r1, "wall_s"), gatk_cpu=med(ga, "user_s") + med(ga, "sys_s"),
                      rust_cpu=med(ru, "user_s") + med(ru, "sys_s"), rust1_cpu=(med(r1, "user_s") + med(r1, "sys_s")) if r1 else None, gatk_rss=med(ga, "maxrss_mb"), rust_rss=med(ru, "maxrss_mb"),
                      identical=all(r["identical_to_gatk"] == "1" and r["stats_identical"] == "1" for k, v in d.items() if k[0] == "rust" for r in v),
                      n_rust_runs=sum(len(v) for k, v in d.items() if k[0] == "rust"), active=ru[0]["active_regions"]))
    # ---- summary tables
    cols = ["label", "dataset", "mode", "reads", "records", "gatk_wall", "rust_wall", "rust1_wall", "gatk_cpu", "rust_cpu", "rust1_cpu", "gatk_rss", "rust_rss", "identical", "n_rust_runs"]
    with open(os.path.join(HERE, "results", "summary.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for s in S: f.write("\t".join(str(s[c]) for c in cols) + "\n")
    with open(os.path.join(HERE, "results", "summary.md"), "w") as f:
        f.write(f"| Dataset | Mode | Reads | Records | GATK wall | mutect2-rs wall ({tmax} thr) | Speed-up | mutect2-rs wall (1 thr) | GATK CPU | mutect2-rs CPU | GATK peak RSS | mutect2-rs peak RSS | Output vs GATK |\n|---|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|---|\n")
        for s in S:
            f.write(f'| {s["dataset"]} | {s["mode"]} | {s["reads"]:,} | {s["records"]:,} | {fmt_s(s["gatk_wall"])} | {fmt_s(s["rust_wall"])} | **{s["gatk_wall"]/s["rust_wall"]:.1f}x** | {fmt_s(s["rust1_wall"]) if s["rust1_wall"] else "-"} | {fmt_s(s["gatk_cpu"])} | {fmt_s(s["rust_cpu"])} | {s["gatk_rss"]:.0f} MB | {s["rust_rss"]:.0f} MB | {"byte-identical" if s["identical"] else "DIFFERS"} ({s["n_rust_runs"]} runs) |\n')
    y = list(range(len(S)))[::-1]; names = [s["name"] for s in S]; H = 0.55 * len(S) + 1.4
    # ---- fig 1: wall-clock speed-up (one series: magnitude -> single hue, direct labels)
    fig, ax = plt.subplots(figsize=(8.2, H))
    sp = [s["gatk_wall"] / s["rust_wall"] for s in S]
    ax.barh(y, sp, height=0.62, color=BLUE)
    for yi, v, s in zip(y, sp, S): ax.text(v + max(sp) * 0.012, yi, f"{v:.1f}x   ({fmt_s(s['gatk_wall'])} -> {fmt_s(s['rust_wall'])})", va="center", color=INK, fontsize=9)
    ax.axvline(1, color=INK2, lw=1); ax.set_yticks(y); ax.set_yticklabels(names, fontsize=8.5); ax.set_xlim(0, max(sp) * 1.42); ax.tick_params(length=0)
    ax.xaxis.grid(True, color=GRID); ax.set_axisbelow(True); ax.set_xlabel(f"wall-clock speed-up over GATK (x), median of replicates; mutect2-rs with {tmax} threads")
    ax.set_title("mutect2-rs vs GATK Mutect2: wall-clock speed-up (identical output)", loc="left", color=INK, fontsize=11, pad=10)
    save(fig, "speedup")
    # ---- fig 2: absolute wall time, log axis, dumbbell (two series, legend + direct labels)
    fig, ax = plt.subplots(figsize=(8.2, H))
    for yi, s in zip(y, S):
        ax.plot([s["rust_wall"], s["gatk_wall"]], [yi, yi], color=GRID, lw=2, zorder=1)
        ax.text(s["gatk_wall"] * 1.12, yi, fmt_s(s["gatk_wall"]), va="center", color=INK, fontsize=8.5); ax.text(s["rust_wall"] / 1.12, yi, fmt_s(s["rust_wall"]), va="center", ha="right", color=INK, fontsize=8.5)
    ax.scatter([s["gatk_wall"] for s in S], y, s=60, color=BLUE, label=GATK, zorder=2, edgecolor="white", linewidth=1.5)
    ax.scatter([s["rust_wall"] for s in S], y, s=60, color=ORANGE, marker="D", label=f"{RUST} ({tmax} threads)", zorder=2, edgecolor="white", linewidth=1.5)
    ax.set_xscale("log"); ax.set_yticks(y); ax.set_yticklabels(names, fontsize=8.5); ax.tick_params(length=0); ax.xaxis.grid(True, color=GRID); ax.set_axisbelow(True)
    lo, hi = min(s["rust_wall"] for s in S), max(s["gatk_wall"] for s in S); ax.set_xlim(lo / 3.2, hi * 2.6)
    ax.set_xlabel("wall-clock time, seconds (log scale; lower is better)"); ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    save(fig, "walltime")
    # ---- fig 3: peak memory (paired bars)
    fig, ax = plt.subplots(figsize=(8.2, H)); h = 0.36
    ax.barh([v + h / 2 + 0.01 for v in y], [s["gatk_rss"] for s in S], height=h, color=BLUE, label=GATK)
    ax.barh([v - h / 2 - 0.01 for v in y], [s["rust_rss"] for s in S], height=h, color=ORANGE, label=f"{RUST} ({tmax} threads)")
    m = max(s["gatk_rss"] for s in S)
    for yi, s in zip(y, S):
        ax.text(s["gatk_rss"] + m * 0.012, yi + h / 2, f'{s["gatk_rss"]:.0f} MB', va="center", fontsize=8.5, color=INK); ax.text(s["rust_rss"] + m * 0.012, yi - h / 2, f'{s["rust_rss"]:.0f} MB', va="center", fontsize=8.5, color=INK)
    ax.set_yticks(y); ax.set_yticklabels(names, fontsize=8.5); ax.tick_params(length=0); ax.xaxis.grid(True, color=GRID); ax.set_axisbelow(True); ax.set_xlim(0, m * 1.15)
    ax.set_xlabel("peak resident memory, MB (lower is better)"); ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    save(fig, "memory")
    # ---- fig 4: thread scaling on the largest datasets (lines, direct-labelled ends) with GATK as a reference rule
    big = sorted(S, key=lambda s: -s["gatk_wall"])[:3]
    fig, axs = plt.subplots(1, len(big), figsize=(3.6 * len(big), 3.5), squeeze=False)
    for ax, s in zip(axs[0], big):
        d = g[s["label"]]; ths = sorted(int(t) for (tool, t) in d if tool == "rust"); w = [med(d[("rust", str(t))], "wall_s") for t in ths]
        ax.axhline(s["gatk_wall"], color=BLUE, lw=2, label=GATK); ax.annotate(fmt_s(s["gatk_wall"]), (ths[-1], s["gatk_wall"]), xytext=(0, 6), textcoords="offset points", color=INK, ha="right", va="bottom", fontsize=8.5)
        ax.plot(ths, w, color=ORANGE, lw=2, marker="D", ms=7, mec="white", mew=1.5, label=RUST)
        for k, (t, v) in enumerate(zip(ths, w)):
            last = k == len(ths) - 1   # the line falls to the right: label above-right of a point, the last one below it
            ax.annotate(fmt_s(v), (t, v), xytext=(0, -10) if last else (9, 7), textcoords="offset points", ha="center" if last else "left", va="top" if last else "bottom", fontsize=8.5, color=INK)
        ax.set_yscale("log"); ax.set_xticks(ths); ax.set_xlim(ths[0] - 0.35, ths[-1] + 0.45); ax.set_xlabel("mutect2-rs worker threads")
        ax.set_title(s["name"].replace(" + ", "\n+ ") if s["name"].count("\n") == 1 and " + " in s["name"] else s["name"] + "\n", fontsize=9, color=INK, loc="left")
        ax.yaxis.grid(True, color=GRID); ax.set_axisbelow(True); ax.tick_params(length=0, which="both")
        ax.set_ylim(min(w) / 2.6, s["gatk_wall"] * 2.2)
    axs[0][1].legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.22), ncol=2)
    fig.subplots_adjust(wspace=0.32)
    axs[0][0].set_ylabel("wall-clock time, s (log scale)")
    save(fig, "scaling")
    # ---- fig 5: where mutect2-rs spends CPU (stacked share per stage, 1 thread)
    st_rows = [(s, g[s["label"]].get(("rust", "1"))) for s in S]; st_rows = [(s, r) for s, r in st_rows if r]
    if st_rows:
        fig, ax = plt.subplots(figsize=(8.2, 0.5 * len(st_rows) + 1.6)); yy = list(range(len(st_rows)))[::-1]
        stages = [("traversal + active regions", BLUE), ("assembly", ORANGE), ("PairHMM likelihoods", AQUA), ("genotyping + annotation", YELLOW)]
        left = [0.0] * len(st_rows); vals = []
        for s, r in st_rows:
            a_, l_, g_ = med(r, "assembly_cpu_s"), med(r, "likelihood_cpu_s"), med(r, "genotyping_cpu_s"); tr = max(med(r, "wall_s") - a_ - l_ - g_, 0); tot = tr + a_ + l_ + g_
            vals.append([100 * v / tot for v in (tr, a_, l_, g_)])
        for k, (nm, col) in enumerate(stages):
            v = [x[k] for x in vals]; ax.barh(yy, v, left=left, height=0.6, color=col, label=nm, edgecolor="white", linewidth=2)
            for yi, x, l0 in zip(yy, v, left):
                if x >= 7: ax.text(l0 + x / 2, yi, f"{x:.0f}%", ha="center", va="center", fontsize=8.5, color=INK)
            left = [a_ + b_ for a_, b_ in zip(left, v)]
        ax.set_yticks(yy); ax.set_yticklabels([s["name"] for s, _ in st_rows], fontsize=8.5); ax.set_xlim(0, 100); ax.tick_params(length=0); ax.set_xlabel("share of single-thread run time (%)")
        ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, fontsize=8.5)
        save(fig, "stages")
    print(open(os.path.join(HERE, "results", "summary.md")).read())
main()
