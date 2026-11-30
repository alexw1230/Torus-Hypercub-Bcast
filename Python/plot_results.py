"""Timing plots and markdown tables for Project 5.3 (Tasks 3-5).

Usage: python Python/plot_results.py results/<jobid> [results/<jobid>_chunks]
Reads bcast.csv and place_*_edges.csv from the first folder, writes PNGs to Images/
and prints the README tables. If the chunk sweep folder (Bash/chunks.sh) is given,
the 1node pipelining table and figure use its wider range of chunk sizes.
The Task 1 heatmaps are in plot_graphs.py.
"""
import os
import sys

import matplotlib.pyplot as plt
import pandas as pd

#Default categorical slots 1-4 and chart ink, validated for the light surface
COLORS = {"G1": "#2a78d6", "G2": "#eb6834", "G3": "#1baf7a", "MPI_Bcast": "#eda100"}
MARKERS = {"G1": "o", "G2": "s", "G3": "^", "MPI_Bcast": "D"}
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "text.color": INK, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "font.size": 10, "lines.linewidth": 2, "lines.markersize": 7,
})

NS = [1000, 1000000, 10000000, 100000000]
NLAB = {1000: "10³", 1000000: "10⁶", 10000000: "10⁷", 100000000: "10⁸"}


def fmt_t(t):
    if t < 1e-3:
        return f"{t * 1e6:.1f} µs"
    return f"{t * 1e3:.2f} ms"


def variant_name(row):
    if row["method"] == "MPI_Bcast":
        return "MPI_Bcast"
    if row["chunk"] == 0:
        return row["tree"]
    return f"{row['tree']} c={int(row['chunk'])}"


def load(res, name="bcast.csv"):
    df = pd.read_csv(os.path.join(res, name))
    if (df["errors"] != 0).any():
        print("WARNING: some runs had wrong values")
    df["variant"] = df.apply(variant_name, axis=1)
    med = (df.groupby(["label", "N", "method", "graph", "variant", "tree", "chunk"])["t_max"]
             .median().reset_index())
    return med


def task3_tables(med):
    for label in sorted(med["label"].unique()):
        m = med[med["label"] == label]
        print(f"\n#### {label}: opt tree, whole message (median of max-rank time)\n")
        print("| N | My_Bcast G1 | My_Bcast G2 | My_Bcast G3 | MPI_Bcast |")
        print("| -------- | -------- | -------- | -------- | -------- |")
        for n in NS:
            r = m[m["N"] == n]
            if r.empty:
                continue
            cells = []
            for g in ["G1", "G2", "G3"]:
                t = r[(r["graph"] == g) & (r["variant"] == "opt")]["t_max"]
                cells.append(fmt_t(t.iloc[0]) if len(t) else "-")
            t = r[r["method"] == "MPI_Bcast"]["t_max"]
            cells.append(fmt_t(t.iloc[0]) if len(t) else "-")
            print(f"| {NLAB[n]} | " + " | ".join(cells) + " |")

        print(f"\n#### {label}: best My_Bcast variant per network\n")
        print("| N | G1 | G2 | G3 | MPI_Bcast |")
        print("| -------- | -------- | -------- | -------- | -------- |")
        for n in NS:
            r = m[m["N"] == n]
            if r.empty:
                continue
            cells = []
            for g in ["G1", "G2", "G3"]:
                rg = r[r["graph"] == g]
                b = rg.loc[rg["t_max"].idxmin()]
                cells.append(f"{fmt_t(b['t_max'])} ({b['variant']})")
            t = r[r["method"] == "MPI_Bcast"]["t_max"]
            cells.append(fmt_t(t.iloc[0]) if len(t) else "-")
            print(f"| {NLAB[n]} | " + " | ".join(cells) + " |")


def pipeline_table(med, label, n):
    m = med[(med["label"] == label) & (med["N"] == n) & (med["method"] == "My_Bcast")]
    if m.empty:
        return
    print(f"\n#### {label}, N = {NLAB[n]}: pipelining\n")
    print("| Variant | G1 | G2 | G3 |")
    print("| -------- | -------- | -------- | -------- |")
    order = sorted(m["variant"].unique(), key=lambda v: (v.split()[0] != "opt", len(v), v))
    for v in order:
        cells = []
        for g in ["G1", "G2", "G3"]:
            t = m[(m["graph"] == g) & (m["variant"] == v)]["t_max"]
            cells.append(fmt_t(t.iloc[0]) if len(t) else "-")
        print(f"| {v} | " + " | ".join(cells) + " |")


def plot_time_vs_n(med, out):
    labels = sorted(med["label"].unique())
    fig, axes = plt.subplots(1, len(labels), figsize=(5.2 * len(labels), 4.2), squeeze=False)
    for ax, label in zip(axes[0], labels):
        m = med[med["label"] == label]
        for g in ["G1", "G2", "G3"]:
            r = m[(m["graph"] == g) & (m["variant"] == "opt")].sort_values("N")
            ax.plot(r["N"], r["t_max"], marker=MARKERS[g], color=COLORS[g],
                    label=f"My_Bcast {g}")
        r = m[m["method"] == "MPI_Bcast"].sort_values("N")
        ax.plot(r["N"], r["t_max"], marker=MARKERS["MPI_Bcast"], color=COLORS["MPI_Bcast"],
                linestyle="--", label="MPI_Bcast")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("N (doubles)")
        ax.set_ylabel("time (s)")
        ax.set_title(f"{label}: opt tree vs MPI_Bcast", fontsize=11)
    axes[0][0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "time_vs_n.png"), dpi=160)
    plt.close(fig)


def plot_pipeline(med, out, label, n):
    m = med[(med["label"] == label) & (med["N"] == n) & (med["method"] == "My_Bcast")]
    if m.empty:
        return
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2), sharey=True)
    for ax, tree in zip(axes, ["opt", "chain"]):
        for g in ["G1", "G2", "G3"]:
            r = m[(m["graph"] == g) & (m["tree"] == tree) & (m["chunk"] > 0)].sort_values("chunk")
            ax.plot(r["chunk"] * 8 / 1024, r["t_max"], marker=MARKERS[g], color=COLORS[g],
                    label=g)
            whole = m[(m["graph"] == g) & (m["variant"] == "opt")]["t_max"]
            if len(whole):
                ax.axhline(whole.iloc[0], color=COLORS[g], linewidth=1, linestyle=":")
        ax.set_xscale("log", base=2)
        sizes = sorted(m[m["chunk"] > 0]["chunk"].unique() * 8 / 1024)
        ax.set_xticks(sizes)
        ax.set_xticklabels([f"{s:g}" for s in sizes])
        ax.minorticks_off()
        ax.set_xlabel("chunk size (KB)")
        ax.set_title(f"{tree} tree, pipelined (dotted = opt, whole message)", fontsize=10)
    axes[0].set_ylabel("time (s)")
    axes[0].legend(frameon=False)
    fig.suptitle(f"{label}, N = {NLAB[n]} doubles ({n * 8 / 1e6:.0f} MB)", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(out, f"pipeline_{label}.png"), dpi=160)
    plt.close(fig)


def g2_vs_g3(med, res):
    print("\n#### G2 vs G3 (opt tree, whole message)\n")
    print("| Placement | N | G2 | G3 | G2 / G3 |")
    print("| -------- | -------- | -------- | -------- | -------- |")
    for label in sorted(med["label"].unique()):
        for n in NS:
            r = med[(med["label"] == label) & (med["N"] == n) & (med["variant"] == "opt")]
            t2 = r[r["graph"] == "G2"]["t_max"]
            t3 = r[r["graph"] == "G3"]["t_max"]
            if len(t2) and len(t3):
                print(f"| {label} | {NLAB[n]} | {fmt_t(t2.iloc[0])} | {fmt_t(t3.iloc[0])} | "
                      f"{t2.iloc[0] / t3.iloc[0]:.3f} |")

    for label in ["1node", "2node"]:
        path = os.path.join(res, f"place_{label}_edges.csv")
        if not os.path.exists(path):
            continue
        e = pd.read_csv(path)
        print(f"\n#### Tree edges by hardware boundary, {label}\n")
        print("| Network | Tree | Same L3 | Cross L3 | Cross socket | Cross node | Worst path slow hops |")
        print("| -------- | -------- | -------- | -------- | -------- | -------- | -------- |")
        for _, r in e.iterrows():
            print(f"| {r['graph']} | {r['tree']} | {r['same_l3']} | {r['cross_l3']} | "
                  f"{r['cross_socket']} | {r['cross_node']} | {r['max_slow_hops']} |")


def plot_g2_vs_g3(med, out):
    """Task 5: G2 time / G3 time for the opt tree, whole message, per placement."""
    labels = sorted(med["label"].unique())
    colors = {"1node": COLORS["G1"], "2node": COLORS["G2"]}
    hatches = {"1node": "", "2node": "//"}
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    width = 0.36
    for i, label in enumerate(labels):
        xs = []
        ys = []
        for j, n in enumerate(NS):
            r = med[(med["label"] == label) & (med["N"] == n) & (med["variant"] == "opt")]
            t2 = r[r["graph"] == "G2"]["t_max"]
            t3 = r[r["graph"] == "G3"]["t_max"]
            if len(t2) and len(t3):
                xs.append(j + (i - 0.5) * width)
                ys.append(t2.iloc[0] / t3.iloc[0])
        bars = ax.bar(xs, ys, width=width * 0.94, color=colors.get(label, INK2),
                      hatch=hatches.get(label, ""), edgecolor=SURFACE, linewidth=0.6,
                      label=label)
        for b, y in zip(bars, ys):
            ax.text(b.get_x() + b.get_width() / 2, max(y, 1.0) + 0.01, f"{y:.2f}", ha="center",
                    va="bottom", fontsize=8, color=INK2)
    ax.axhline(1.0, color=INK2, linewidth=1, linestyle="--")
    ax.set_xticks(range(len(NS)))
    ax.set_xticklabels([f"N = {NLAB[n]}" for n in NS])
    ax.set_ylabel("G2 time / G3 time")
    ax.set_ylim(0.8, max(1.4, ax.get_ylim()[1]))
    ax.grid(axis="x", visible=False)
    ax.set_title("Same graph, different rank wiring (opt tree, whole message)", fontsize=10)
    ax.legend(frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "g2_vs_g3.png"), dpi=160)
    plt.close(fig)


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    res = sys.argv[1]
    out = "Images"
    os.makedirs(out, exist_ok=True)

    if not os.path.exists(os.path.join(res, "bcast.csv")):
        return
    med = load(res)
    sweep = None
    if len(sys.argv) > 2:
        sweep = load(sys.argv[2], "chunks.csv")

    task3_tables(med)
    for label in sorted(med["label"].unique()):
        #The sweep only covers 1node; other placements use the main run
        src = sweep if (sweep is not None and label in set(sweep["label"])) else med
        for n in (10000000, 100000000):
            pipeline_table(src, label, n)
        plot_pipeline(src, out, label, 100000000)
    plot_time_vs_n(med, out)
    plot_g2_vs_g3(med, out)
    g2_vs_g3(med, res)


if __name__ == "__main__":
    main()