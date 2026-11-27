"""Heatmaps of the adjacency and distance matrices (Task 1).

Usage: python Python/plot_graphs.py results/graphs
Writes Images/graphs.png.
"""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
AXIS = "#c3c2b7"
BLUES = LinearSegmentedColormap.from_list(
    "blues", ["#cde2fb", "#86b6ef", "#3987e5", "#256abf", "#104281", "#0d366b"])
ADJ = LinearSegmentedColormap.from_list("adj", [SURFACE, "#256abf"])

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "text.color": INK, "font.size": 10,
})

TITLES = {"G1": "G1: 8×8 torus", "G2": "G2: 4×4×4 torus", "G3": "G3: hypercube Q6"}


def main():
    gdir = sys.argv[1] if len(sys.argv) > 1 else "results/graphs"
    os.makedirs("Images", exist_ok=True)

    fig, axes = plt.subplots(2, 3, figsize=(11, 7.2))
    for j, g in enumerate(["G1", "G2", "G3"]):
        adj = np.loadtxt(os.path.join(gdir, f"{g}_adj.csv"), delimiter=",")
        dist = np.loadtxt(os.path.join(gdir, f"{g}_dist.csv"), delimiter=",")

        axes[0, j].imshow(adj, cmap=ADJ, interpolation="nearest")
        axes[0, j].set_title(f"{TITLES[g]} adjacency", fontsize=10)
        im = axes[1, j].imshow(dist, cmap=BLUES, vmin=0, vmax=8, interpolation="nearest")
        axes[1, j].set_title(f"{TITLES[g]} distance", fontsize=10)
        for ax in axes[:, j]:
            ax.set_xticks([0, 16, 32, 48, 63])
            ax.set_yticks([0, 16, 32, 48, 63])

    cb = fig.colorbar(im, ax=axes[1, :], shrink=0.8, label="hops")
    cb.outline.set_visible(False)
    fig.savefig(os.path.join("Images", "graphs.png"), dpi=160, bbox_inches="tight")
    print("wrote Images/graphs.png")


if __name__ == "__main__":
    main()
