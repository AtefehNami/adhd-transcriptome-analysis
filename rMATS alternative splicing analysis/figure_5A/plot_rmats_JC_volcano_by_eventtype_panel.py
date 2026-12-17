#!/usr/bin/env python3
"""Create a text-free panel with larger markers and unlabelled legend circles."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--pdf", type=Path, required=True)
    parser.add_argument("--point-size", type=float, default=20, help="Significant marker area in points squared")
    args = parser.parse_args()
    if args.point_size <= 0:
        raise ValueError("Marker area must be positive")
    for ext in [".pdf", ".svg", ".png"]:
        if args.pdf.with_suffix(ext).exists():
            raise FileExistsError(f"Refusing to overwrite {args.pdf.with_suffix(ext)}")
    data = pd.read_csv(args.table, sep="\t", dtype=str, keep_default_na=False)
    included = data.included_in_plot.eq("True")
    background = included & data.plot_category.eq("Non-significant")
    significant = included & data.plot_category.isin(["SE", "A5SS", "A3SS", "MXE", "RI"])
    assert int(significant.sum()) == 4533
    assert int(included.sum()) == 111616
    x = pd.to_numeric(data.delta_PSI, errors="coerce")
    y = pd.to_numeric(data.neg_log10_FDR_plot, errors="coerce")
    plt.rcParams.update({"axes.linewidth": .7, "savefig.facecolor": "white", "svg.fonttype": "none"})
    fig, ax = plt.subplots(figsize=(5.8, 5.6), facecolor="white")
    # Preserve panel geometry. All text is omitted; legend circles are retained.
    fig.subplots_adjust(left=.14, right=.97, bottom=.13, top=.79)
    ax.scatter(x[background], y[background], s=5, c="#C8C8C8", alpha=.45,
               linewidths=0, edgecolors="none", rasterized=False)
    order = np.random.default_rng(42).permutation(data.index[significant].to_numpy())
    ax.scatter(x.loc[order], y.loc[order], s=args.point_size, c=data.loc[order, "plot_colour_hex"],
               alpha=1.0, linewidths=0, edgecolors="none", rasterized=False)
    for threshold in [-.10, .10]:
        ax.axvline(threshold, color="#777777", linestyle=(0, (4, 3)), linewidth=.65, zorder=0)
    ax.axhline(-np.log10(.05), color="#777777", linestyle=(0, (4, 3)), linewidth=.65, zorder=0)
    ax.set(xlim=(-1.03, 1.03), ylim=(-.6, max(3, float(y[included].max())*1.045)))
    ax.set_xticks([-1, -.5, 0, .5, 1])
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(direction="out", width=.7, length=3, labelbottom=False, labelleft=False)
    ax.xaxis.get_offset_text().set_visible(False)
    ax.yaxis.get_offset_text().set_visible(False)
    # Same two-column, three-row order as the labelled event-type version.
    # Left column: non-significant, A5SS, MXE. Right column: SE, A3SS, RI.
    # Marker diameters are in points, with space to add labels to their right.
    for xpos, colours in [(0.174, ["#C8C8C8", "#E69F00", "#D55E00"]),
                           (0.560, ["#0072B2", "#009E73", "#AA4499"])]:
        for ypos, colour in zip([0.956, 0.921, 0.886], colours):
            fig.add_artist(Line2D([xpos], [ypos], transform=fig.transFigure,
                                 marker="o", markersize=7.5, linestyle="none",
                                 markerfacecolor=colour, markeredgewidth=0))
    args.pdf.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.pdf)
    fig.savefig(args.pdf.with_suffix(".svg"))
    fig.savefig(args.pdf.with_suffix(".png"), dpi=300)
    plt.close(fig)
    print(args.pdf)


if __name__ == "__main__":
    main()
