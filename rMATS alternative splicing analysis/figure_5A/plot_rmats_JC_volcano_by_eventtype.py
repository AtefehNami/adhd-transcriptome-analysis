#!/usr/bin/env python3
"""Recolour the saved JC volcano table; no rMATS input files or new tests."""
import argparse
import hashlib
import json
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

EXPECTED = {"SE": 2811, "A5SS": 248, "A3SS": 370, "MXE": 646, "RI": 458}
COLORS = {"Non-significant": "#C8C8C8", "SE": "#0072B2", "A5SS": "#E69F00",
          "A3SS": "#009E73", "MXE": "#D55E00", "RI": "#AA4499"}
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    source, output = args.table.resolve(), args.output_dir.resolve()
    table_out = output / "tables/rMATS_JC_volcano_data_by_eventtype.tsv"
    if source == table_out:
        raise ValueError("Input table must not be the new output table")
    original_paths = [source, output / "code/plot_rmats_JC_volcano.py"]
    original_paths += [output / f"figures/rMATS_JC_volcano.{ext}" for ext in ["pdf", "svg", "tiff", "png"]]
    original_hashes = {str(p): digest(p) for p in original_paths if p.is_file()}
    # Read strings so writing the derived table preserves original FDR/PSI text.
    data = pd.read_csv(source, sep="\t", dtype=str, keep_default_na=False)
    required = {"event_key", "event_type", "included_in_plot", "delta_PSI",
                "FDR_original", "neg_log10_FDR_plot", "significance_category"}
    if not required.issubset(data.columns):
        raise ValueError(f"Missing saved-table columns: {required-set(data.columns)}")
    if data.event_key.duplicated().any() or not data.event_type.isin(EXPECTED).all():
        raise ValueError("Repeated event key or unexpected event type")
    if not data.included_in_plot.isin(["True", "False"]).all():
        raise ValueError("Invalid saved inclusion flags")
    included = data.included_in_plot.eq("True")
    x = pd.to_numeric(data.delta_PSI, errors="coerce")
    q = pd.to_numeric(data.FDR_original, errors="coerce")
    y = pd.to_numeric(data.neg_log10_FDR_plot, errors="coerce")
    if not (np.isfinite(x[included]).all() and np.isfinite(y[included]).all()
            and q[included].between(0, 1).all() and x[included].between(-1, 1).all()):
        raise ValueError("Invalid plotted coordinates or FDR in saved table")
    significant = included & q.le(.05) & x.abs().ge(.10)
    saved_significant = data.significance_category.isin(["Higher inclusion in ADHD", "Lower inclusion in ADHD"])
    if not significant.equals(saved_significant):
        raise ValueError("Saved categories disagree with original significance thresholds")
    observed = data.loc[significant, "event_type"].value_counts().to_dict()
    if observed != EXPECTED:
        raise ValueError(f"Expected significant counts changed: {observed}")
    background = included & ~significant
    data["plot_category"] = "Excluded"
    data.loc[background, "plot_category"] = "Non-significant"
    data.loc[significant, "plot_category"] = data.loc[significant, "event_type"]
    data["plot_colour_hex"] = data.plot_category.map(COLORS).fillna("")
    for folder in ["figures", "tables", "metadata"]:
        (output / folder).mkdir(parents=True, exist_ok=True)
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in ["Arial", "Liberation Sans", "DejaVu Sans"] if f in fonts), "DejaVu Sans")
    plt.rcParams.update({"font.family": font, "font.size": 9, "axes.labelsize": 10,
                         "xtick.labelsize": 9, "ytick.labelsize": 9, "axes.linewidth": .7,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
                         "savefig.facecolor": "white"})
    fig, ax = plt.subplots(figsize=(5.8, 5.6), facecolor="white")
    fig.subplots_adjust(left=.14, right=.97, bottom=.13, top=.79)
    ax.scatter(x[background], y[background], s=4, c=COLORS["Non-significant"], alpha=.35,
               linewidths=0, edgecolors="none", rasterized=False)
    order = np.random.default_rng(42).permutation(data.index[significant].to_numpy())
    ax.scatter(x.loc[order], y.loc[order], s=7, c=data.loc[order, "plot_colour_hex"], alpha=.85,
               linewidths=0, edgecolors="none", rasterized=False)
    for threshold in [-.10, .10]:
        ax.axvline(threshold, color="#777777", linestyle=(0, (4, 3)), linewidth=.65, zorder=0)
    ax.axhline(-np.log10(.05), color="#777777", linestyle=(0, (4, 3)), linewidth=.65, zorder=0)
    ax.set(xlabel="ΔPSI (ADHD − HDFn)", ylabel="−log$_{10}$(FDR)", xlim=(-1.03, 1.03),
           ylim=(-.6, max(3, float(y[included].max())*1.045)))
    ax.set_xticks([-1, -.5, 0, .5, 1])
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(direction="out", width=.7, length=3)
    counts = {"Non-significant": int(background.sum()), **EXPECTED}
    # Matplotlib fills legend columns vertically: this arrangement reads across rows.
    legend_order = ["Non-significant", "A5SS", "MXE", "SE", "A3SS", "RI"]
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=4.7,
                      markerfacecolor=COLORS[c], markeredgewidth=0,
                      label=f"{c} (n = {counts[c]:,})") for c in legend_order]
    fig.legend(handles=handles, ncol=2, loc="upper left", bbox_to_anchor=(.135, .99),
               frameon=False, fontsize=8.5, handletextpad=.5, columnspacing=1.7, labelspacing=.65)
    stem = output / "figures/rMATS_JC_volcano_by_eventtype"
    for ext in ["pdf", "svg"]:
        fig.savefig(stem.with_suffix("."+ext))
    fig.savefig(stem.with_suffix(".png"), dpi=200)
    fig.savefig(stem.with_suffix(".tiff"), dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    data.to_csv(table_out, sep="\t", index=False)
    versions = {"Python": platform.python_version(), "pandas": pd.__version__,
                "NumPy": np.__version__, "matplotlib": matplotlib.__version__}
    params = {"input": "Previously saved JC volcano table", "FDR_threshold_inclusive": .05,
              "abs_delta_PSI_threshold_inclusive": .10, "significant_total": int(significant.sum()),
              "colour_by": "event type for significant events; grey otherwise",
              **{f"colour_{k}": v for k, v in COLORS.items()},
              "font": font, "width_inches": 5.8, "height_inches": 5.6, "TIFF_dpi": 600,
              "TIFF_compression": "LZW", "significant_point_alpha": .85,
              "background_point_alpha": .35, "drawing_order_seed": 42,
              "FDR_plot_transform": "Reused saved neg_log10_FDR_plot without changes",
              **versions}
    parameter_file = output / "metadata/plotting_parameters_by_eventtype.tsv"
    pd.DataFrame(params.items(), columns=["parameter", "value"]).to_csv(parameter_file, sep="\t", index=False)
    caption = ("Genome-wide JC differential-splicing events, ADHD (n=6) versus HDFn (n=3). "
               "Significant events (FDR ≤ 0.05 and |ΔPSI| ≥ 0.10) are coloured by event type: "
               "SE blue, A5SS orange, A3SS green, MXE vermilion, RI purple. Non-significant events "
               "are light grey. Negative/positive ΔPSI indicates lower/higher inclusion of the "
               "rMATS-defined event form in ADHD, respectively. Dashed lines indicate the thresholds. "
               "All saved plotted coordinates and original FDR values are unchanged; no new clipping "
               "or statistical analysis was applied. The saved table contains no zero FDR values "
               "among plotted events. Significant total: 4,533.\n")
    if q[included].eq(0).any():
        caption = caption.replace("The saved table contains no zero FDR values among plotted events.",
                                  "Zero FDR values retain their finite plotting replacement from the saved table.")
    (output / "figures/figure_legend_by_eventtype.txt").write_text(caption, encoding="utf-8")
    for p, before in original_hashes.items():
        if digest(Path(p)) != before:
            raise RuntimeError(f"Original file changed: {Path(p).name}")
    result = {"plotted_events": int(included.sum()), "significant_events": int(significant.sum()),
              "non_significant_events": int(background.sum()), "significant_by_type": observed,
              "source_table_sha256": original_hashes[str(source)], "original_files_unchanged": True,
              "coordinates_reused": True, "execution_platform": platform.platform(), "versions": versions}
    (output / "metadata/volcano_by_eventtype_validation.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
