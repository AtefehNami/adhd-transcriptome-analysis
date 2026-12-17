#!/usr/bin/env python3
"""Plot completed rMATS JC results; never fit tests or recalculate FDR."""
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
HIGH = "Higher inclusion in ADHD"
LOW = "Lower inclusion in ADHD"
NS = "Non-significant"
EXCLUDED = "Excluded: missing or invalid FDR/delta_PSI"
COLORS = {HIGH: "#B65B60", LOW: "#517FA2", NS: "#C8C8C8"}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_events(input_dir):
    frames, inventory = [], []
    for event_type in EXPECTED:
        path = input_dir / f"{event_type}.MATS.JC.txt"
        before = sha256(path)
        raw = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        required = ["ID", "GeneID", "geneSymbol", "IncLevelDifference", "PValue", "FDR"]
        missing = set(required) - set(raw.columns)
        if missing:
            raise ValueError(f"Missing columns in {path.name}: {sorted(missing)}")
        if "ID.1" in raw and not raw["ID"].equals(raw["ID.1"]):
            raise ValueError(f"The two rMATS ID columns differ in {path.name}")
        if raw["ID"].str.strip().eq("").any():
            raise ValueError(f"Empty event ID in {path.name}")
        input_rows = len(raw)
        raw = raw.drop_duplicates()
        if raw["ID"].duplicated().any():
            raise ValueError(f"Conflicting repeated event IDs in {path.name}")
        frame = raw[required].rename(columns={
            "ID": "event_id", "GeneID": "gene_id", "geneSymbol": "gene_symbol",
            "IncLevelDifference": "delta_PSI_original", "PValue": "PValue_original",
            "FDR": "FDR_original",
        }).copy()
        frame.insert(0, "event_type", event_type)
        frame.insert(0, "event_key", event_type + ":" + frame["event_id"])
        frames.append(frame)
        inventory.append({"file": path.name, "sha256": before, "input_rows": input_rows,
                          "unique_rows": len(raw), "exact_duplicate_rows_removed": input_rows-len(raw)})
    return pd.concat(frames, ignore_index=True), inventory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--confirm-group1-adhd", action="store_true", required=True,
                        help="Confirm original rMATS b1=ADHD (n=6), b2=HDFn (n=3).")
    args = parser.parse_args()
    source, output = args.input_dir.resolve(), args.output_dir.resolve()
    if output == source or source in output.parents:
        raise ValueError("Output must be outside the original rMATS output directory")
    for folder in ["figures", "tables", "metadata"]:
        (output / folder).mkdir(parents=True, exist_ok=True)
    data, inventory = read_events(source)
    if data["event_key"].duplicated().any():
        raise ValueError("Combined event keys are not unique")
    q = pd.to_numeric(data["FDR_original"], errors="coerce").astype(float)
    d = pd.to_numeric(data["delta_PSI_original"], errors="coerce").astype(float)
    missing = q.isna() | d.isna()
    valid = np.isfinite(q) & q.between(0, 1) & np.isfinite(d) & d.between(-1, 1)
    data["delta_PSI"] = d
    data["included_in_plot"] = valid
    data["exclusion_reason"] = np.select(
        [valid, missing], ["", "Missing or nonnumeric FDR/delta_PSI"],
        default="Nonfinite or out-of-range FDR/delta_PSI")
    data["significance_category"] = np.select(
        [~valid, valid & q.le(.05) & d.ge(.10), valid & q.le(.05) & d.le(-.10)],
        [EXCLUDED, HIGH, LOW], default=NS)
    positive = q[valid & q.gt(0)]
    # Work in log space, avoiding underflow when the smallest positive FDR is tiny.
    # Only zero FDRs are replaced: one log10 unit above the largest finite value.
    zero_y = float(-np.log10(positive.min()) + 1) if len(positive) else 16.0
    y = pd.Series(np.nan, index=data.index, dtype=float)
    pos_mask = valid & q.gt(0)
    y.loc[pos_mask] = -np.log10(q.loc[pos_mask])
    y.loc[valid & q.eq(0)] = zero_y
    data["neg_log10_FDR_plot"] = y
    data["zero_FDR_replaced_for_plot"] = valid & q.eq(0)
    summaries = []
    for event_type in [*EXPECTED, "Total"]:
        mask = pd.Series(True, index=data.index) if event_type == "Total" else data["event_type"].eq(event_type)
        counts = data.loc[mask, "significance_category"].value_counts()
        high, low = int(counts.get(HIGH, 0)), int(counts.get(LOW, 0))
        summaries.append({"event_type": event_type, "unique_input_events": int(mask.sum()),
                          "tested_events_plotted": int((mask & valid).sum()),
                          "higher_inclusion_ADHD": high, "lower_inclusion_ADHD": low,
                          "significant_total": high+low, "non_significant": int(counts.get(NS, 0)),
                          "excluded_total": int((mask & ~valid).sum()),
                          "excluded_missing_or_nonnumeric": int((mask & missing).sum()),
                          "excluded_other_invalid": int((mask & ~valid & ~missing).sum()),
                          "zero_FDR_plotted": int((mask & valid & q.eq(0)).sum())})
    summary = pd.DataFrame(summaries)
    summary.to_csv(output / "tables/event_count_summary.tsv", sep="\t", index=False)
    pd.DataFrame(inventory).to_csv(output / "metadata/input_file_manifest.tsv", sep="\t", index=False)
    observed = summary.set_index("event_type")["significant_total"].to_dict()
    if any(observed[t] != n for t, n in EXPECTED.items()):
        raise ValueError(f"Significant counts differ from expected. Investigate before export: {observed}")
    data.to_csv(output / "tables/rMATS_JC_volcano_data.tsv", sep="\t", index=False, na_rep="NA")
    if not np.isfinite(y[valid]).all():
        raise ValueError("Nonfinite plotted coordinates")
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in ["Arial", "Liberation Sans", "DejaVu Sans"] if f in fonts), "DejaVu Sans")
    plt.rcParams.update({"font.family": font, "font.size": 9, "axes.labelsize": 10,
                         "xtick.labelsize": 9, "ytick.labelsize": 9,
                         "axes.linewidth": .7, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "svg.fonttype": "none", "savefig.facecolor": "white"})
    fig, ax = plt.subplots(figsize=(5.8, 5.6), facecolor="white")
    fig.subplots_adjust(left=.14, right=.97, bottom=.13, top=.79)
    for category, alpha, size in [(NS, .35, 4), (LOW, .65, 7), (HIGH, .65, 7)]:
        selected = data["significance_category"].eq(category)
        ax.scatter(d[selected], y[selected], s=size, c=COLORS[category], alpha=alpha,
                   linewidths=0, edgecolors="none", rasterized=False)
    for x in [-.10, .10]:
        ax.axvline(x, color="#777777", linestyle=(0, (4, 3)), linewidth=.65, zorder=0)
    ax.axhline(-np.log10(.05), color="#777777", linestyle=(0, (4, 3)), linewidth=.65, zorder=0)
    ax.set(xlabel="ΔPSI (ADHD − HDFn)", ylabel="−log$_{10}$(FDR)", xlim=(-1.03, 1.03),
           ylim=(-.6, max(3, float(y[valid].max())*1.045)))
    ax.set_xticks([-1, -.5, 0, .5, 1])
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(direction="out", width=.7, length=3)
    counts = data["significance_category"].value_counts()
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=4.7,
                      markerfacecolor=COLORS[c], markeredgewidth=0,
                      label=f"{c} (n = {counts.get(c, 0):,})") for c in [HIGH, LOW, NS]]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.135, .99),
               frameon=False, fontsize=9, handletextpad=.6, labelspacing=.55)
    stem = output / "figures/rMATS_JC_volcano"
    fig.savefig(stem.with_suffix(".pdf"))
    fig.savefig(stem.with_suffix(".svg"))
    fig.savefig(stem.with_suffix(".png"), dpi=200)
    fig.savefig(stem.with_suffix(".tiff"), dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    versions = {"Python": platform.python_version(), "pandas": pd.__version__,
                "NumPy": np.__version__, "matplotlib": matplotlib.__version__}
    (output / "metadata/software_versions.json").write_text(json.dumps(versions, indent=2)+"\n", encoding="utf-8")
    zeros = int((valid & q.eq(0)).sum())
    params = {"comparison": "ADHD (n=6) versus HDFn (n=3)", "count_type": "JC",
              "delta_PSI_direction": "ADHD minus HDFn; original b1 minus b2",
              "FDR_threshold_inclusive": .05, "abs_delta_PSI_threshold_inclusive": .10,
              "width_inches": 5.8, "height_inches": 5.6, "TIFF_dpi": 600,
              "TIFF_compression": "LZW", "font": font, "vector_points_rasterized": False,
              "zero_FDR_rule": "Only zeros placed at max finite -log10(FDR) + 1; fallback 16 if no positive FDR",
              "zero_FDR_plot_y": zero_y, "zero_FDR_replacements": zeros,
              "positive_FDR_clipping": "none", "event_identity": "event_type:event_id",
              "duplicate_policy": "Remove exact repeated rows; abort on conflicting repeated IDs",
              "invalid_policy": "Exclude nonnumeric/nonfinite FDR or delta_PSI; FDR outside [0,1]; delta_PSI outside [-1,1]",
              "expected_significant_total": 4533, **versions}
    parameters = output / "metadata/plotting_parameters.tsv"
    pd.DataFrame(params.items(), columns=["parameter", "value"]).to_csv(parameters, sep="\t", index=False)
    total = summaries[-1]
    handling = (f"Zero FDRs (n={zeros}) are displayed at -log10(FDR)={zero_y:.4g}; all positive FDRs are shown without clipping."
                if zeros else "No FDR values were zero; no FDR values were replaced or clipped.")
    caption = ("Genome-wide differential alternative splicing from rMATS junction counts (JC). "
               "ADHD (n=6) was compared with HDFn (n=3). Each point represents one evaluable event "
               "across SE, A5SS, A3SS, MXE and RI. ΔPSI is ADHD minus HDFn. Muted red and blue "
               "indicate higher and lower inclusion, respectively, of the rMATS-defined event form "
               "in ADHD; the specific splice form depends on event type. Significance requires "
               "FDR ≤ 0.05 and |ΔPSI| ≥ 0.10 (dashed thresholds); other evaluable events are grey. "
               "Original rMATS FDR values were used without recomputation. "
               f"{total['tested_events_plotted']:,} events are plotted; {total['excluded_total']} excluded for missing/invalid FDR or ΔPSI. "
               + handling + "\n")
    (output / "figures/figure_legend.txt").write_text(caption, encoding="utf-8")
    for item in inventory:
        if sha256(source / item["file"]) != item["sha256"]:
            raise RuntimeError("An original input changed during plotting")
    (output / "metadata/run_validation.json").write_text(json.dumps({
        "status": "complete", "input_hashes_unchanged": True, "expected_counts_match": True,
        "all_plotted_coordinates_finite": True, "summary": total,
        "execution_platform": platform.platform()}, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(total, indent=2))


if __name__ == "__main__":
    main()
