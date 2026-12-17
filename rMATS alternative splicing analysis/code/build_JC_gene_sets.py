#!/usr/bin/env python3
"""Build the manuscript gene lists from five original rMATS JC event tables."""
import argparse
from collections import defaultdict
from pathlib import Path
import re
import numpy as np
import pandas as pd

EVENTS = ["SE", "A5SS", "A3SS", "MXE", "RI"]
COORDS = {
    "SE": ["exonStart_0base", "exonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
    "A5SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE", "flankingES", "flankingEE"],
    "A3SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE", "flankingES", "flankingEE"],
    "MXE": ["1stExonStart_0base", "1stExonEnd", "2ndExonStart_0base", "2ndExonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
    "RI": ["riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
}
FDR_MAX, DPSI_MIN = .05, .10
MISSING = {"", "NA", "NAN", "NONE", "NULL", "."}

def read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)

def save(frame, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False, na_rep="NA", lineterminator="\n")

def clean(value):
    value = str(value).strip().strip('"')
    return "" if value.upper() in MISSING else value

def stable_id(value):
    return re.sub(r"\.\d+$", "", clean(value))

def number(series, name):
    cleaned = series.map(clean)
    result = pd.to_numeric(cleaned.replace("", np.nan), errors="raise")
    if np.isinf(result.to_numpy(dtype=float)).any():
        raise ValueError(f"Infinite {name}")
    return result

def load_events(directory, method):
    frames, qc = [], []
    for event in EVENTS:
        path = directory / f"{event}.MATS.{method}.txt"
        d = read(path)
        required = ["ID", "GeneID", "geneSymbol", "chr", "strand", "FDR", "IncLevelDifference"] + COORDS[event]
        if set(required) - set(d):
            raise ValueError(f"Missing columns in {path}")
        if d.ID.duplicated().any():
            raise ValueError(f"Duplicate event IDs in {path}")
        if "ID.1" in d and not d.ID.eq(d["ID.1"]).all():
            raise ValueError(f"Annotation/count ID mismatch in {path}")
        d["Event_type"] = event
        d["Event_key"] = event + ":" + d.ID
        d["Ensembl_ID"] = d.GeneID.map(stable_id)
        d["Gene_symbol"] = d.geneSymbol.map(clean)
        d["FDR_numeric"] = number(d.FDR, "FDR")
        d["Delta_PSI"] = number(d.IncLevelDifference, "Delta PSI")
        if ((d.FDR_numeric.notna() & ~d.FDR_numeric.between(0, 1)) |
                (d.Delta_PSI.notna() & ~d.Delta_PSI.between(-1, 1))).any():
            raise ValueError(f"Out-of-range statistics in {path}")
        for col, n in [("IJC_SAMPLE_1", 6), ("SJC_SAMPLE_1", 6), ("IJC_SAMPLE_2", 3), ("SJC_SAMPLE_2", 3)]:
            if not d[col].str.split(",").map(len).eq(n).all():
                raise ValueError(f"Group size mismatch: {path} {col}")
        identified = d.Ensembl_ID.ne("") | d.Gene_symbol.ne("")
        d["Testable"] = identified & d.FDR_numeric.notna() & d.Delta_PSI.notna()
        d["Significant"] = d.Testable & d.FDR_numeric.le(FDR_MAX) & d.Delta_PSI.abs().ge(DPSI_MIN)
        qc.append(dict(Method=method, Event_type=event, Input_rows=len(d),
                       Testable_events=int(d.Testable.sum()), Significant_events=int(d.Significant.sum()),
                       Missing_gene_identity=int((~identified).sum()),
                       Missing_FDR=int(d.FDR_numeric.isna().sum()), Missing_Delta_PSI=int(d.Delta_PSI.isna().sum())))
        frames.append(d)
    return pd.concat(frames, ignore_index=True, sort=False), qc

def assign_genes(jc):
    symbol_ids = defaultdict(set)
    for ensembl, symbol in zip(jc.Ensembl_ID, jc.Gene_symbol):
        if ensembl and symbol:
            symbol_ids[symbol].add(ensembl)
    keys = []
    for ensembl, symbol in zip(jc.Ensembl_ID, jc.Gene_symbol):
        if ensembl:
            keys.append(ensembl)
        elif symbol and len(symbol_ids[symbol]) == 1:
            keys.append(next(iter(symbol_ids[symbol])))
        elif symbol:
            keys.append("SYMBOL:" + symbol)
        else:
            keys.append("")
    jc["Gene_key"] = keys
    return jc

def gene_table(d, significant=False):
    label = "Significant_event_count" if significant else "Testable_event_count"
    rows = []
    for key, g in d.groupby("Gene_key", sort=True):
        symbols = sorted(set(g.Gene_symbol) - {""})
        ids = sorted(set(g.Ensembl_ID) - {""})
        rows.append(dict(Gene_key=key, Gene=";".join(symbols) if symbols else key,
                         Ensembl_ID=";".join(ids), **{label: len(g)},
                         Event_types=";".join(e for e in EVENTS if e in set(g.Event_type)),
                         Minimum_FDR=float(g.FDR_numeric.min()),
                         Maximum_abs_Delta_PSI=float(g.Delta_PSI.abs().max())))
    cols = ["Gene_key", "Gene", "Ensembl_ID", label, "Event_types", "Minimum_FDR", "Maximum_abs_Delta_PSI"]
    return pd.DataFrame(rows, columns=cols)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rmats-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    events, _ = load_events(args.rmats_dir, "JC")
    jc = assign_genes(events)
    background = gene_table(jc.loc[jc.Testable])
    dsg = gene_table(jc.loc[jc.Significant], significant=True)
    if not set(dsg.Gene_key) <= set(background.Gene_key):
        raise ValueError("DSG outside testable gene set")
    save(background, args.output_dir / "rmats_JC_testable_genes.tsv")
    save(dsg, args.output_dir / "rmats_JC_differentially_spliced_genes.tsv")
    print(f"{jc.Significant.sum()} significant JC events, {len(dsg)} DSGs, {len(background)} testable genes")


if __name__ == "__main__":
    main()
