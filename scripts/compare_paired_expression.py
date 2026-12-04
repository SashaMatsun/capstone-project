"""Compare donor-level CPM between matched conditions within each cell type."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binomtest
import yaml


def compare(donors, qc, config):
    keys = ["cell_type", "patient"]
    qc = qc.set_index(keys, verify_integrity=True).sort_index()
    if (qc.empty or not qc["complete_pair"].eq(True).all()
            or set(qc.index.get_level_values("cell_type")) != set(config["cell_types"])):
        raise ValueError("Expected complete QC pairs for every selected cell type.")
    conditions = [config["control_condition"], config["stimulated_condition"]]
    if set(donors.condition) != set(conditions) or set(donors.gene) != {config["gene"]}:
        raise ValueError("Expression conditions or gene differ from configuration.")
    paired = qc[["n_cells_control", "n_cells_stimulated"]].copy()
    for condition, label in zip(conditions, ["control", "stimulated"]):
        group = donors.loc[donors.condition == condition].set_index(keys, verify_integrity=True)
        counts = paired[f"n_cells_{label}"]
        if (not group.sort_index().index.equals(qc.index) or (counts <= 0).any()
                or not group.n_cells.reindex(qc.index).eq(counts).all()):
            raise ValueError(f"Donors or cell counts disagree with QC for {condition}.")
        paired[f"cpm_{label}"] = group.cpm
    values = paired[["cpm_control", "cpm_stimulated"]]
    if not np.isfinite(values).all().all() or (values <= 0).any().any():
        raise ValueError("Log fold changes require finite positive CPM in both conditions.")
    paired["gene"] = config["gene"]
    paired["log2_fold_change"] = np.log2(paired.cpm_stimulated / paired.cpm_control)
    summaries = []
    for cell_type, group in paired.groupby(level="cell_type"):
        changes = group.log2_fold_change
        up, down = int((changes > 0).sum()), int((changes < 0).sum())
        summaries.append(dict(cell_type=cell_type, gene=config["gene"], n_pairs=len(group),
                              n_increased=up, n_decreased=down, n_tied=len(group)-up-down,
                              median_log2_fold_change=changes.median(),
                              test="two-sided exact sign test",
                              p_value=binomtest(up, up+down).pvalue if up+down else np.nan))
    return paired.reset_index(), pd.DataFrame(summaries)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["donors", "qc", "config", "pairs", "summary", "figure"]:
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    config = yaml.safe_load(args.config.read_text())
    pairs, summary = compare(pd.read_csv(args.donors, sep="\t"), pd.read_csv(args.qc, sep="\t"), config)
    groups = pairs.groupby("cell_type", sort=True)
    fig, axes = plt.subplots(groups.ngroups, 1, figsize=(5, 4 * groups.ngroups), squeeze=False,
                             layout="constrained")
    for ax, (cell_type, group) in zip(axes.flat, groups):
        ax.plot([0, 1], group[["cpm_control", "cpm_stimulated"]].to_numpy().T,
                marker="o", alpha=0.7, color="#28758a")
        ax.set(xticks=[0, 1], xticklabels=[config["control_condition"], config["stimulated_condition"]],
               xlim=(-0.2, 1.2), yscale="log", ylabel=f"{config['gene']} (CPM)",
               title=f"{cell_type} · {len(group)} paired donors")
    fig.savefig(args.figure, dpi=200)
    plt.close(fig)
    for frame, path in [(pairs, args.pairs), (summary, args.summary)]:
        frame.to_csv(path, sep="\t", index=False, float_format="%.12g", na_rep="NA")


if __name__ == "__main__":
    main()
