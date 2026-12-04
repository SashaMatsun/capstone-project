"""Report count-matrix QC for all cells, with plots for configured cell types."""
import argparse
import json
import logging
from pathlib import Path
import tempfile

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
import yaml


def assess_quality(adata, config):
    """Return per-cell QC, sample summaries, pairing and metadata comparisons."""
    columns = [config["donor_column"], config["condition_column"], config["cell_type_column"]]
    if len(set(columns)) != 3 or not set(columns).issubset(adata.obs.columns):
        raise ValueError("Config must identify three distinct, existing grouping columns.")
    labels = adata.obs[columns]
    if labels.isna().any().any() or labels.astype(str).apply(
            lambda column: column.str.strip().eq("")).any().any():
        raise ValueError("Grouping labels must be complete.")
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Cell and gene identifiers must be unique.")
    if not adata.n_obs or not adata.n_vars:
        raise ValueError("The dataset is empty.")
    conditions = [config["control_condition"], config["stimulated_condition"]]
    types = config["cell_types"]
    if (not isinstance(types, list) or not types
            or not all(isinstance(value, str) for value in types)
            or len(set(types)) != len(types)):
        raise ValueError("cell_types must be a nonempty list of unique labels.")
    if len(set(conditions)) != 2 or not set(conditions).issubset(set(labels.iloc[:, 1])):
        raise ValueError("Two distinct configured conditions must exist in the dataset.")
    if not set(types).issubset(set(labels.iloc[:, 2])):
        raise ValueError("A configured cell type is missing.")
    prefix = config["qc"]["mitochondrial_prefix"]
    if not isinstance(prefix, str) or not prefix:
        raise ValueError("qc.mitochondrial_prefix must be a nonempty string.")

    counts = adata.layers["counts"]
    if sparse.issparse(counts):
        counts = sparse.csr_matrix(counts, copy=True)
        counts.sum_duplicates()
        counts.eliminate_zeros()
        values = counts.data
        detected = counts.getnnz(axis=1)
    else:
        values = np.asarray(counts)
        detected = np.count_nonzero(values, axis=1)
    if (not np.isfinite(values).all() or (values < 0).any()
            or not np.equal(values, np.floor(values)).all()):
        raise ValueError("QC requires finite, nonnegative integer RNA counts.")
    total = np.asarray(counts.sum(axis=1, dtype=np.float64)).ravel()
    mito = np.asarray(adata.var_names.str.startswith(prefix))
    mito_fraction = np.full(adata.n_obs, np.nan)
    if mito.any():
        mito_counts = np.asarray(counts[:, mito].sum(axis=1, dtype=np.float64)).ravel()
        np.divide(100 * mito_counts, total, out=mito_fraction, where=total > 0)

    cells = labels.astype(str).copy()
    cells.columns = ["patient", "condition", "cell_type"]
    cells.insert(0, "cell_id", adata.obs_names.astype(str))
    cells["total_counts"] = total
    cells["n_genes_detected"] = detected
    cells["pct_counts_mt"] = mito_fraction
    cells["zero_total_counts"] = total == 0
    comparisons = []
    for stored, metric in (("nCount_RNA", "total_counts"),
                           ("nFeature_RNA", "n_genes_detected")):
        report = {"stored_column": stored, "computed_metric": metric,
                  "status": "unavailable", "n_compared": 0,
                  "n_mismatched": None, "n_uncomparable": adata.n_obs,
                  "max_abs_difference": None}
        if stored in adata.obs:
            existing = pd.to_numeric(adata.obs[stored], errors="coerce").to_numpy(dtype=float)
            comparable = np.isfinite(existing)
            differences = cells[metric].to_numpy() - existing
            n_mismatched = int(np.count_nonzero(differences[comparable]))
            report.update(
                status="match" if comparable.all() and n_mismatched == 0 else "review",
                n_compared=int(comparable.sum()), n_mismatched=n_mismatched,
                n_uncomparable=int((~comparable).sum()),
                max_abs_difference=float(np.max(np.abs(differences[comparable]))) if comparable.any() else None,
            )
            cells[f"stored_{stored}"] = existing
            cells[f"delta_{stored}"] = differences
        comparisons.append(report)

    summary = cells.groupby(["patient", "condition", "cell_type"], observed=True).agg(
        n_cells=("cell_id", "size"),
        median_total_counts=("total_counts", "median"),
        q25_total_counts=("total_counts", lambda x: x.quantile(0.25)),
        q75_total_counts=("total_counts", lambda x: x.quantile(0.75)),
        median_genes_detected=("n_genes_detected", "median"),
        q25_genes_detected=("n_genes_detected", lambda x: x.quantile(0.25)),
        q75_genes_detected=("n_genes_detected", lambda x: x.quantile(0.75)),
        median_pct_counts_mt=("pct_counts_mt", "median"),
        n_zero_total_counts=("zero_total_counts", "sum"),
    )
    # Include absent groups explicitly as zero cells, with undefined QC medians.
    grid = pd.MultiIndex.from_product(
        [sorted(cells.patient.unique()), conditions, sorted(cells.cell_type.unique())],
        names=["patient", "condition", "cell_type"])
    summary = summary.reindex(grid)
    for column in ("n_cells", "n_zero_total_counts"):
        summary[column] = summary[column].fillna(0).astype(int)
    summary = summary.reset_index()
    selected = summary[summary.cell_type.isin(types)]
    pairs = selected.pivot(index=["patient", "cell_type"], columns="condition", values="n_cells")
    pairs = pairs.reindex(columns=conditions).rename(
        columns={conditions[0]: "n_cells_control", conditions[1]: "n_cells_stimulated"})
    pairs["complete_pair"] = (pairs > 0).all(axis=1)
    pairs = pairs.reset_index()
    return cells, summary, pairs, pd.DataFrame(comparisons), {
        "n_cells": adata.n_obs, "n_genes": adata.n_vars,
        "n_mitochondrial_genes": int(mito.sum()),
        "mitochondrial_prefix": prefix,
        "mitochondrial_fraction_status": "available_for_retained_features" if mito.any() else "unavailable_no_matching_genes",
        "metric_scope": "Counts and detected genes are calculated from features retained in the input H5AD.",
        "filtering_applied": False,
        "metadata_comparison": "Exact equality of recomputed and stored values; differences are reported for review.",
        "n_complete_selected_pairs": int(pairs.complete_pair.sum()),
        "n_incomplete_selected_pairs": int((~pairs.complete_pair).sum()),
        "n_zero_total_count_cells": int((total == 0).sum()),
        "conditions": conditions,
        "cell_types_plotted": types,
    }


def plot_quality(cells, config, destination):
    types = config["cell_types"]
    conditions = [config["control_condition"], config["stimulated_condition"]]
    donors = sorted(cells.patient.unique())
    fig, axes = plt.subplots(len(types), 2, figsize=(13, 4 * len(types)), squeeze=False)
    colors = ["#397DA8", "#D27A3E"]
    for row, cell_type in enumerate(types):
        for col, (metric, title) in enumerate([
            ("total_counts", "Total RNA counts per cell"),
            ("n_genes_detected", "Detected genes per cell")]):
            ax = axes[row, col]
            subset = cells[cells.cell_type == cell_type]
            for offset, (condition, color) in enumerate(zip(conditions, colors)):
                groups = [subset.loc[(subset.patient == donor) & (subset.condition == condition), metric].to_numpy()
                          for donor in donors]
                boxes = ax.boxplot(groups, positions=np.arange(len(donors)) + (offset - 0.5) * 0.32,
                                   widths=0.27, patch_artist=True, showfliers=False,
                                   manage_ticks=False)
                for box in boxes["boxes"]:
                    box.set_facecolor(color)
                ax.plot([], [], color=color, linewidth=7, label=condition)
            ax.set_xticks(np.arange(len(donors)), [d.removeprefix("patient_") for d in donors])
            ax.set_xlabel("Donor")
            ax.set_ylabel("Count")
            ax.set_title(f"{cell_type}\n{title}")
            ax.set_yscale("symlog", linthresh=1)
            ax.legend(frameon=False)
            ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Cell quality by donor and condition", fontsize=15)
    fig.text(0.5, 0.01, "Boxes show median and interquartile range; whiskers extend to 1.5 IQR. Outlier points omitted from display. All cells retained.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.045, 1, 0.96))
    fig.savefig(destination, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    with args.config.open(encoding="utf-8") as stream:
        config = yaml.safe_load(stream)
    data = ad.read_h5ad(args.input)
    cells, samples, pairs, consistency, report = assess_quality(data, config)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output_dir) as directory:
        temp = Path(directory)
        for name, table in (("per_cell.tsv", cells), ("sample_summary.tsv", samples),
                            ("donor_pairs.tsv", pairs), ("metadata_consistency.tsv", consistency)):
            table.to_csv(temp / name, sep="\t", index=False, na_rep="NA", float_format="%.12g")
        (temp / "overview.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        plot_quality(cells, config, temp / "distributions.png")
        for path in temp.iterdir():
            path.replace(args.output_dir / path.name)
    logging.info("QC completed for %s cells. Mitochondrial status: %s",
                 data.n_obs, report["mitochondrial_fraction_status"])
    logging.info("Metadata comparison:\n%s", consistency.to_string(index=False))
    logging.info("Selected pairs: %s complete, %s incomplete",
                 report["n_complete_selected_pairs"], report["n_incomplete_selected_pairs"])


if __name__ == "__main__":
    main()
