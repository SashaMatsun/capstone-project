"""Fill the Quarto template from the analysis outputs, ready for static rendering."""
import argparse
import json
import platform
import subprocess
from importlib.metadata import version
from pathlib import Path
from string import Template

import pandas as pd


def cohort_table(samples):
    rows = []
    for label, conditions in [("Control", ["ctrl"]), ("Stimulated", ["stim"]),
                              ("Overall", ["ctrl", "stim"])]:
        subset = samples.loc[samples.condition.isin(conditions) & samples.n_cells.gt(0)]
        monocytes = subset.loc[subset.cell_type.eq("CD14+ Monocytes"), "n_cells"]
        rows.append([label, subset.patient.nunique(), f"{subset.n_cells.sum():,}",
                     f"{monocytes.sum():,}"])
    return pd.DataFrame(rows, columns=["Condition", "Donors", "PBMCs", "CD14+ monocytes"])


def qc_table(samples):
    mono = samples.loc[samples.cell_type.eq("CD14+ Monocytes")]
    metrics = [("n_cells", "Cells", ",.0f"), ("median_total_counts", "Median counts", ",.1f"),
               ("median_genes_detected", "Median genes", ",.1f")]
    table = pd.DataFrame(index=sorted(mono.patient.unique()))
    for metric, label, fmt in metrics:
        wide = mono.pivot(index="patient", columns="condition", values=metric)
        for condition in ["ctrl", "stim"]:
            table[f"{label} ({condition})"] = wide[condition].map(lambda value: format(value, fmt))
    return table.rename_axis("Donor").reset_index()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["template", "samples", "overview", "consistency", "pairs", "summary", "output"]:
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    samples = pd.read_csv(args.samples, sep="\t")
    overview = json.loads(args.overview.read_text())
    checks = [
        ("Complete donor pairs", overview["n_complete_selected_pairs"]),
        ("Incomplete donor pairs", overview["n_incomplete_selected_pairs"]),
        ("Cells with zero total counts", overview["n_zero_total_count_cells"]),
        ("Genes with the mitochondrial prefix", overview["n_mitochondrial_genes"]),
    ]
    for row in pd.read_csv(args.consistency, sep="\t").itertuples():
        checks.append((f"{row.stored_column} mismatches / cells compared",
                       f"{row.n_mismatched:,} / {row.n_compared:,}"))

    selection = "cell_type == 'CD14+ Monocytes' and gene == 'ISG15'"
    summary = pd.read_csv(args.summary, sep="\t").query(selection)
    if len(summary) != 1:
        raise ValueError("Expected one ISG15 summary for CD14+ monocytes.")
    target = summary.iloc[0]
    pairs = pd.read_csv(args.pairs, sep="\t").query(selection)
    paired = pairs[["patient", "cpm_control", "cpm_stimulated", "log2_fold_change"]].copy()
    for column in paired.columns[1:]:
        paired[column] = paired[column].map("{:,.2f}".format)
    paired.columns = ["Donor", "Control CPM", "Stimulated CPM", "Log₂ fold change"]

    software = {"Python": platform.python_version(),
                "Quarto": subprocess.check_output(["quarto", "--version"], text=True).strip()}
    for package in ["snakemake", "anndata", "pandas", "scipy", "matplotlib"]:
        software[package] = version(package)
    tables = dict(cohort=cohort_table(samples), qc=qc_table(samples), paired=paired,
                  checks=pd.DataFrame(checks, columns=["Check", "Result"]),
                  software=pd.DataFrame(software.items(), columns=["Software", "Version"]))
    fields = {key: table.to_markdown(index=False, disable_numparse=True)
              for key, table in tables.items()}
    fields.update(n_increased=int(target.n_increased), n_pairs=int(target.n_pairs),
                  median_log2_fold_change=f"{target.median_log2_fold_change:.2f}",
                  p_value=f"{target.p_value:.8g}")
    args.output.write_text(Template(args.template.read_text()).substitute(fields))


if __name__ == "__main__":
    main()
