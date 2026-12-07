# Report

This directory contains:

- `isg15-report.qmd`: Quarto source containing the narrative, captions, and
  placeholders for generated tables and statistics;
- `references.bib`: citations for the dataset and original study;
- `isg15-report.html`: generated self-contained report, excluded from Git.

During `pixi run reproduce`, `scripts/prepare_report.py` fills the template from
the current QC and paired-analysis outputs. Quarto then renders the populated
document without a Jupyter kernel. Snakemake rebuilds the report whenever its
source or any contributing result changes.
