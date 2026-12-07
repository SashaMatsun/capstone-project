# Analysis scripts

The Python programs in this directory implement the reproducible workflow:

- `download_data.py`: downloads the Zenodo RDS file and verifies its MD5 and
  SHA-256;
- `convert_data.py`: converts the RDS count object to H5AD and validates the
  round trip;
- `assess_quality.py`: computes QC metrics, sample summaries, donor-pair
  coverage, consistency checks, and the QC figure;
- `extract_expression.py`: extracts ISG15 counts and CPM for CD14+ monocytes and
  aggregates them by donor and condition;
- `compare_paired_expression.py`: creates matched donor fold changes, the sign
  test summary, and the paired figure;
- `prepare_report.py`: fills the static Quarto template from the generated
  tables and software versions.

Snakemake supplies each script's inputs and outputs. The complete sequence is
run with `pixi run reproduce` from the repository root.
