# Reports

Run `pixi run reproduce` from the repository root to build `reports/isg15-report.html`.
Edit the narrative and captions in `isg15-report.qmd` and table formatting in
`scripts/prepare_report.py`. Snakemake fills the template with the current results,
then Quarto renders the populated document into self-contained HTML.
