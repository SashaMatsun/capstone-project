# Workflow

`Snakefile` defines the complete Snakemake pipeline. Its rules:

1. convert the downloaded RDS count object to H5AD;
2. assess per-cell metrics, metadata consistency, and donor-pair coverage;
3. extract per-cell and donor-level ISG15 expression;
4. compare matched control and stimulated donor measurements;
5. populate and render the Quarto report.

The workflow is normally launched through `pixi run reproduce`. To inspect the
planned jobs without running them, use:

```bash
pixi run -e pipeline dry-run
```
