# IFN-β stimulation effect on lupus PBMCs

This project tests whether IFN-β stimulation changes **ISG15 expression in
CD14+ monocytes** from eight lupus donors. Control and stimulated cells are
matched by donor, making the donor the biological replicate.

The workflow downloads the archived Kang et al. single-cell dataset, verifies
its checksum, converts the RDS file to H5AD, assesses data quality, extracts
ISG15 expression, performs the paired donor-level comparison, and renders a
self-contained Quarto report.

Author: Aleksandr Matsun
([ORCID 0000-0002-1518-8240](https://orcid.org/0000-0002-1518-8240))

## Main outputs

After a successful run, the principal outputs are:

- `reports/isg15-report.html`: self-contained analysis report;
- `results/paired_expression.tsv`: control and stimulated CPM and log₂ fold
  change for every donor;
- `results/paired_summary.tsv`: paired-test summary;
- `results/paired_expression.png`: paired donor-level expression figure;
- `results/qc/`: per-cell and donor-level QC tables, summary JSON, and QC
  figure.

Generated data, results, and HTML are ignored by Git because the workflow can
rebuild them.

## Study results

Across eight matched lupus donors, ISG15 expression in CD14+ monocytes increased after IFN-b stimulation in all eight donors. The median within-donor log fold change was 7.1765. A two-sided exact sign test gave p = 0.0078125.

## Reproduce with Pixi

This is the recommended way to run the project on Linux or macOS. It requires
[Git](https://git-scm.com/), [Pixi](https://pixi.prefix.dev/latest/), and an
internet connection for the first run.

1. Clone the repository and enter it:

   ```bash
   git clone https://github.com/SashaMatsun/capstone-project.git
   cd capstone-project
   ```

2. Install the exact environment recorded in `pixi.lock`:

   ```bash
   pixi install --locked
   ```

3. Reproduce the complete analysis and report:

   ```bash
   pixi run reproduce
   ```

4. Open the report:

   ```bash
   open reports/isg15-report.html       # macOS
   xdg-open reports/isg15-report.html   # Linux desktop
   ```

The `reproduce` task downloads and verifies the input data before running
Snakemake. Re-running it is safe: Snakemake rebuilds only outputs whose inputs
have changed. The GitHub Actions workflow in `.github/workflows/reproduce.yml`
runs the same command from a fresh Linux checkout on every push and pull
request. Useful local checks are:

```bash
pixi run verify-data
pixi run -e pipeline dry-run
pixi run -e pipeline python -m unittest discover -s tests
```

## Reproduce with Docker

Docker provides the locked Linux software environment. The repository is
mounted into the container so that generated outputs remain available on the
host. These commands require Docker Desktop or Docker Engine and an internet
connection.

1. Clone the repository, enter it, and build the `pipeline` environment:

   ```bash
   git clone https://github.com/SashaMatsun/capstone-project.git
   cd capstone-project
   docker build --platform linux/amd64 \
     -f containers/Dockerfile \
     --build-arg ENV_NAME=pipeline \
     -t capstone-project:0.1.0 .
   ```

2. Mount the checkout and run the complete workflow:

   ```bash
   docker run --rm --platform linux/amd64 \
     -v "$PWD:/work" -w /work \
     capstone-project:0.1.0 \
     bash -ec '
       python scripts/download_data.py
       snakemake --snakefile workflow/Snakefile --cores 2 --rerun-incomplete
     '
   ```

3. Inspect `reports/isg15-report.html` and the files under `results/` on the
   host. The container contains the software environment; the mounted checkout
   supplies the analysis code and receives the outputs.

The explicit `linux/amd64` platform also works on Apple Silicon through Docker
Desktop's emulation and matches the Linux platform represented in the locked
pipeline environment.

## Run remotely with Apptainer

Apptainer is useful on Linux clusters where Docker is unavailable. The supplied
`containers/apptainer.def` builds from the Docker image named in its `From:`
line, so that image must first be available in the referenced registry. Ask the
cluster administrator whether image builds are allowed on a login node.

1. On a Linux system with Apptainer, clone the repository and enter it:

   ```bash
   git clone https://github.com/SashaMatsun/capstone-project.git
   cd capstone-project
   ```

2. Build the Apptainer image from the definition file:

   ```bash
   apptainer build containers/capstone-project_0.1.0.sif \
     containers/apptainer.def
   ```

   If the Docker image is available only in a local Docker daemon on the same
   machine, it can instead be converted directly:

   ```bash
   apptainer build containers/capstone-project_0.1.0.sif \
     docker-daemon://capstone-project:0.1.0
   ```

3. Run the workflow from the repository directory:

   ```bash
   apptainer exec \
     --bind "$PWD:/work" --pwd /work \
     containers/capstone-project_0.1.0.sif \
     bash -ec '
       python scripts/download_data.py
       snakemake --snakefile workflow/Snakefile --cores 2 --rerun-incomplete
     '
   ```

On a scheduled cluster, place the `apptainer exec` command in the scheduler
script and set `--cores` to the CPUs requested from the scheduler. If compute
nodes cannot access the internet, run the download step on a connected login
node first, verify it with `python scripts/download_data.py --verify-only`, and
then submit the Snakemake command.

## Repository structure

| Path | Contents |
|---|---|
| `config/` | Gene, cell type, metadata-column, condition, and QC settings |
| `data/raw/` | Checksum-verified Zenodo RDS input, downloaded at runtime |
| `data/processed/` | H5AD file converted from the RDS input |
| `metadata/` | Data source, license, provenance, and checksum records |
| `scripts/` | Python programs for download, conversion, QC, analysis, and report preparation |
| `workflow/` | Snakemake workflow connecting all analysis steps |
| `results/` | Generated QC, expression, statistical, figure, and log outputs |
| `reports/` | Quarto report source, bibliography, and generated HTML |
| `tests/` | Unit tests for QC and paired-analysis behavior |
| `containers/` | Docker and Apptainer image recipes |
| `notebooks/` | Reserved for exploratory notebooks; currently empty |
| `docs/` | Reserved for additional project documentation |
| `envs/` | Reserved for optional Conda environment exports |

## Data provenance

The input is Daniel Dimitrov's archived *SingleCellExperiment Object for Kang
et al., 2018 PBMCs data*, version 1
([Zenodo DOI 10.5281/zenodo.10069528](https://doi.org/10.5281/zenodo.10069528)).
The original study is Kang et al.
([DOI 10.1038/nbt.4042](https://doi.org/10.1038/nbt.4042), GEO GSE96583).
The dataset is distributed under CC BY 4.0.

`metadata/sources.tsv` records the source URL, Zenodo MD5, destination,
license, DOI, and original study accession. `metadata/checksums.sha256` records
the project SHA-256 for the same RDS bytes. The download script verifies both
hashes before the data enters the workflow.

## Citation and license

Citation metadata for this project is in `CITATION.cff`. The project license is
CC BY 4.0; see `LICENSE`.

---

Project layout generated from the Reproducible and Open Science project
template maintained by the
[Khan Lab](https://github.com/khan-lab/cbio7501-f26/tree/main/templates/cookiecutter-repro-project).
