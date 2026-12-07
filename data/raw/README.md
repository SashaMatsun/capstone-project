# Raw data

The workflow downloads the unmodified Zenodo file
`kang_counts_25k.RDS` into this directory. Its source, DOI, license, provider
MD5, and project SHA-256 are recorded under `metadata/`.

The RDS file is excluded from Git. `python scripts/download_data.py` downloads
and verifies it, and `python scripts/download_data.py --verify-only` checks an
existing copy. Derived files are written under `data/processed/`.
