# Data metadata

This directory records the provenance and identity of the raw dataset used by
the project. Both files are committed to Git.

## `sources.tsv`

One row describes `kang_counts_25k.RDS`. Its columns are:

| Column | Meaning |
|---|---|
| `url` | Zenodo download URL for the RDS file |
| `md5` | MD5 published by the data provider |
| `dest` | Expected path of the downloaded raw file |
| `doi` | DOI of the archived dataset |
| `license` | Dataset license |
| `original_study` | Accession of the original Kang et al. study |

## `checksums.sha256`

This file contains the project SHA-256 for the exact RDS bytes. The download
script checks both this value and the provider's MD5. Verify an existing local
copy with:

```bash
pixi run verify-data
```
