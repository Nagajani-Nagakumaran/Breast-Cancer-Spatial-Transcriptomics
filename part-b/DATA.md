# Input provenance and local regeneration

Use the [iHBCA v1 source datasets](https://data.humancellatlas.org/hca-bio-networks/breast/atlases/breast-v1-0/source-datasets), not the integrated atlas expression matrix. The analysis uses the study-specific `r1` AnnData files below. Local checksums are collected by `scripts/17_collect_provenance.py`; publication is pending review. A hash computed after analysis identifies the current local file, not an independently authenticated original download.

| Source | Local location | Expected atlas dimensions |
|---|---|---|
| Reed et al. 2024 ([paper](https://doi.org/10.1038/s41588-024-01688-9)) | `data/raw/Reed_2024/ihbca-v1-reed-2024-r1.h5ad` | 803,283 cells; 33,582 raw genes |
| Nee et al. 2023 ([paper](https://doi.org/10.1038/s41588-023-01298-x)) | `data/raw/Nee_2023/ihbca-v1-nee-2023-r1.h5ad` | 230,100 cells; 23,974 raw genes |
| Nee supplementary tables ([PMC10655552](https://pmc.ncbi.nlm.nih.gov/articles/PMC10655552/)) | `NIHMS1930037-supplement-Supplementary_Tables.xlsx` (user-supplied location) | Table 1: 22 sequenced donors; Table 6: reconstructed signature |
| HGNC complete set ([downloads](https://www.genenames.org/download/)) | `part-b/local/reference/hgnc_complete_set.txt` | original snapshot; download date unverified |

Archived workbook SHA-256: `3be5fe34066b52a5115cf8fe43babc71a3729ce42ccd3885e48f5d6353ab687f`. Do not replace inputs merely to obtain a newer version. All raw data, regenerated donor tables, and explicit environment exports stay local and ignored by Git.

## Eligibility regeneration

Run `scripts/00b_build_eligibility.py --workbook /path/to/workbook` in the original PCA environment after committing the script. It reads only H5AD `obs`, matches the 22 Nee donors uniquely by total cell counts, applies the frozen Table 1 precedence and flags, and builds Reed counts and fraction totals from the frozen annotations. For the five excluded Reed donors, fraction fields remain blank to preserve the original schema. The original CSVs are never overwritten; the script writes regenerated copies to `part-b/local/00b_eligibility/`. With existing originals, it checks every field except the historical free-text Nee discrepancy notes. It reports both hashes and byte equality separately. Exact byte identity is not required for the semantic comparison: CSV formatting and historical notes can differ. The original notes remain in the original local file. On a fresh checkout with no original tables, `--install-missing` installs generated tables only if the canonical paths are absent. These files are not a replacement for historical hashed inputs when resuming existing runs. Generate new manifests for fresh reproduction.

## Environment capture

Run `scripts/17_collect_provenance.py --workbook /path/to/workbook`. The package inventories describe the **current** environments; original run versions must be checked against historical manifests. Full conda explicit and pip freeze files remain local pending redaction; only sanitized package inventories and file hashes are intended for review. Never commit raw clinical data or absolute local paths.

Branch-gate remediation and complete figure-generation scripts remain pending. Neither frozen protocol is modified.
