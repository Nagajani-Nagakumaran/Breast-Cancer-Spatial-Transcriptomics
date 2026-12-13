# Reproduction guide (Part B)

The original runs are documented in the frozen protocol, individual specifications and aggregate report. This guide is a post-audit release amendment, not a replacement for those specifications. No analytical result was recomputed by the branch-guard change.

## Setup

Clone with full history and fetch both freeze tags. Check out the reviewed release commit/tag (or a branch containing it). Use a fresh checkout separate from historical local run outputs. Do not overwrite old inputs/checkpoints, and never stage `part-b/local/` or `data/raw/`. Verify Git ignore rules before running. Obtain the two study-specific H5ADs, exact HGNC snapshot and Nee workbook described in [DATA.md](DATA.md), and verify their recorded SHA-256s. Create the five environments from `envs/`; see [current inventory](provenance/environment_inventory.json) and [original core versions](provenance/original_run_versions.json) for exact observed versions. Conda environment names below are illustrative; use `conda run -n NAME` or your own executable paths. FinVAE requires a local clean checkout at `part-b/local/reference/invae_source` of https://github.com/theislab/inVAE at revision `6264e24701f9921bdb9830358aff801770f82ea1`, installed in the inVAE environment per the feasibility specification. Check platform compatibility; the original CPU run succeeded despite a torch platform warning.

## Order (from repository root)

| Script | Environment | Action |
|---|---|---|
| 00_metadata_audit.py | partb-audit | `--reed data/raw/Reed_2024/ihbca-v1-reed-2024-r1.h5ad --nee data/raw/Nee_2023/ihbca-v1-nee-2023-r1.h5ad` (optional verification) |
| 00b_build_eligibility.py | partb-aim2-pca | `--workbook /path/to/workbook --install-missing` for fresh local inputs |
| 01_reed_pseudobulk.py | partb-aim2-pca | Primary extraction |
| 02_reed_edger.R | partb-edger | `Rscript --vanilla` |
| 03_reevaluate_precaf.R | partb-edger | External score evaluation |
| 04_secondary_inputs.py | partb-aim2-pca | Secondary input preparation |
| 05_secondary_edger.R | partb-edger | Secondary models |
| 06_aim2_pca.py | partb-aim2-pca | Internal PCA |
| 07_aim2_scvi.py | partb-aim2-scvi | Internal scVI |
| 08_invae_metadata_gate.py, 09_invae_smoke.py | PCA, inVAE respectively | Feasibility checks |
| 10_aim2_invae.py | PCA, inVAE, PCA | `prepare`, `train`, `evaluate` |
| 11_aim2_external.py | PCA, PCA, scVI, inVAE, PCA | `prepare`, `pca`, `scvi`, `invae`, `evaluate` |
| 12_aim2_study_mixing.py | PCA, PCA, scVI, inVAE, PCA | `prepare`, `pca`, `scvi`, `invae`, `evaluate` |
| 13_aim2_signature_exclusion.py | PCA, scVI, inVAE, PCA | `prepare`, `scvi`, `invae`, `evaluate` |
| 14_aim2_shap.py | partb-aim2-pca | `--smoke`, then no arguments |
| 15_aim2_calibration.py | partb-aim2-pca | Post-audit calibration |
| 17_collect_provenance.py | partb-aim2-pca | `--workbook /path/to/workbook` (uses `conda` from PATH; override with `--conda /path/to/conda`) |
| 18_regenerate_figures.py | partb-aim2-scvi | Generate five equivalent report figures plus calibration panel into ignored local folder |

Consult the applicable specification to confirm flags before running; some stages include additional fixed input checks. Outputs are intentionally protected from overwriting. A clean reproduction uses new manifests, not the original historical ones. Some downstream gates verify exact historical values/hashes; a fresh run that differs must stop and be investigated, not have its gates loosened to force agreement. A complete end-to-end fresh reproduction has not been tested. The published aggregates are a record of the original runs, not evidence of bitwise reproducibility across hardware or software.

## Figures and aggregate tables

`18_regenerate_figures.py` reads only committed aggregate tables. It checks expected model order and finite metrics and writes equivalent visualisations; it does not recreate identical historical PNG bytes. `16_plot_study_tradeoff.py` is the exception to the local-output convention: it writes directly to `report/figures/study_tradeoff.png` and can overwrite that image. Prefer script 18 for non-destructive figure regeneration; run script 16 only when intentionally updating the published figure. Script 18 preserves original report images. `report/source_checksums.tsv` records source output hashes, and numbered analysis scripts generate the raw aggregate result tables under ignored local directories. For the original local outputs only, `19_verify_report_sources.py` (PCA environment) verifies the 30 historical source hashes and regenerates 16 direct and 2 derived tables into a new ignored folder, checking semantic agreement against the published report. It does not read individual records. This verifier deliberately expects the original byte hashes, not outputs from a fresh rerun. Summary JSON and narrative assembly remain manual. Do not claim complete end-to-end or training-history reproduction from this guide alone.

## Aggregate results notebooks

The two notebooks in `notebooks/` require Python 3, pandas, NumPy and Jupyter/IPython. Open either notebook from the repository root or its containing directory and run all cells. They check and visualize published aggregate tables only. Saved outputs were generated in a separate review environment, not by rerunning the raw-data pipeline. No individual records or local artifacts are needed.
