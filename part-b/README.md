# Part B: BRCA1-associated breast fibroblast states across cohorts

Donor-level biological investigation in Reed (2024) and Nee (2023), followed by a methodological comparison of PCA, scVI and FinVAE/inVAE. Part A and the two research freezes remain unchanged.

**Status:** original analyses complete, independent audit received, release hardening in progress. Not yet a versioned final release.

- [Scientific report and aggregate results](report/README.md)
- [Freeze 1 protocol](PROTOCOL.md) and [Freeze 2 outcome](FREEZE2.md): discovery inconclusive, no qualifying Reed signature, de novo replication not applicable.
- [Audit response](AUDIT_RESPONSE.md): tracked release corrections and remaining items.
- `AIM2_*.md`: implementation specifications; `scripts/`: numbered analyses; `envs/`: separate software environments.
- `local/` and raw datasets remain untracked. Eligibility regeneration has passed real-data semantic verification and input hashes are published in [DATA.md](DATA.md). [Reproduction instructions](REPRODUCE.md) explain release-safe execution and historical manifest preservation. Original execution was on `part-b-development`.

Core comparisons, external evaluation, study probes, signature exclusion and SHAP are complete. Post-audit calibration is complete. No clinically validated genotype predictor or independent BRCA1 signature is claimed.
