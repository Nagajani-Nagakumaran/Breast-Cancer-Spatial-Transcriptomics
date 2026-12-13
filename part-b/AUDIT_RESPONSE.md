# Post-analysis audit response
Audit reference: independent review of commit 3d0d2a5, 12 December 2026. No critical finding was reported. Original results and both freeze tags remain unchanged. This response is a staged release-hardening amendment, not a modification to the original protocol.

| ID | Action / status |
|---|---|
| M1 | Existing Reed covariate-only result and descriptive Nee age-band AUROC reported; direct encoder conditioning documented. |
| M2 | Weak identifiability and limited binary covariate support explained; no causal partition claimed. |
| M3 | Revised study figure labels and explicit conditioning caveat. |
| M4 | Gene symbols matched against original aggregate DE table; plausible stress/processing confounding discussed without asserting mechanism. |
| M5 | Narrowed score-prediction wording; separate post-audit global-expression calibration (script 15) completed: QC baseline R² 0.217, constant −0.029; comparison published. |
| M6 | Single-estimate random-ranking null spread reported; no claim about the distribution of the correlated maximum. |
| M7 | Metadata-only builder verified against actual H5AD metadata and original local tables (17/28 fields); source hashes and sanitized current/original environment versions published. Historical discrepancy prose and CSV bytes differ; exact historical HGNC date and full clean rerun unavailable. |
| M8 | Release guard patch removes branch-name restrictions and pins both freezes for early stages; protocol, committed-file, no-overwrite and input-hash checks retained. Fresh-run validation pending; original historical commits remain available. |
| m1 | Part B overview updated. |
| m2–m3 | Report JSON precision restored from original TSV; sorted profile TV defined. |
| m4 | Exact author top-50 membership/ranking remains unverified; reconstruction caveat retained. |
| m5 | All five figures can be regenerated from committed aggregate tables using script 18; equivalent visualisations, not pixel-identical historical PNGs. Script 19 verifies 30 historical source hashes and regenerates 16 direct and 2 derived aggregate tables; JSON/narrative assembly is not automated. See REPRODUCE.md. |
| m6 | Aggregate primary DE results exported, no individual data. |
| m7 | Root README/discoverability deferred to final release; historical Part A tag remains untouched. |
| m8 | Original scVI fold-level ELBO endpoints published; full scVI curves remain local and internal inVAE loss curves not exported. Fixed 40 epochs are not convergence evidence. |
| m9–m12 | Approximate design MDE, age range, AUROC pooling and below-chance uncertainty clarified. |

Optional extensions O1–O6 deferred; no new deep learning training planned. The original aggregate outputs, except report-export precision restoration, are unchanged. The audit's verification was limited by unavailable local inputs and checkpoints.

Release patch reconciliation: the archived initial edgeR package and the pre-release script at `09df072` differ only in the significance-highlighting call (`decideTestsDGE` versus `limma::decideTests`). This plotting correction does not alter the fitted model, DE table or FDRs. The pre-release script at `09df072` is byte-identical to the Freeze 2 version (checked by the final installation command). The original run archive does not contain a contemporaneous script hash, so exact run-time bytes cannot independently be proved. The Stage 3 release patch preserves the corrected plotting line and changes only Git guards.

Follow-up review at `6eb1070`: the independent reviewer classified M1–M6 and M8 as resolved and M7 as partially resolved with acceptable documented limitations. No result-affecting error was identified. Final presentation changes clarify small-sample below-chance AUROC, make provenance checks independent of Python optimization and local Conda paths, and add aggregate-only results notebooks. No new analysis or refitting was performed. Root discoverability is completed on main at release; the original Part A tag is preserved.
