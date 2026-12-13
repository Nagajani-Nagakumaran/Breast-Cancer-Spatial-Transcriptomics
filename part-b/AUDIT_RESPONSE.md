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
| M7 | Metadata-only builder and local input/environment inventory added; real-data semantic comparison and hashes pending. Historical discrepancy prose is not reproduced verbatim. |
| M8 | Pending release-safe branch gate review; original code not altered in this stage. |
| m1 | Part B overview updated. |
| m2–m3 | Report JSON precision restored from original TSV; sorted profile TV defined. |
| m4 | Exact author top-50 membership/ranking remains unverified; reconstruction caveat retained. |
| m5 | Revised study figure generator added; other figure/table regeneration pending. |
| m6 | Aggregate primary DE results exported, no individual data. |
| m7 | Root README/discoverability deferred to release. |
| m8 | Training histories pending local review; inVAE embeddings alone do not contain loss trajectories. |
| m9–m12 | Approximate design MDE, age range, AUROC pooling and below-chance uncertainty clarified. |

Optional extensions O1–O6 deferred; no new deep learning training planned. The original aggregate outputs, except report-export precision restoration, are unchanged. The audit's verification was limited by unavailable local inputs and checkpoints.
