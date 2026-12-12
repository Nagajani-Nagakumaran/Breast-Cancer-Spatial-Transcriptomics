# Part B: BRCA1-associated fibroblast states across cohorts

Cross-cohort replication and representation learning of BRCA1-associated fibroblast transcriptional states in histologically normal human breast tissue. Discovery: Reed et al. (2024); replication: Nee et al. (2023). Part A (repository root) is frozen and is not modified by Part B.

## Status

| Phase | State |
|---|---|
| 0. Metadata and dataset feasibility audit | Complete |
| Freeze 1: research protocol (`PROTOCOL.md`) | Complete when tagged `part-b-freeze-1` |
| Reed discovery; Freeze 2: signature | Pending |
| Nee replication; reverse replication of the published pre-CAF signature | Pending |
| PCA, scVI and inVAE representations | Pending |
| Exploratory donor-level classification | Pending |

## Layout

```
part-b/
├── local/     private donor reconciliation and eligibility (not tracked)
├── scripts/   analysis scripts, numbered by phase
├── results/   small tables and summaries (results/00_audit/ untracked until reviewed)
├── envs/      environment definitions, one per toolchain
└── data/      local H5AD files and processed objects (not tracked)
```

Environments are kept separate from Part A's `renv.lock`: `envs/audit.yml` for Phase 0; further environments are added when needed.
