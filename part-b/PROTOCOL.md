# Part B research protocol: Freeze 1

**Status:** Freeze 1 protocol, effective when recorded by the Git tag `part-b-freeze-1`. Any later change is added as a dated amendment, with its reason, and reported as a deviation.

**Scope:** Aim 1 (discovery in Reed et al. 2024, replication in Nee et al. 2023) and the framework for Aim 2. Part A is frozen and is not modified.

**Inspected before this freeze**

- Cell and donor metadata from both H5AD files.
- Count-matrix structure (a whole-number check on 200 sampled rows).
- Nee Supplementary Table 1 only.
- GEO and ENA sample records.
- The atlas builders' code.

No biological gene-expression results, differential expression results or expression-derived supplementary tables have been examined. Limited matrix values were sampled for structural count validation only. Annotation counts and metadata were visible during the audit, so the subtype-composition analysis (section 8.2) is not blind. Nee's published pre-CAF gene list is retrieved only after Freeze 2.

**Donor-level clinical detail** is kept in local files that are not tracked by Git (`part-b/local/`). This document gives aggregate eligibility and methodological discrepancy summaries only. Individual mappings, flags and sensitivity membership are retained in the local tables.

---

## 1. Data and counts

| | Reed 2024 (discovery) | Nee 2023 (replication) |
|---|---|---|
| File | `ihbca-v1-reed-2024-r1.h5ad` (803,283 cells, 55 donors) | `ihbca-v1-nee-2023-r1.h5ad` (230,100 cells, 22 donors) |
| Chemistry | 10x 3′ v3 | 10x 3′ v2. Table 1 Non-Carrier 1 and BRCA1+/mut 1 used v1 (paper Methods); the atlas labels the whole file v2. |
| Upstream processing | Cell Ranger 6.0.2, GRCh38-2020-A, emptyDrops, ≥600 UMIs, ≤15% mitochondrial reads, Scrublet | Cell Ranger 3.1, GRCh38, 200–6,000 genes, ≤20% mitochondrial reads |
| Fractions | Stroma-enriched, epithelial-enriched and LASP-sorted epithelial samples (`sample_type_coarse`) | FACS-sorted Lin− EpCAM− and Lin− EpCAM+ fractions |

**Counts:** only the integer UMI counts in `raw/X` are used, never `X`.

- **Provenance limitation:** the atlas code builds `raw` as a copy of `X`, yet the released files have non-integer `X` and integer-like `raw/X`.
- **Full-pass check at extraction:** every stored `raw/X` value for the extracted cells must be a non-negative whole number, and `raw/var` must be indexed by Ensembl IDs. If either check fails, analysis stops and the protocol is amended.

**Annotations:** each cohort's published labels are used, not the atlas's joint-embedding labels.

- Reed `level1 == "Fibroblast"`.
- Nee `author_cell_type == "Fibroblasts"`. Nee `cell_state` is used only for subtype composition (section 8.2).

## 2. Eligibility

**Fibroblasts per donor:** at least 250 annotated fibroblasts, all samples and fractions combined. This follows Nee's own exclusion rule.

**Genotype sources, in order of precedence**

1. Original supplementary donor tables.
2. GEO or ArrayExpress records.
3. Authors' processed-object metadata.
4. Atlas-harmonised fields, which are never used for eligibility.

Conflicts are resolved by the highest source. The conflicting field is kept and flagged, never overwritten.

**Nee donor matching:** H5AD donors were matched to Table 1 by total cell count. All 22 matched uniquely, and the matches agree with patient or individual IDs and ages, except where flagged. The H5AD patient numbers do not always follow Table 1 numbering (Appendix A). All rules refer to H5AD donor IDs as mapped in Appendix A.

**Nee genotype**

- **Carriers:** Table 1 "BRCA1+/mut".
- **Noncarriers:** "No (confirmed by sequencing)".
- **Specific variant not given:** Table 1 BRCA1+/mut 1 and 3 have "Unknown" in the BRCA1 Mutation column. This means the specific variant is not given, not that carrier status is unknown. Table 1 groups them as carriers, GEO agrees, and the Methods state that each scRNA-seq donor's variant, or its absence, was confirmed by DNA sequencing.
- **BRCA1+/mut 8 and 11:** carriers. Table 1 lists specific variants, and GEO identifies both as BRCA1. The authors' `mutation` field ("No Mutation") is flagged as conflicting.

**Reed genotype**

- **Carriers:** confirmed BRCA1.
- **Controls:** reduction mammoplasty donors labelled `assume_WT`. They were not genetically tested, so they are called "average-risk, genotype unknown".
- **Excluded from Aim 1 contrasts:** prophylactic donors with genotype unknown or tested WT.

**Nee clinical fields**

- Table 1 Cancer History, Diagnosis, Chemo, Radiation and Hormone Therapy take precedence. The atlas `cancer_history` field and the authors' processed clinical fields are not used; Appendix A flags their conflicts.
- **Personal cancer:** any cancer or DCIS named under Cancer History. Family history alone does not count.
- **Missing values:** "-", blank and "Unknown" are kept as *not recorded*.
- **Treatment timing:** not documented, so any exposure counts.
- **Radiation:** not recorded for most donors, so it is reported but not used.

### 2.1 Final populations

| Analysis | Carriers | Comparators | Fibroblasts |
|---|---|---|---|
| **Reed primary** | 11 BRCA1, prophylactic mastectomy | 21 reduction mammoplasty, genotype unknown | 101,885 |
| **Nee primary** | 9 BRCA1+/mut (all prophylactic mastectomy) | 10 confirmed noncarriers (3 reduction, 1 prophylactic, 6 contralateral to a tumour or DCIS) | 55,153 |
| Reed BRCA1 vs BRCA2 (secondary) | 11 BRCA1 | 10 BRCA2 | 75,765 |

Below 250 fibroblasts, and so excluded:
- Reed: 1 contralateral BRCA1 donor, 1 BRCA2 donor, 1 control.
- Nee: BRCA1+/mut 10 and 11, Non-Carrier 11.

## 3. Discovery (Reed)

1. **Gene universe:** Ensembl IDs present in both `raw/var` indexes. MT- genes, RPL*/RPS* genes and genes without an HGNC symbol stay in the data for normalisation but cannot enter the signature.
2. **Pseudobulk:** sum `raw/X` over each donor's eligible fibroblasts.
3. **Filtering:** `filterByExpr(y, group = genotype)`, default settings.
4. **Normalisation:** TMM.
5. **Model:** `~ genotype + age`, with age continuous and centred. Age is recorded for every eligible Reed donor. Procedure cannot be adjusted for, because in Reed it coincides with genotype.
6. **Test:** `estimateDisp`, then `glmQLFit(robust = TRUE)`, then `glmQLFTest` on genotype; Benjamini–Hochberg FDR.

## 4. Signature selection (recorded at Freeze 2)

The steps are applied in order:

1. **Eligible genes:** FDR < 0.10 and |log2 fold change| ≥ 0.5.
2. **Ranking:** by p-value, ties broken by |log2 fold change|. Keep at most 50 up and 50 down.
3. **Direction rule:** a direction is kept only if it has at least 5 genes.
4. **Minimum size:** the genes in the kept directions must total at least 10. Otherwise discovery is **inconclusive**.

Weights are equal and signed by direction.

**Freeze 2** (tag `part-b-freeze-2`) is created in every case, before any Nee expression is read and before the reverse replication. It records either the signature (Ensembl IDs, directions, scoring code, Reed descriptive scores) or a statement that no eligible signature exists.

## 5. Scoring and replication

### 5.1 Scoring

**Cohort-relative and label-independent:** each cohort's eligible donors are scored using only that cohort's data, and genotype labels are never used.

1. Pseudobulk the donors.
2. Compute TMM factors within the cohort.
3. Compute `cpm(log = TRUE, prior.count = 2)`.
4. Z-score each signature gene across the cohort's donors.
5. Score = mean z of the up genes − mean z of the down genes. If only one direction was kept, the score is the signed mean of that direction.

**Not a predictive model:** this is a biological replication of a fixed gene set and direction. It is not a frozen predictive transformation, because the normalisation and scaling are re-estimated within each cohort. Strict zero-shot prediction is handled only in Aim 2.

**Coverage:** a signature gene with zero variance across the cohort's donors cannot be scored.

- Each kept direction must have at least 80% of its genes scorable, and at least 5 scorable genes.
- If either condition fails for any kept direction, replication is **inconclusive**.
- No fallback signature is used, and nothing is tuned on Nee.

Reed scores are descriptive only.

### 5.2 Primary criterion

- **Primary test:** one-sided Welch t-test of carrier versus noncarrier donor scores (`alternative = "greater"`), α = 0.05. A separate reversed one-sided Welch test (`alternative = "less"`) is an opposite-direction diagnostic, not a successful replication test.
- **Reported separately, never used to classify the outcome:** Hedges' g with a two-sided 95% CI, and AUROC with a DeLong 95% CI.
- **Power:** the minimum detectable d for 9 vs 10 donors is 1.19 (80% power, one-sided α = 0.05; equal-variance two-sample t-test approximation, not exact Welch power).

| Outcome (mutually exclusive) | Criterion |
|---|---|
| Replicated | Primary Welch test (`greater`), p < 0.05 |
| Opposite direction | Separate diagnostic Welch test (`less`), p < 0.05 |
| Inconclusive | Neither of the above, or a coverage failure (5.1). Reported with the minimum detectable effect, never as "no effect". |

## 6. Sensitivity analyses

These are reported as g (95% CI) and direction. They never redefine the primary result. In Reed, they never change the signature; they are reported as the correlation of log fold changes with the primary analysis across the signature genes.

| ID | Population or change | n |
|---|---|---|
| S-R1 | Reed, pseudobulk from stroma-enriched fibroblasts only; donors need ≥250 such fibroblasts | 10 vs 19 |
| S-R2 | Reed primary + covariate: each donor's proportion of fibroblasts from epithelial-enriched samples | 11 vs 21 |
| S-R3 | Reed, model without age; and separately, complete-case model with parity added | 11 vs 21; 11 vs 18 |
| S-R5 | Reed primary + eligible contralateral BRCA1 carriers | 16 vs 21 |
| S-N1 | Nee, excluding Table 1 BRCA1+/mut 1 and 3 (mapped H5AD IDs in local reconciliation) | 7 vs 10 |
| S-N2 | Nee, excluding documented personal cancer or Chemo = Yes | 7 vs 4 |
| S-N3 | Nee, excluding noncarriers whose tissue was contralateral to a tumour or DCIS | 9 vs 4 |
| S-N4 | Nee, excluding the two v1 libraries (mapped in local reconciliation) | 8 vs 9 |
| S-N5 | Nee, excluding carriers whose genotype fields conflict (one is already ineligible) | 8 vs 10 |

Notes:

- **Reed fractions:** the donor-level `sample_type` field does not describe the fractions the fibroblasts came from. The fractions are taken from the cell-level `sample_type_coarse`. LASP-sorted samples contribute at most 10 fibroblasts per donor, so no separate exclusion is made for them.
- **Reed cancer history:** the Reed metadata has no original personal-cancer field for prophylactic donors, so the earlier planned S-R4 is dropped.
- **Nee clinical sensitivity:** S-N2 is not a treatment-naive comparison. Hormone therapy and unrecorded treatment histories can remain; missing exposure is not evidence of no exposure.
- **Nee fractions:** fibroblasts come from the EpCAM− fraction by design, so no fraction sensitivity analysis is needed.

## 7. Inconclusive discovery

If discovery is inconclusive:

- Freeze 2 records that no signature exists, and the de novo replication is not run;
- the secondary analyses (section 8) still run.

## 8. Secondary analyses (exploratory, BH within each family)

1. **Reed BRCA1 vs BRCA2** (11 vs 10).
   - Sections 3 and 4 applied to this contrast.
   - Separately, the frozen signature scores BRCA2 donors, described relative to BRCA1 donors and controls.
2. **Fibroblast subtype composition**
   - **Annotations:** Reed `level2` subtypes; Nee `cell_state`.
   - **Nee consistency issue:** `cell_state` assigns subtypes for only some donors. In the rest, all fibroblasts are labelled generically "Fibroblasts" (unassigned), and the totals differ from `author_cell_type` for two donors.
   - **Who is analysed:** donors whose fibroblasts are at least 90% subtype-assigned. In Nee this leaves 3 vs 6 donors, so results are descriptive only.
   - **Proportions:** computed among assigned fibroblasts, as logit((k + 0.5) / (n + 1)). This handles zero proportions.
   - **Test:** Welch test per subtype in Reed; Nee is descriptive only given the 3 vs 6 donors with sufficient subtype assignment.
   - The fibroblast share of all cells is not interpreted, because it depends on enrichment.
3. **Reverse replication** (after Freeze 2)
   - Score Nee's published pre-CAF top-50 genes in the Reed primary population, using section 5.1 scoring and the 5.2 test and outcome classes.
   - Sensitivity: top 100 genes. The paper states both 50 and 100.

## 9. Claims and confounding

- **Both cohorts:** surgical procedure is associated with carrier status. Every carrier in the primary comparisons had prophylactic mastectomy. Comparators were reduction mammoplasty donors in Reed, and mostly contralateral or reduction tissue in Nee.
- **Clinical differences between cohorts:** Nee comparators include donors with personal breast cancer or DCIS and treatment, while Reed controls were recruited through reduction mammoplasty and have no known genetic risk history. Reed controls have unknown genotype; Nee comparators are confirmed noncarriers.
- **What replication can show:** a reproducible association between carrier status and the fibroblast state in two cohorts. It does not show that the association is independent of surgical context or clinical history, or that BRCA1 causes the state.
- **Prior knowledge:** the study is not blind to the literature (MMP3, pre-CAFs). This is why the signature is selected by the fixed rule in section 4.

## 10. Aim 2 framework (exploratory)

**Data:** fibroblasts from the eligible donors, using `raw/X` counts. Carrier status is never a model covariate.

**Representations compared:** PCA, scVI and inVAE (invariant, spurious and full latent spaces, where feasible).

- **Candidate spurious covariates:** study, chemistry, sample fraction.
- **Invariant covariates:** fixed after a feasibility check of their distributions, before Nee labels are used.

**Leakage control:** every data-dependent step is fitted inside training folds only: gene selection, scaling, PCA, scVI and inVAE, and the classifier. Hyperparameters are chosen only from metrics computed within Reed. The observed Aim 1 replication results are not used to choose or tune any model.

**External evaluation on Nee** is reported two ways:

- (a) strict zero-shot: every step is fitted on Reed only, and Nee is transformed;
- (b) unsupervised reference adaptation: Nee cells are included unlabelled when fitting the representation.

Each prespecified model is evaluated on Nee once.

**Aim 2 implementation gate:** before any representation training, record a separate dated specification defining the cell-level signature transformation (distinct from donor pseudobulk scores), donor-balanced evaluation, training-fold-only signature selection or explicitly external evaluation of the full-Reed signature, and donor-held-out study-mixing evaluation. Do not use Nee expression or labels for tuning zero-shot models. If the proposed signature or transfer metric is technically infeasible, record the reason before evaluating models.

**Candidate signature preservation metric** (independent of classification): within held-out folds, the R² from k-nearest-neighbour regression (k = 30) predicting each cell's frozen Aim 1 signature score from its latent coordinates. If discovery is inconclusive, Nee's pre-CAF signature is used instead.

**Study-mixing metric:** balanced accuracy of predicting study from the latent coordinates (k = 30).

**Classifier (exploratory):** L2 logistic regression on donor-level mean embeddings.

- Reed: repeated, stratified, donor-grouped 5-fold cross-validation.
- Nee: external test set.
- Reported as AUROC with a 95% CI.

**Attribution:** SHAP on latent features describes the latent dimensions only. Any gene-level attribution, made through the decoder or loadings, is reported separately and descriptively.

**Donor overlap:** if another atlas study (for example Kumar 2023, which shares sites with Nee) is ever used in training, donor overlap with Nee is checked first.

---

## Appendix A: eligibility record

**Fibroblast labels**

- Reed `level1`: `Fibroblast`
- Nee `author_cell_type`: `Fibroblasts`
- Nee `cell_state` (composition only): `Fibroblasts` (unassigned), `Fibroblasts_CLMP`, `Fibroblasts_COL1A1`, `Fibroblasts_DCN`, `Fibroblasts_IL6`, `Fibroblasts_MMP12`, `Fibroblasts_MMP3`, `Fibroblasts_PDGFRA`

### A1. Nee donor reconciliation

All 22 donor records were mapped uniquely using total cell counts, supported by identifiers and ages where consistent. Four patient-number swaps and conflicts in genotype, age, surgery, treatment and library metadata were documented; original Table 1 classifications take precedence. The complete reconciliation and all sensitivity memberships are in `part-b/local/nee_donor_reconciliation_LOCAL.csv`.

| Group | Total | Primary eligible | Below 250 fibroblasts |
|---|---:|---:|---:|
| BRCA1 carriers | 11 | 9 | 2 |
| Confirmed noncarriers | 11 | 10 | 1 |
| Total | 22 | 19 | 3 |

### A2. Reed

All 55 donors are accounted for in `part-b/local/reed_donor_eligibility_LOCAL.csv`. The five prophylactic WT or unknown-genotype donors are excluded from all contrasts regardless of fibroblast coverage. Their fibroblast totals were recovered from the Phase 0 audit; fraction counts for these five are not available in the supplied eligibility table and remain blank rather than imputed. The `eligible` column refers only to the coverage threshold; analysis membership is specified by the individual analysis flags.

| Group | Total | ≥250 fibroblasts | Below 250 | Primary membership |
|---|---:|---:|---:|---|
| BRCA1 prophylactic | 11 | 11 | 0 | Carriers |
| Reduction mammoplasty controls | 22 | 21 | 1 | Comparators |
| BRCA2 prophylactic | 11 | 10 | 1 | Secondary only |
| BRCA1 contralateral | 6 | 5 | 1 | Sensitivity only |
| WT prophylactic | 2 | 1 | 1 | Excluded |
| Unknown-genotype prophylactic | 3 | 3 | 0 | Excluded |
| Total | 55 | 51 | 4 | 32 primary |
