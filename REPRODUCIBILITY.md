# Cross-platform reproducibility

## Computational environment

The original Windows Visium analysis was reproduced on
Apple Silicon macOS using R 4.6.2 and renv.

The original repository version is preserved under the
Git tag visium-original-v1.

## Reproduction results

| Metric | Result |
|---|---|
| Spatial spots | 4,898 |
| Raw gene features | 36,601 |
| SCT features | 20,227 |
| Highly variable genes | 3,000 |
| Transcriptomic clusters | 13 |
| Differential expression marker records | 24,781 |
| Significant marker records | 16,418 |
| Marker identity agreement | 100% |
| Marker significance classification agreement | 100% |
| Top 10 marker overlap across clusters | 130/130 |
| Genes tested using Moran's I | 1,000 |
| Top 50 spatial gene overlap | 50/50 |
| Maximum cross-platform Moran's I difference | 8.73e-06 |
| Non-finite SCT residuals | 0 |

Aligned differential expression tables agreed within
a numerical tolerance of 1e-8.

## Technical corrections

- Corrected invalid dot plot export dimensions.
- Added explicit numerical spatial coordinate handling.
- Added spatial barcode alignment and integrity checks.
- Bypassed the recursive nfeatures default in Seurat 5.5.1.
- Corrected malformed top-50 CSV formatting.

Independent Moran's I calculations for four representative
genes agreed with the original results to floating-point
precision.

The corrected Seurat implementation also passed a four-gene
diagnostic test.

The full corrected 1,000-gene implementation has not yet
been rerun successfully. The current compact spatial results
derive from the original reproduced macOS analysis. The clean
top-50 table was regenerated directly from these results.

## Limitations

Native SCTransform estimation generated 466 iteration-limit
warnings, 14 alternation-limit warnings and two NaN warnings.
All stored SCT residuals were finite.

The numerical impact of alternative SCTransform estimators
remains to be evaluated.

Exact spot-level clustering equivalence and numerical module
score equivalence were not independently established.

The regenerated figures have not undergone a complete visual
comparison.

The analysis concerns a single breast cancer tissue section.
Spatial spots may contain multiple cell types, limiting
cell-type-specific and patient-level conclusions.

Further statistical validation and sensitivity analyses will
be conducted during methodological redevelopment.
