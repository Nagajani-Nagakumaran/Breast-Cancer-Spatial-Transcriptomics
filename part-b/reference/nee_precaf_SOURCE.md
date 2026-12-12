# External pre-CAF signature provenance

Retrieved after Freeze 2. Nee et al., Nature Genetics (2023), DOI 10.1038/s41588-023-01298-x, Fig. 4b (top 50) and main text (top 100).
Source: NIHMS1930037-supplement-Supplementary_Tables.xlsx, worksheet Table 6, rows 3–102.
Workbook SHA-256: 3be5fe34066b52a5115cf8fe43babc71a3729ce42ccd3885e48f5d6353ab687f

The main text cites Supplementary Table 12 for fibroblasts, but Table 12 in the supplied workbook is Luminal 1. Table 6 explicitly identifies fibroblast BRCA1-versus-noncarrier DE. The first 100 genes in the sheet are exactly the 100 largest positive average log2 fold changes. We reconstruct top 50 and top 100 by descending positive fold change (source symbol as deterministic tie-break). The paper does not explicitly state the ranking metric or provide an independently verified exact scoring list; this is a transparent reconstruction, not a claim of exact author code replication. The lists are nested and all directions are positive. No Reed estimates or significance were used for selection. No missing genes are replaced. Use HGNC exact approved symbol first, then uniquely resolved previous/alias symbols using the same local HGNC snapshot as primary DE. Do not use fuzzy matching. Ambiguous or absent mappings are counted as unscorable. Do not apply the de novo signature exclusions to this external list.
