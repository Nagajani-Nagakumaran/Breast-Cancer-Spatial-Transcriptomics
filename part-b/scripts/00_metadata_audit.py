#!/usr/bin/env python3
"""Phase 0 metadata and structure audit of the Part B H5AD files.

Read-only. Expression matrices are never loaded: only their structure is inspected,
plus the values of a small random sample of rows to establish whether they hold raw
integer counts. No gene-level statistics are computed.

Usage:
  python part-b/scripts/00_metadata_audit.py --reed PATH --nee PATH --out part-b/results/00_audit
Optional: --reed-donor-col NAME / --nee-donor-col NAME override donor-column detection.

Notes on interpretation:
- Integer-like matrix values are evidence of CANDIDATE raw counts, not proof of count provenance.
- Fibroblast labels are found by a broad "fibro" search: CANDIDATE annotations for review,
  not the fibroblast inclusion criterion (fixed at Freeze 1).
- Shared donor IDs are a PRELIMINARY independence check, not proof of independence.
"""
import argparse
import json
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

PATTERNS = {
    "donor": r"donor|patient|individual|subject",
    "sample": r"sample|library|specimen|biosample|channel|gem",
    "genotype": r"brca|mutation|genotyp|carrier|germline|risk|variant|pathogenic",
    "procedure": r"surg|procedure|mammoplast|mastectom|reduction|prophyla|contralat|collection|tissue_condition|tissue_type",
    "cancer_or_treatment": r"cancer|tumou?r|malign|histor|treat|chemo|therap|neoadj|radio|tamox|endocrin|diagnos",
    "age": r"(^|[_\s.])age($|[_\s.])|^age|development_stage",
    "reproductive": r"parit|parous|pregnan|gravid|menopaus|menstru|hormon|contracept|breastfe|lactat",
    "demographic": r"bmi|weight|height|ethnic|ancestr|race|sex",
    "technical": r"assay|chemistry|10x|version|kit|platform|sort|facs|enrich|dissociat|digest|suspension|batch|lane|dataset|study|protocol|fraction|is_primary",
    "annotation": r"cell_?type|annot|label|level|lineage|compartment|subtype|cell_state|leiden|louvain|cluster",
}
VALUE_PATTERNS = {
    "genotype": r"brca|carrier|mutation|wild|wt\b|non.?carrier|negative|positive",
    "procedure": r"mammoplast|mastectom|reduction|prophyla|contralat|lumpectom|biopsy",
}
RNG = np.random.default_rng(0)
MISSING_IDS = {"", "nan", "none", "na", "n/a", "null", "<na>", "unknown", "not reported", "unassigned", "missing", "-"}
# Tags for which donor-level values are kept even when they vary within a donor (conflicts reported).
CLINICAL_TECH_TAGS = {"genotype", "procedure", "cancer_or_treatment", "age", "reproductive", "demographic", "technical"}


def text(x):
    if isinstance(x, bytes):
        return x.decode("utf-8", "replace")
    return x


def decode(values):
    values = np.asarray(values)
    if values.dtype.kind in ("S", "O"):
        return np.array([text(v) for v in values], dtype=object)
    return values


def encoding(obj):
    return text(obj.attrs.get("encoding-type", obj.attrs.get("h5sparse_format", "")))


def read_column(group, name):
    obj = group[name]
    if isinstance(obj, h5py.Group):
        enc = encoding(obj)
        if enc == "categorical":
            codes = obj["codes"][()]
            cats = decode(obj["categories"][()])
            return pd.Series(pd.Categorical.from_codes(codes, categories=pd.Index(cats)))
        if enc.startswith("nullable"):
            values = pd.Series(decode(obj["values"][()]), dtype=object)
            values[obj["mask"][()].astype(bool)] = None
            return values
        raise ValueError(f"unsupported column encoding '{enc}' for {name}")
    values = obj[()]
    if "categories" in obj.attrs:  # legacy anndata categorical
        cats = decode(group.file[obj.attrs["categories"]][()])
        return pd.Series(pd.Categorical.from_codes(values, categories=pd.Index(cats)))
    return pd.Series(decode(values))


def read_dataframe(obj):
    if isinstance(obj, h5py.Dataset):  # very old compound format
        frame = pd.DataFrame(obj[()])
        return frame.apply(lambda c: decode(c.values) if c.dtype.kind in "SO" else c)
    index_name = text(obj.attrs.get("_index", "_index"))
    order = [text(c) for c in obj.attrs.get("column-order", [])]
    columns = order or [k for k in obj.keys() if k not in (index_name, "__categories")]
    frame = pd.DataFrame({c: read_column(obj, c).values for c in columns})
    frame.index = pd.Index(decode(obj[index_name][()]).astype(str), name=None)
    return frame


def matrix_info(file, path, sample_rows=200):
    if path not in file:
        return None
    obj = file[path]
    info = {"location": path}
    if isinstance(obj, h5py.Dataset):
        info.update(format="dense", shape=list(obj.shape), dtype=str(obj.dtype))
        rows = np.sort(RNG.choice(obj.shape[0], min(sample_rows, obj.shape[0]), replace=False))
        values = np.concatenate([obj[r, :] for r in rows])
    else:
        enc = encoding(obj)
        shape = [int(s) for s in obj.attrs.get("shape", [])]
        info.update(format=enc or "sparse", shape=shape, dtype=str(obj["data"].dtype), stored_values=int(obj["data"].shape[0]))
        indptr = obj["indptr"][()]
        major = len(indptr) - 1
        picks = np.sort(RNG.choice(major, min(sample_rows, major), replace=False))
        values = np.concatenate([obj["data"][indptr[i]:indptr[i + 1]] for i in picks] or [np.array([])])
        info["sampled_axis"] = "rows (cells)" if enc.startswith("csr") else "columns (genes)" if enc.startswith("csc") else "major axis"
    values = values[values != 0]
    info.update(
        sampled_nonzero_values=int(values.size),
        min=float(values.min()) if values.size else None,
        max=float(values.max()) if values.size else None,
        all_integer=bool(np.all(np.mod(values, 1) == 0)) if values.size else None,
        any_negative=bool(np.any(values < 0)) if values.size else None,
    )
    # Evidence only: integer-like, non-negative values are compatible with raw counts but do not prove provenance.
    info["integer_like_candidate_counts"] = bool(info["all_integer"] and not info["any_negative"] and (info["max"] or 0) > 1)
    return info


def gene_info(frame, reference=None):
    if frame is None:
        return None
    ids = pd.Series(frame.index)
    out = {
        "n_genes": int(frame.shape[0]),
        "index_examples": ids.head(5).tolist(),
        "index_ensembl_fraction": round(float(ids.str.match(r"^ENS[A-Z]*G\d+").mean()), 4),
        "duplicated_index": int(ids.duplicated().sum()),
        "columns": list(frame.columns),
    }
    for col in ("feature_name", "gene_symbols", "gene_symbol", "symbol", "gene_ids", "gene_id", "ensembl_id"):
        if col in frame.columns:
            out.setdefault("id_columns", {})[col] = frame[col].astype(str).head(3).tolist()
    if reference is not None:
        out["index_identical_to_var"] = bool(frame.index.equals(reference.index))
        out["n_shared_with_var"] = int(len(set(frame.index) & set(reference.index)))
    return out


def summarise_uns(group, depth=0, max_depth=2):
    out = {}
    for key, obj in group.items():
        if isinstance(obj, h5py.Group):
            out[key] = summarise_uns(obj, depth + 1, max_depth) if depth < max_depth else "<group>"
        elif obj.shape == () or obj.size <= 5:
            value = obj[()]
            out[key] = str(text(value) if not isinstance(value, np.ndarray) else [text(v) for v in value.tolist()])[:300]
        else:
            out[key] = f"<array {obj.shape} {obj.dtype}>"
    return out


def tags_for(name, series):
    tags = [k for k, pat in PATTERNS.items() if re.search(pat, name, re.IGNORECASE)]
    if series.dtype == object or isinstance(series.dtype, pd.CategoricalDtype):
        values = " | ".join(map(str, pd.unique(series.dropna())[:200]))
        tags += [k for k, pat in VALUE_PATTERNS.items() if k not in tags and re.search(pat, values, re.IGNORECASE)]
    return tags


def column_summary(obs):
    rows = []
    for col in obs.columns:
        s = obs[col]
        counts = s.astype(object).value_counts(dropna=True)
        rows.append({
            "column": col, "dtype": str(s.dtype), "n_unique": int(s.nunique(dropna=True)),
            "n_missing": int(s.isna().sum()), "tags": ";".join(tags_for(col, s)),
            "top_values": " | ".join(f"{v} ({n})" for v, n in counts.head(12).items()),
        })
    return pd.DataFrame(rows)


def clean_donor_ids(series):
    """Return donor IDs as strings, with missing and placeholder IDs set to None."""
    def clean(v):
        if v is None or (isinstance(v, float) and np.isnan(v)):
            return None
        v = str(text(v)).strip()
        return None if v.lower() in MISSING_IDS else v
    return pd.Series([clean(v) for v in series.astype(object)], index=series.index, dtype=object)


def donor_variable(values_by_donor):
    """Summarise one variable per donor: single value, conflict, or missing."""
    rows, cells = {}, []
    for donor, vals in values_by_donor:
        v = vals.astype(object)
        missing = int(v.isna().sum())  # values such as "unknown" are kept as reported, not treated as missing
        present = v.dropna()
        counts = present.astype(str).value_counts()
        if len(counts) == 0:
            rows[donor], status = None, "all_missing"
        elif len(counts) == 1:
            rows[donor], status = counts.index[0], "partly_missing" if missing else "constant"
        else:
            rows[donor], status = "CONFLICT: " + " | ".join(f"{k} ({n})" for k, n in counts.items()), "conflict"
        cells.append({"donor": donor, "status": status, "n_cells": int(len(v)), "n_missing_cells": missing,
                      "values": " | ".join(f"{k} ({n})" for k, n in counts.head(10).items())})
    return pd.Series(rows), pd.DataFrame(cells)


def choose_donor_column(obs, override):
    if override:
        if override not in obs.columns:
            raise SystemExit(f"--donor-col '{override}' not in obs; columns: {list(obs.columns)}")
        return override
    preferred = [c for c in ("donor_id", "donor", "patient", "patient_id", "individual") if c in obs.columns]
    candidates = preferred + [c for c in obs.columns if re.search(PATTERNS["donor"], c, re.IGNORECASE)]
    for col in candidates:
        if 2 <= obs[col].nunique() <= 1000:
            return col
    raise SystemExit("No donor column detected; rerun with --donor-col")


def audit(name, path, out_dir, donor_override):
    out = out_dir / name
    out.mkdir(parents=True, exist_ok=True)
    report = {"cohort": name, "file": str(path), "file_size_gb": round(Path(path).stat().st_size / 1e9, 2)}
    with h5py.File(path, "r") as f:
        report["top_level"] = list(f.keys())
        obs = read_dataframe(f["obs"])
        var = read_dataframe(f["var"])
        report["n_cells"], report["n_genes"] = int(obs.shape[0]), int(var.shape[0])
        matrices = [matrix_info(f, "X"), matrix_info(f, "raw/X")]
        if "layers" in f:
            matrices += [matrix_info(f, f"layers/{k}") for k in f["layers"].keys()]
        report["matrices"] = [m for m in matrices if m]
        report["obsm"] = {k: list(f["obsm"][k].shape) if isinstance(f["obsm"][k], h5py.Dataset) else "<group>"
                          for k in f.get("obsm", {}).keys()}
        report["uns"] = summarise_uns(f["uns"]) if "uns" in f else {}
        raw_var = read_dataframe(f["raw/var"]) if "raw/var" in f else None

    report["genes"] = {"var": gene_info(var), "raw_var": gene_info(raw_var, var)}

    summary = column_summary(obs)
    summary.to_csv(out / "obs_columns.csv", index=False)
    donor_col = choose_donor_column(obs, donor_override)
    report["donor_column"] = donor_col
    raw_ids = obs[donor_col]
    donors = clean_donor_ids(raw_ids)
    keep = donors.notna().values
    raw_str = raw_ids.astype(object).map(lambda v: "<NA>" if v is None or (isinstance(v, float) and np.isnan(v)) else str(text(v)))
    report["donor_ids_missing_or_placeholder"] = {
        "n_cells": int((~keep).sum()),
        "raw_values": {str(k): int(n) for k, n in raw_str[~keep].value_counts().items()},
    }
    obs_kept, donors_kept = obs.loc[keep], donors[keep]
    grouped = obs_kept.astype(object).assign(_donor=donors_kept.values).groupby("_donor", sort=True)
    nunique = grouped.nunique(dropna=True)
    tagged = summary.set_index("column")["tags"]

    # Donor-level variables: constant within every donor, plus clinical/technical variables that vary
    # within some donors (values kept, conflicts and missingness reported rather than dropped).
    constant = [c for c in obs.columns if c != donor_col and (nunique[c] <= 1).all()]
    varying_relevant = [c for c in obs.columns if c != donor_col and c not in constant
                        and set(tagged[c].split(";")) & CLINICAL_TECH_TAGS and "annotation" not in tagged[c]
                        and obs[c].nunique(dropna=True) <= 500]
    donor_level = constant + varying_relevant
    table = pd.DataFrame({"n_cells": grouped.size()})
    var_summary, conflict_rows = [], []
    for c in donor_level:
        values, detail = donor_variable(((d, g[c]) for d, g in grouped))
        table[c] = values
        detail.insert(0, "column", c)
        conflict_rows.append(detail[detail["status"] != "constant"])
        n = detail["status"].value_counts()
        var_summary.append({"column": c, "tags": tagged[c], "constant_within_all_donors": c in constant,
                            **{k: int(n.get(k, 0)) for k in ("constant", "partly_missing", "all_missing", "conflict")}})
    pd.DataFrame(var_summary).to_csv(out / "donor_variable_summary.csv", index=False)
    conflicts = pd.concat(conflict_rows) if conflict_rows else pd.DataFrame()
    conflicts.to_csv(out / "donor_conflicts_and_missingness.csv", index=False)
    sample_cols = [c for c in obs.columns if c != donor_col and re.search(PATTERNS["sample"], c, re.IGNORECASE)
                   and c not in constant]
    for c in sample_cols[:3]:
        table[f"n_{c}"] = nunique[c]

    # CANDIDATE fibroblast labels (broad "fibro" search, exploratory). Not the inclusion criterion.
    fibro_cols = {}
    for col in obs.columns:
        s = obs[col]
        if s.dtype == object or isinstance(s.dtype, pd.CategoricalDtype):
            cats = [str(v) for v in pd.unique(s.dropna().astype(str)) if re.search(r"fibro", str(v), re.IGNORECASE)]
            if cats and s.nunique() <= 500:
                fibro_cols[col] = sorted(cats)
    report["candidate_fibroblast_annotations"] = fibro_cols
    for col, cats in fibro_cols.items():
        is_fib = obs_kept[col].astype(str).isin(cats).values
        table[f"candidate_fibro__{col}"] = pd.Series(is_fib).groupby(donors_kept.values).sum().reindex(table.index).fillna(0).astype(int)
        sub = pd.crosstab(donors_kept[is_fib].values, obs_kept.loc[is_fib, col].astype(str).values)
        sub.index.name = donor_col
        sub.to_csv(out / f"candidate_fibro_categories__{re.sub(r'[^A-Za-z0-9]+', '_', col)}.csv")
    table.index.name = donor_col
    table.to_csv(out / "donor_table.csv")

    # Cross-tabulations of donor-level genotype-like and procedure-like variables.
    geno = [c for c in donor_level if "genotype" in tagged[c]]
    proc = [c for c in donor_level if "procedure" in tagged[c] or "cancer_or_treatment" in tagged[c]]
    crosstabs = []
    for g in geno:
        for p in proc:
            if g != p:
                ct = pd.crosstab(table[g].astype(str), table[p].astype(str))
                crosstabs.append(f"## {g} x {p}\n\n{ct.to_string()}\n")
    (out / "donor_crosstabs.txt").write_text("\n".join(crosstabs) or "No genotype-like x procedure-like donor-level pairs detected.\n")

    report["donor_level_columns_constant"] = constant
    report["donor_level_columns_with_conflicts_or_variation"] = varying_relevant
    report["n_donors"] = int(table.shape[0])
    report["cell_level_columns_with_tags"] = {c: tagged[c] for c in obs.columns if tagged[c] and c not in donor_level}
    if "is_primary_data" in obs.columns:
        report["is_primary_data"] = {str(k): int(v) for k, v in obs["is_primary_data"].astype(str).value_counts().items()}
    (out / "structure.json").write_text(json.dumps(report, indent=2, default=str))
    return report, table


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reed", required=True)
    parser.add_argument("--nee", required=True)
    parser.add_argument("--out", default="part-b/results/00_audit")
    parser.add_argument("--reed-donor-col")
    parser.add_argument("--nee-donor-col")
    args = parser.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    results = {name: audit(name, path, out_dir, col) for name, path, col in
               (("reed", args.reed, args.reed_donor_col), ("nee", args.nee, args.nee_donor_col))}
    reed_ids, nee_ids = set(results["reed"][1].index), set(results["nee"][1].index)
    overlap = sorted(reed_ids & nee_ids)
    lower = lambda ids: {i.lower().replace(" ", "").replace("_", "").replace("-", "") for i in ids}
    overlap_norm = sorted(lower(reed_ids) & lower(nee_ids))
    lines = ["# Phase 0 audit summary", "",
             "Integer-like values = candidate raw counts (not proof of provenance). Fibroblast labels below are",
             "candidates from a broad 'fibro' search, not inclusion criteria. Donor-ID overlap is a preliminary check.", ""]
    for name, (report, table) in results.items():
        g = report["genes"]
        rv = g["raw_var"]
        miss = report["donor_ids_missing_or_placeholder"]
        lines += [f"## {name}", "",
                  f"- File: {report['file']} ({report['file_size_gb']} GB)",
                  f"- Cells x genes: {report['n_cells']:,} x {report['n_genes']:,}; donors ({report['donor_column']}): {report['n_donors']}",
                  f"- Cells with missing/placeholder donor ID (excluded from donor table): {miss['n_cells']:,} {miss['raw_values']}",
                  f"- var: Ensembl fraction {g['var']['index_ensembl_fraction']}, id columns {list((g['var'].get('id_columns') or {}).keys())}",
                  "- raw/var: " + (f"{rv['n_genes']:,} genes, Ensembl fraction {rv['index_ensembl_fraction']}, identical to var: {rv['index_identical_to_var']}"
                                   if rv else "absent"),
                  "- Matrices: " + "; ".join(f"{m['location']} {m['format']} {m['dtype']} integer-like={m['integer_like_candidate_counts']} (max {m['max']})"
                                             for m in report["matrices"]),
                  f"- Candidate fibroblast annotations (exploratory): {', '.join(f'{k} {v}' for k, v in report['candidate_fibroblast_annotations'].items()) or 'none found'}",
                  f"- Donor-level columns (one non-missing value per donor): {', '.join(report['donor_level_columns_constant'])}",
                  f"- Clinical/technical columns varying within some donors (see donor_variable_summary.csv): "
                  f"{', '.join(report['donor_level_columns_with_conflicts_or_variation']) or 'none'}",
                  f"- obsm: {', '.join(report['obsm'])}", ""]
    lines += ["## Preliminary donor-independence check (identifiers only; not proof of independence)", "",
              f"- Identical donor IDs in both files: {len(overlap)} {overlap[:20]}",
              f"- IDs matching after lower-casing and removing spaces/underscores/hyphens: {len(overlap_norm)} {overlap_norm[:20]}", ""]
    (out_dir / "SUMMARY.md").write_text("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
