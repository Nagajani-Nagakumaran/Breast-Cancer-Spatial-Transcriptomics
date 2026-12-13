#!/usr/bin/env python3
"""Check a staged GitHub Pages directory before publication.

Usage: python3 publication/check_site.py <site_dir>

Checks relative href/src targets in HTML, the expected site layout, forbidden
files, symlinks and common local paths. Does not test external URLs, fragment
IDs, CSS/JavaScript dependency graphs or browser behaviour.
Exits with status 1 if any problem is found.
"""
import re
import sys
from pathlib import Path
from html import unescape
from urllib.parse import unquote, urlsplit

FORBIDDEN_SUFFIXES = {".rds", ".rda", ".rdata", ".h5", ".hdf5", ".h5ad", ".loom", ".tar", ".gz",
                      ".zip", ".lock", ".mtx", ".gmt", ".csv"}
FORBIDDEN_NAMES = {".Rprofile", ".Renviron", "renv.lock", ".Rhistory"}
LOCAL_PATH = re.compile(r"(/Users/[^\s\"'<>]+|/home/[^\s\"'<>]+|[A-Za-z]:\\\\Users\\\\)")
ATTRIBUTE = re.compile(r"""(?:href|src)\s*=\s*["']([^"']+)["']""", re.IGNORECASE)
EXPECTED = [f"visium_spatial/notebooks/{name}.html" for name in (
    "01_data_loading_and_qc", "02_normalisation_and_clustering", "03_cluster_markers",
    "04_tme_characterisation", "05_spatial_gene_programmes", "06_robustness_and_sensitivity")]


PORTFOLIO_FILES = ['part-b/01_biological_results.html', 'part-b/02_representation_learning.html', 'portfolio-assets/spatial_clusters.png', 'portfolio-assets/spatial_programmes.png', 'portfolio-assets/signature_prediction.png', 'portfolio-assets/signature_exclusion.png']

def main(root: Path) -> int:
    root = root.resolve()
    problems = []
    for p in root.rglob("*"):
        if p.is_symlink():
            problems.append(f"symlink should not be published: {p.relative_to(root)}")
    for rel in ["index.html", ".nojekyll", "styles/report.css", *EXPECTED, *PORTFOLIO_FILES]:
        if not (root / rel).is_file():
            problems.append(f"missing required file: {rel}")

    files = [p for p in root.rglob("*") if p.is_file() and ".git" not in p.parts]
    for p in files:
        rel = p.relative_to(root)
        allowed = (rel.as_posix() in {"index.html", ".nojekyll", "styles/report.css", *EXPECTED, *PORTFOLIO_FILES}
                   or any(rel.as_posix().startswith(report[:-5] + "_files/") for report in EXPECTED))
        if not allowed:
            problems.append(f"unexpected site file: {rel}")
        if p.name in FORBIDDEN_NAMES or p.suffix.lower() in FORBIDDEN_SUFFIXES:
            problems.append(f"file should not be published: {p.relative_to(root)}")

    links = 0
    for page in (p for p in files if p.suffix == ".html"):
        text = page.read_text(encoding="utf-8", errors="replace")
        for match in LOCAL_PATH.findall(text):
            problems.append(f"local path in {page.relative_to(root)}: {match[:80]}")
        for target in ATTRIBUTE.findall(text):
            target = unescape(target)
            parts = urlsplit(target)
            if parts.scheme.lower() == "file" or (parts.path.startswith("/") and not parts.netloc) or re.match(r"^[A-Za-z]:[\\/]", target):
                problems.append(f"absolute or local link in {page.relative_to(root)}: {target}")
                continue
            if parts.scheme or parts.netloc or target.startswith(("#", "data:", "javascript:", "mailto:")):
                continue
            if not parts.path:
                continue
            links += 1
            resolved = (page.parent / unquote(parts.path)).resolve()
            if not resolved.exists():
                problems.append(f"broken link in {page.relative_to(root)}: {target}")
            elif root.resolve() not in resolved.parents and resolved != root.resolve():
                problems.append(f"link leaves the site in {page.relative_to(root)}: {target}")

    size_mb = sum(p.stat().st_size for p in files) / 1e6
    print(f"{len(files)} files, {size_mb:.1f} MB; {links} relative links checked")
    for problem in problems:
        print("PROBLEM:", problem)
    print("OK" if not problems else f"{len(problems)} problem(s) found")
    return 1 if problems else 0


if __name__ == "__main__":
    if len(sys.argv) != 2 or not Path(sys.argv[1]).is_dir():
        sys.exit("usage: python3 publication/check_site.py <site_dir>")
    sys.exit(main(Path(sys.argv[1])))
