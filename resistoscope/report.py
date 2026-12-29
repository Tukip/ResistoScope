"""Descriptive report for a subset of samples (for example, mosquito-associated)."""
import re
from pathlib import Path

import pandas as pd
import yaml

from .common import ID, read_table, require_results_folder

KINDS = ["determinant", "gene_family", "drug_class", "mechanism"]


def cell(value):
    return str(value).replace("|", "\\|").replace("\n", " ")


def markdown_table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(cell(v) for v in row) + " |" for row in rows]
    return "\n".join(lines)


def run_report(args):
    results = require_results_folder(args.results)
    path = Path(args.subsets) if args.subsets else Path(__file__).parent / "data" / "subsets.yaml"
    with open(path, encoding="utf-8") as handle:
        subsets = yaml.safe_load(handle) or {}
    if args.subset not in subsets:
        raise ValueError(f"Unknown subset '{args.subset}'. Available: {list(subsets)}")
    if not re.fullmatch(r"[A-Za-z0-9_-]+", args.subset):
        raise ValueError("Subset names may only use letters, numbers, '_' and '-'")
    rule = subsets[args.subset]
    words = rule.get("keywords") or []
    if not words or not all(isinstance(w, str) and w.strip() for w in words):
        raise ValueError(f"Subset '{args.subset}' needs a list of quoted keywords")
    columns = rule.get("columns") or ["source_text", "host_text"]

    samples = read_table(results / "tables" / "samples.csv", sep=",").fillna("")
    missing = [c for c in columns if c not in samples.columns]
    if missing:
        raise ValueError(f"samples.csv has no column(s) {missing}")
    pattern = re.compile(r"\b(" + "|".join(map(re.escape, words)) + r")\b", re.IGNORECASE)
    mask = samples[columns].apply(
        lambda row: any(pattern.search(str(v)) for v in row), axis=1)
    chosen = samples[mask]
    if chosen.empty:
        raise ValueError(f"No samples match subset '{args.subset}'")
    ids = set(chosen[ID])

    tables, detected = [], {}
    for kind in KINDS:
        file = results / "tables" / f"{kind}_matrix.csv"
        if not file.is_file():
            continue
        matrix = pd.read_csv(file, dtype={ID: str}).set_index(ID)
        matrix = matrix.drop(columns=["group_strict", "group_expanded"])
        inside = matrix.index.isin(ids)
        n_in, n_out = int(inside.sum()), int((~inside).sum())
        in_count, out_count = matrix[inside].sum(), matrix[~inside].sum()
        table = pd.DataFrame({
            "feature_type": kind, "feature": matrix.columns,
            "subset_present": in_count.to_numpy(), "subset_total": n_in,
            "subset_pct": 100 * in_count.to_numpy() / n_in,
            "other_present": out_count.to_numpy(), "other_total": n_out,
            "other_pct": 100 * out_count.to_numpy() / n_out if n_out else float("nan")})
        table = table.sort_values(["subset_present", "feature"], ascending=[False, True])
        tables.append(table)
        detected[kind] = table[table["subset_present"] > 0]

    out = results / "reports" / args.subset
    out.mkdir(parents=True, exist_ok=True)
    determinants = pd.read_csv(results / "tables" / "determinant_matrix.csv",
                               dtype={ID: str}).set_index(ID)
    determinants = determinants.drop(columns=["group_strict", "group_expanded"])
    listing = chosen[[ID, "source_text", "host_text", "group_strict", "group_expanded",
                      "n_determinants"]].copy()
    listing["determinants"] = [
        "; ".join(determinants.columns[determinants.loc[i].to_numpy() == 1])
        for i in listing[ID]]
    listing.to_csv(out / "samples.csv", index=False)
    pd.concat(tables, ignore_index=True).to_csv(out / "prevalence.csv", index=False)

    text = [f"# Subset report: {args.subset}", "", rule.get("description", ""), "",
            f"- Matched words: {', '.join(words)} (searched in {', '.join(columns)})",
            f"- Samples in subset: {len(chosen)} of {len(samples)}",
            "- This report is descriptive. It does not test for differences."]
    if len(chosen) < args.min_group_size:
        text.append(f"- **Small subset (n = {len(chosen)}):** do not draw conclusions about "
                    "how it differs from other samples.")
    text += ["", "## Samples", "", markdown_table(
        ["Sample", "Isolation source", "Host", "Group (expanded)", "Determinants"],
        listing[[ID, "source_text", "host_text", "group_expanded",
                 "n_determinants"]].head(50).to_numpy().tolist())]
    if len(chosen) > 50:
        text.append("\nFirst 50 shown; the full list is in samples.csv.")
    for kind, title in (("determinant", "Determinants"), ("drug_class", "Drug classes")):
        if kind in detected:
            rows = [[r.feature, f"{r.subset_present}/{r.subset_total}", f"{r.subset_pct:.1f}%",
                     "-" if pd.isna(r.other_pct) else f"{r.other_pct:.1f}%"]
                    for r in detected[kind].itertuples()]
            text += ["", f"## {title} detected", "", markdown_table(
                [title[:-1] if title == "Determinants" else "Drug class", "Samples",
                 "Subset", "All other samples"], rows)]
    (out / "summary.md").write_text("\n".join(text) + "\n", encoding="utf-8")
    print(f"{len(chosen)} samples matched. Report written to {out}")
