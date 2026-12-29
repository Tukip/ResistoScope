"""Comparative analysis: metadata, filters, presence/absence, prevalence, outputs."""
import hashlib
import json
import platform
import re
import shutil
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from .classify import Rules
from .common import ID, MARKER, UNASSIGNED, find_column, read_table

EMPTY_VALUES = {"", "nan", "na", "n/a", "none", "unknown", "-"}
# "0" is a valid cluster label, so clusters do not use the metadata missing values.
CLUSTER_MISSING = {"", "-", "na", "n/a", "nan", "none", "unknown", "missing"}
COMPARISONS = {"strict": "group_strict", "expanded": "group_expanded"}
# feature type: (accepted column names, split multiple values on ';')
FEATURES = {
    "determinant": (["Best_Hit_ARO"], False),
    "gene_family": (["AMR Gene Family", "AMR_Gene_Family", "AMR Gene Families"], False),
    "drug_class": (["Drug Class", "Antibiotic Class"], True),
    "mechanism": (["Resistance Mechanism", "Mechanism"], True),
}
IDENTITY = "Best_Identities"
COVERAGE = "Percentage Length of Reference Sequence"
RESERVED = [ID, "rgi_name", "has_metadata", "source_text", "host_text", "host_category",
            "group_strict", "group_expanded", "group_basis", "cluster",
            "n_hits_total", "n_hits_kept", "n_determinants"]


def make_ids(values, pattern, what):
    ids = values.astype("string").str.strip()
    if ids.isna().any() or ids.eq("").any():
        raise ValueError(f"Some rows in the {what} have no sample ID")
    if pattern:
        regex = re.compile(pattern)

        def extract(value):
            match = regex.search(value)
            if not match:
                return value
            return (match.group(1) if regex.groups else match.group(0)) or value

        ids = ids.map(extract)
    return ids.astype(object)


def combine_unique(values):
    found = list(dict.fromkeys(str(v).strip() for v in values.dropna() if str(v).strip()))
    return " | ".join(found) if found else pd.NA


def clean_cluster(value):
    if pd.isna(value) or str(value).strip().casefold() in CLUSTER_MISSING:
        return pd.NA
    return str(value).strip()


def load_rgi(args):
    rgi = read_table(args.rgi, sep="\t")
    sample_column = find_column(
        rgi, args.sample_col,
        ["sample_id", "Genoma", "Genome", "Genome Accession", "Accession", "Assembly",
         "Assembly Accession", "Sample", "Sample ID"],
        "sample ID in the RGI table", preferred=["sample_id", "Genoma"])
    if "Best_Hit_ARO" not in rgi.columns:
        raise ValueError("The RGI table has no 'Best_Hit_ARO' column. "
                         "It must be tab-delimited RGI main output with a sample ID column.")
    if rgi.empty:
        raise ValueError("The RGI table has no rows")

    ids = make_ids(rgi[sample_column], args.id_regex, "RGI table")
    pairs = pd.DataFrame({"raw": rgi[sample_column].str.strip(), ID: ids}).drop_duplicates()
    clashes = pairs[pairs[ID].duplicated(keep=False)]
    if not clashes.empty:
        raise ValueError("--id-regex gives the same ID to different RGI samples: "
                         f"{clashes['raw'].head(4).tolist()}")
    if sample_column == ID:
        rgi[ID] = ids
    else:
        if ID in rgi.columns:
            rgi = rgi.rename(columns={ID: f"RGI_{ID}"})
        rgi.insert(0, ID, ids)
    names = pairs.set_index(ID)["raw"]

    for column in (IDENTITY, COVERAGE):
        if column in rgi.columns:
            numbers = pd.to_numeric(rgi[column], errors="coerce")
            bad = rgi[column].notna() & numbers.isna()
            if bad.any():
                raise ValueError(f"'{column}' has non-numeric values, e.g. "
                                 f"{rgi.loc[bad, column].head(3).tolist()}. "
                                 "Use the original RGI output (decimal point, not comma).")
            if column == IDENTITY and (numbers > 100).any():
                raise ValueError(f"'{column}' has values above 100: the decimal points look "
                                 "damaged (often by a spreadsheet). Use the original RGI output.")
    return rgi, names, sample_column


def load_samples(args, rules, rgi_names):
    """One row per sample found in the RGI table, with metadata and groups."""
    metadata = read_table(args.metadata, sheet=args.metadata_sheet)
    id_column = find_column(
        metadata, args.metadata_id_col,
        ["sample_id", "Accession", "Assembly", "Assembly Accession", "Genome Accession",
         "Genome", "Genoma", "BioSample Accession", "Sample", "Sample ID"],
        "sample ID in the metadata", preferred=["sample_id", "Accession"])
    source_column = find_column(
        metadata, args.source_col,
        ["Isolation_Source", "Isolation Source", "Source", "Sample Source",
         "Sampling Source", "Specimen Source", "Isolation source name"],
        "isolation source", preferred=["Isolation_Source"], required=False)
    host_column = find_column(
        metadata, args.host_col,
        ["Host", "Host Name", "Host Source", "Host Organism"],
        "host", preferred=["Host"], required=False)
    cluster_column = None
    if args.cluster_col:
        cluster_column = find_column(metadata, args.cluster_col, [], "strain cluster")
    if source_column is None and host_column is None:
        print("WARNING: no isolation source or host column; every sample will be Unknown.")

    meta_ids = make_ids(metadata[id_column], args.id_regex, "metadata")
    empty = pd.Series(pd.NA, index=metadata.index, dtype=object)
    core = pd.DataFrame({
        ID: meta_ids,
        "source_text": metadata[source_column].map(rules.clean) if source_column else empty,
        "host_text": metadata[host_column].map(rules.clean) if host_column else empty,
    })
    if cluster_column:
        core["cluster"] = metadata[cluster_column].map(clean_cluster)
    used = {id_column, source_column, host_column, cluster_column}
    for column in metadata.columns:
        if column not in used:
            name = f"Metadata_{column}" if column in RESERVED else column
            core[name] = metadata[column]
    core = core.groupby(ID, sort=False).agg(combine_unique)

    sample_ids = pd.Index(sorted(rgi_names.index), name=ID)
    matched = sample_ids.isin(core.index)
    if not matched.any():
        raise ValueError(
            "No RGI sample ID matches any metadata ID.\n"
            f"  RGI examples:      {list(sample_ids[:3])}\n"
            f"  metadata examples: {list(core.index[:3])}\n"
            "Use --id-regex to extract the shared part of the names (see README).")
    samples = core.reindex(sample_ids)

    if cluster_column:
        conflicting = samples["cluster"].astype("string").str.contains(" | ", regex=False)
        if conflicting.fillna(False).any():
            raise ValueError("Some samples have two different cluster values in the metadata")

    samples["rgi_name"] = rgi_names.reindex(sample_ids)
    samples["has_metadata"] = np.where(matched, "yes", "no")
    samples["group_strict"] = samples["source_text"].map(rules.source_group)
    host = [rules.host_group(value) for value in samples["host_text"]]
    samples["host_category"] = [category for _, category in host]
    unknown = samples["group_strict"].eq(UNASSIGNED)
    samples["group_expanded"] = samples["group_strict"]
    samples.loc[unknown, "group_expanded"] = [
        group for (group, _), flag in zip(host, unknown) if flag]
    samples["group_basis"] = np.select(
        [samples["group_expanded"].eq(UNASSIGNED), ~unknown, samples["source_text"].isna()],
        ["Unresolved_or_conflicting", "Isolation_Source", "Host_fallback_missing_source"],
        default="Host_fallback_unclassified_source")

    absent = core.loc[~core.index.isin(sample_ids), ["source_text", "host_text"]]
    columns = {"id": id_column, "source": source_column, "host": host_column,
               "cluster": cluster_column}
    return samples, absent.reset_index(), columns


def filter_hits(rgi, args):
    counts = {"rows_in_table": len(rgi)}
    kept = rgi
    cutoffs = args.cutoffs or ["Perfect", "Strict"]
    if "Cut_Off" in kept.columns:
        mask = kept["Cut_Off"].str.strip().str.casefold().isin(
            {c.casefold() for c in cutoffs}).fillna(False)
        counts["removed_by_cutoff"] = int((~mask).sum())
        kept = kept[mask]
    elif args.cutoffs:
        raise ValueError("--cutoffs was given but the RGI table has no 'Cut_Off' column")
    else:
        cutoffs = None
        print("WARNING: no 'Cut_Off' column; no cut-off filter applied.")

    for label, column, minimum in (("identity", IDENTITY, args.min_identity),
                                   ("coverage", COVERAGE, args.min_coverage)):
        if minimum is None:
            continue
        if column not in kept.columns:
            raise ValueError(f"Cannot filter by {label}: column '{column}' is missing")
        mask = pd.to_numeric(kept[column], errors="coerce") >= minimum
        counts[f"removed_by_{label}"] = int((~mask).sum())
        kept = kept[mask]

    best = kept["Best_Hit_ARO"].str.strip()
    mask = (best.notna() & ~best.str.casefold().isin(EMPTY_VALUES)).fillna(False)
    counts["removed_without_determinant"] = int((~mask).sum())
    kept = kept[mask].copy()
    kept["Best_Hit_ARO"] = best[mask]
    counts["rows_kept"] = len(kept)
    if kept.empty:
        raise ValueError("No hits remain after filtering")
    settings = {"cutoffs": cutoffs, "min_identity": args.min_identity,
                "min_coverage": args.min_coverage}
    return kept, settings, counts


def presence_matrix(hits, column, split, sample_ids):
    data = hits[[ID, column]].dropna().reset_index(drop=True)
    values = data[column].astype(object)
    if split:
        data[column] = values.map(lambda v: str(v).split(";"))
        data = data.explode(column, ignore_index=True)
    data[column] = data[column].map(lambda v: str(v).strip())
    data = data[~data[column].str.casefold().isin(EMPTY_VALUES)]
    if data.empty:
        return None
    matrix = pd.crosstab(data[ID], data[column]).gt(0).astype("int8")
    matrix = matrix.reindex(sample_ids, fill_value=0)
    matrix.columns.name = None
    return matrix


def summarize(matrices, samples, groups):
    """Tidy prevalence table and shared/unique table for every feature type."""
    prevalence, shared = [], []
    for comparison, group_column in COMPARISONS.items():
        labels = samples[group_column]
        present = [g for g in groups if (labels == g).any()]
        for kind, matrix in matrices.items():
            counts = {}
            for group in present:
                members = matrix[labels == group]
                counts[group] = members.sum(axis=0)
                prevalence.append(pd.DataFrame({
                    "comparison": comparison, "feature_type": kind,
                    "feature": matrix.columns, "group": group,
                    "n_present": counts[group].to_numpy(), "n_total": len(members),
                    "prevalence_pct": 100 * counts[group].to_numpy() / len(members)}))
            for feature in matrix.columns:
                found = [g for g in present if counts[g][feature] > 0]
                if len(present) < 2:
                    status = "Not comparable (fewer than two groups)"
                elif not found:
                    status = "Only in unassigned samples"
                elif len(found) == 1:
                    status = f"Only {found[0]}"
                elif len(found) == len(present):
                    status = "Shared by all groups"
                else:
                    status = "Shared by some groups"
                shared.append({"comparison": comparison, "feature_type": kind,
                               "feature": feature, "groups_detected": "; ".join(found),
                               "n_groups_detected": len(found), "status": status})
    columns = ["comparison", "feature_type", "feature", "group", "n_present", "n_total",
               "prevalence_pct"]
    table = (pd.concat(prevalence, ignore_index=True) if prevalence
             else pd.DataFrame(columns=columns))
    return table, pd.DataFrame(shared)


def identity_audit(hits):
    if IDENTITY not in hits.columns:
        return None
    values = pd.to_numeric(hits[IDENTITY], errors="coerce")
    table = values.groupby(hits["Best_Hit_ARO"].astype(object)).agg(
        ["median", "min", "max", "size"])
    table.columns = ["median_identity", "min_identity", "max_identity", "n_hits"]
    return table.rename_axis("determinant").sort_values(
        "median_identity", kind="stable").reset_index()


def prepare_output(out, inputs):
    """Replace a previous ResistoScope run. Never delete any other non-empty folder."""
    out = Path(out).resolve()
    if any(out in Path(p).resolve().parents for p in inputs):
        raise ValueError("An input file is inside the output folder. Choose another --out.")
    if out.exists():
        if not out.is_dir():
            raise ValueError(f"--out is not a folder: {out}")
        if (out / MARKER).is_file():
            shutil.rmtree(out)
        elif any(out.iterdir()):
            raise ValueError(f"{out} is not empty and was not created by ResistoScope, "
                             "so it will not be deleted. Choose another --out.")
    (out / "tables").mkdir(parents=True)
    (out / MARKER).write_text("Created by ResistoScope. Replaced on every run.\n")
    return out


def write_excel(path, sheets):
    from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE

    def clean(value):
        return ILLEGAL_CHARACTERS_RE.sub("", value) if isinstance(value, str) else value

    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        for name, frame in sheets.items():
            if len(frame) >= 1_048_576 or frame.shape[1] > 16_384:
                print(f"NOTE: '{name}' is too large for Excel; use the CSV file.")
                continue
            safe = frame.astype(object).apply(lambda column: column.map(clean))
            safe.columns = [clean(str(c)) for c in frame.columns]
            safe.to_excel(writer, sheet_name=name, index=False)


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def run_compare(args):
    default_rules = Path(__file__).parent / "data" / "groups.yaml"
    rules_path = Path(args.groups) if args.groups else default_rules
    rules = Rules(rules_path)
    rgi, names, sample_column = load_rgi(args)
    samples, absent, metadata_columns = load_samples(args, rules, names)
    hits, filter_settings, filter_counts = filter_hits(rgi, args)

    # The denominator is every sample in the RGI table, before any filter.
    sample_ids = samples.index
    matrices = {}
    for kind, (aliases, split) in FEATURES.items():
        column = find_column(hits, None, aliases, kind, preferred=aliases[:1], required=False)
        matrix = presence_matrix(hits, column, split, sample_ids) if column else None
        if matrix is None:
            print(f"NOTE: no '{aliases[0]}' values; the {kind} tables are skipped.")
        else:
            matrices[kind] = matrix

    samples["n_hits_total"] = rgi.groupby(ID).size().reindex(sample_ids).astype(int)
    samples["n_hits_kept"] = (
        hits.groupby(ID).size().reindex(sample_ids, fill_value=0).astype(int))
    samples["n_determinants"] = matrices["determinant"].sum(axis=1).astype(int)
    front = [c for c in RESERVED if c in samples.columns]
    sample_table = samples[[c for c in samples.columns if c not in front]]
    sample_table = pd.concat(
        [samples[[c for c in front if c != ID]], sample_table], axis=1).reset_index()

    group_sizes = pd.DataFrame([
        {"comparison": comparison, "group": group,
         "n_samples": int((samples[column] == group).sum())}
        for comparison, column in COMPARISONS.items()
        for group in rules.groups + [UNASSIGNED]])
    prevalence, shared = summarize(matrices, samples, rules.groups)

    tables = {"samples": sample_table, "group_sizes": group_sizes,
              "prevalence": prevalence, "shared_unique": shared}
    audit = identity_audit(hits)
    if audit is not None:
        tables["identity_audit"] = audit
    for kind, matrix in matrices.items():
        tables[f"{kind}_matrix"] = pd.concat(
            [samples[list(COMPARISONS.values())], matrix], axis=1).reset_index()

    inputs = [args.rgi, args.metadata, rules_path]
    out = prepare_output(args.out, inputs)
    for name, frame in tables.items():
        frame.to_csv(out / "tables" / f"{name}.csv", index=False, encoding="utf-8")
    group_columns = samples[list(COMPARISONS.values())].reset_index()
    hits.merge(group_columns, on=ID, how="left").to_csv(
        out / "tables" / "hits_filtered.csv", index=False)
    sample_table[sample_table["group_expanded"] == UNASSIGNED].to_csv(
        out / "tables" / "unassigned_samples.csv", index=False)
    absent.to_csv(out / "tables" / "metadata_without_rgi_rows.csv", index=False)
    write_excel(out / "ResistoScope_results.xlsx", tables)

    run_info = {
        "resistoscope_version": __version__,
        "run_time_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "rgi_version": args.rgi_version,
        "card_version": args.card_version,
        "inputs": {label: {"file": Path(path).name, "sha256": sha256(path)}
                   for label, path in zip(("rgi", "metadata", "groups"), inputs)},
        "columns": {"rgi_sample_id": sample_column, **metadata_columns},
        "id_regex": args.id_regex,
        "groups": rules.groups,
        "filters": filter_settings,
        "hit_counts": filter_counts,
        "sample_counts": {
            "in_rgi_table": len(samples),
            "with_no_hits_after_filtering": int((samples["n_hits_kept"] == 0).sum()),
            "without_metadata": int((samples["has_metadata"] == "no").sum()),
            "metadata_without_rgi_rows": len(absent)},
        "software": {"python": platform.python_version(), "pandas": pd.__version__,
                     "numpy": np.__version__},
    }
    (out / "run_info.json").write_text(json.dumps(run_info, indent=2), encoding="utf-8")

    print(f"Samples: {len(samples):,} | hits kept: {len(hits):,} of {len(rgi):,} | "
          f"determinants: {matrices['determinant'].shape[1]:,}")
    print(group_sizes.to_string(index=False))
    if run_info["sample_counts"]["without_metadata"]:
        print(f"WARNING: {run_info['sample_counts']['without_metadata']} RGI samples have "
              "no metadata and are Unknown.")
    print(f"Results written to {out}")
