"""Run with: pytest. Counts are checked against the raw input files."""
import csv
import json
import shutil
from pathlib import Path

import pandas as pd
import pytest

from resistoscope.cli import main

ROOT = Path(__file__).resolve().parents[1]
RGI = ROOT / "example" / "rgi_results.tsv"
METADATA = ROOT / "example" / "metadata.csv"
COVERAGE = "Percentage Length of Reference Sequence"


def compare(out, *extra, rgi=RGI, metadata=METADATA):
    return main(["compare", "--rgi", str(rgi), "--metadata", str(metadata), "--out", str(out),
                 "--rgi-version", "test", "--card-version", "test", *extra])


def raw_rows():
    with open(RGI, encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def raw_presence(column="Best_Hit_ARO", split=False):
    found = {}
    for row in raw_rows():
        for value in row[column].split(";") if split else [row[column]]:
            found.setdefault(value.strip(), set()).add(row["Sample"])
    return found


def table(results, name):
    return pd.read_csv(results / "tables" / f"{name}.csv")


def write_rgi(path, change):
    rows = [change(dict(row)) for row in raw_rows()]
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    out = tmp_path_factory.mktemp("run") / "results"
    assert compare(out, "--cluster-col", "cluster") == 0
    return out


@pytest.mark.parametrize("kind,column,split", [
    ("determinant", "Best_Hit_ARO", False), ("gene_family", "AMR Gene Family", False),
    ("drug_class", "Drug Class", True), ("mechanism", "Resistance Mechanism", True)])
def test_matrices_match_raw_input(results, kind, column, split):
    matrix = table(results, f"{kind}_matrix").set_index("sample_id")
    expected = raw_presence(column, split)
    assert set(matrix.columns) - {"group_strict", "group_expanded"} == set(expected)
    for feature, samples in expected.items():
        assert set(matrix.index[matrix[feature] == 1]) == samples


def test_prevalence_matches_raw_input(results):
    samples = table(results, "samples").set_index("sample_id")
    expected = raw_presence()
    prevalence = table(results, "prevalence").query("feature_type == 'determinant'")
    assert len(prevalence) == len(expected) * 2 * 2  # features x comparisons x groups
    for row in prevalence.itertuples():
        members = set(samples.index[samples[f"group_{row.comparison}"] == row.group])
        assert row.n_total == len(members)
        assert row.n_present == len(members & expected[row.feature])


def test_group_assignment(results):
    samples = table(results, "samples").set_index("sample_id")
    assert samples.loc["DEMO_01", "group_strict"] == "Environmental"
    assert samples.loc["DEMO_13", "group_strict"] == "Non-environmental"
    assert samples.loc["DEMO_25", "group_expanded"] == "Unknown"
    assert samples.loc["DEMO_28", "group_strict"] == "Unknown"
    assert samples.loc["DEMO_28", "group_expanded"] == "Environmental"
    assert samples.loc["DEMO_28", "group_basis"] == "Host_fallback_missing_source"
    assert list(table(results, "metadata_without_rgi_rows")["sample_id"]) == ["DEMO_31"]


def test_filters_are_applied_and_recorded(tmp_path):
    out = tmp_path / "results"
    assert compare(out, "--min-identity", "50", "--min-coverage", "80",
                   "--cutoffs", "strict") == 0
    expected = [r for r in raw_rows() if float(r["Best_Identities"]) >= 50
                and float(r[COVERAGE]) >= 80 and r["Cut_Off"] == "Strict"]
    assert len(table(out, "hits_filtered")) == len(expected)
    assert len(table(out, "samples")) == len({r["Sample"] for r in raw_rows()})
    info = json.loads((out / "run_info.json").read_text())
    assert info["filters"] == {"cutoffs": ["Strict"], "min_identity": 50.0,
                               "min_coverage": 80.0}
    assert info["hit_counts"]["rows_kept"] == len(expected)
    assert info["rgi_version"] == "test" and info["card_version"] == "test"


def test_sample_with_all_hits_filtered_stays_in_denominator(tmp_path):
    def lower(row):
        if row["Sample"] == "DEMO_01":
            row["Best_Identities"] = "10.0"
        return row

    out = tmp_path / "results"
    rgi = write_rgi(tmp_path / "rgi.tsv", lower)
    assert compare(out, "--min-identity", "30", rgi=rgi) == 0
    samples = table(out, "samples").set_index("sample_id")
    assert samples.loc["DEMO_01", "n_hits_kept"] == 0
    sizes = table(out, "group_sizes").query("comparison == 'strict'").set_index("group")
    assert sizes.loc["Environmental", "n_samples"] == (
        samples["group_strict"] == "Environmental").sum()
    assert samples.loc["DEMO_01", "group_strict"] == "Environmental"


def test_id_regex(tmp_path):
    def rename(row):
        row["Sample"] += "_assembly_genomic"
        return row

    rgi = write_rgi(tmp_path / "rgi.tsv", rename)
    assert compare(tmp_path / "a", rgi=rgi) == 2  # no exact match
    assert compare(tmp_path / "b", "--id-regex", r"DEMO_\d+", rgi=rgi) == 0
    assert len(table(tmp_path / "b", "samples")) == 30
    assert compare(tmp_path / "c", "--id-regex", "DEMO", rgi=rgi) == 2  # IDs would merge


def test_custom_groups(tmp_path):
    rules = tmp_path / "groups.yaml"
    rules.write_text('source_rules:\n'
                     '  Soil: {keywords: ["soil"]}\n'
                     '  Water: {keywords: ["water", "seawater", "wastewater"]}\n'
                     '  Food: {keywords: ["kimchi", "cheese", "milk", "natto"]}\n',
                     encoding="utf-8")
    out = tmp_path / "results"
    assert compare(out, "--groups", str(rules)) == 0
    sizes = table(out, "group_sizes").query("comparison == 'strict'").set_index("group")
    assert sizes["n_samples"].to_dict() == {"Soil": 4, "Water": 4, "Food": 4, "Unknown": 18}


@pytest.mark.parametrize("damaged,message", [("995", "above 100"), ("99,5", "non-numeric")])
def test_damaged_decimals_are_rejected(tmp_path, capsys, damaged, message):
    def damage(row):
        row["Best_Identities"] = damaged
        return row

    rgi = write_rgi(tmp_path / "rgi.tsv", damage)
    assert compare(tmp_path / "results", rgi=rgi) == 2
    assert message in capsys.readouterr().err


def test_only_resistoscope_folders_are_replaced(tmp_path):
    precious = tmp_path / "mine"
    precious.mkdir()
    (precious / "thesis.docx").write_text("keep me")
    assert compare(precious) == 2
    assert (precious / "thesis.docx").read_text() == "keep me"

    out = tmp_path / "results"
    assert compare(out) == 0
    (out / "old_file.txt").write_text("from the previous run")
    assert compare(out) == 0
    assert not (out / "old_file.txt").exists()


def test_excel_and_spanish_csv_metadata(tmp_path, results):
    metadata = pd.read_csv(METADATA, dtype=str)
    metadata["Descripción"] = "muestra número 1"
    excel, latin = tmp_path / "metadata.xlsx", tmp_path / "metadata.csv"
    metadata.to_excel(excel, index=False)
    metadata.to_csv(latin, sep=";", index=False, encoding="latin-1")
    expected = table(results, "samples")["group_expanded"].tolist()
    for number, path in enumerate((excel, latin)):
        out = tmp_path / f"results{number}"
        assert compare(out, metadata=path) == 0
        assert table(out, "samples")["group_expanded"].tolist() == expected


def test_mosquito_report(results):
    assert main(["report", "--results", str(results), "--subset", "mosquito"]) == 0
    folder = results / "reports" / "mosquito"
    assert set(pd.read_csv(folder / "samples.csv")["sample_id"]) == {
        "DEMO_25", "DEMO_26", "DEMO_27"}
    assert "Small subset" in (folder / "summary.md").read_text(encoding="utf-8")


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="R is not installed")
def test_r_statistics_match_scipy(results):
    stats = pytest.importorskip("scipy.stats")
    assert main(["stats", "--results", str(results)]) == 0
    tests = pd.read_csv(results / "stats" / "group_tests.csv")
    for row in tests.itertuples():
        expected = stats.fisher_exact(
            [[row.group_1_present, row.group_1_total - row.group_1_present],
             [row.group_2_present, row.group_2_total - row.group_2_present]])[1]
        assert row.p_value == pytest.approx(min(expected, 1.0), rel=1e-6)
    for _, block in tests.groupby(["comparison", "feature_type"]):
        assert block["q_value"].to_numpy() == pytest.approx(
            stats.false_discovery_control(block["p_value"].clip(upper=1)), rel=1e-6)
    hit = tests.query("comparison == 'strict' and feature == 'demo_tet'").iloc[0]
    assert hit["significant"] == "yes"
    clustered = pd.read_csv(results / "stats" / "group_tests_dereplicated.csv")
    assert clustered["group_1_total"].iloc[0] < tests["group_1_total"].iloc[0]


def test_cluster_zero_is_a_real_cluster(tmp_path):
    metadata = pd.read_csv(METADATA, dtype=str)
    metadata["cluster"] = None
    metadata.loc[metadata["sample_id"].isin(["DEMO_13", "DEMO_14"]), "cluster"] = "0"
    metadata.loc[metadata["sample_id"] == "DEMO_15", "cluster"] = "-"
    path = tmp_path / "metadata.csv"
    metadata.to_csv(path, index=False)
    out = tmp_path / "results"
    assert compare(out, "--cluster-col", "cluster", metadata=path) == 0
    samples = pd.read_csv(out / "tables" / "samples.csv", dtype=str).set_index("sample_id")
    assert samples.loc["DEMO_13", "cluster"] == "0"
    assert pd.isna(samples.loc["DEMO_15", "cluster"])


def test_init_does_not_overwrite(tmp_path):
    assert main(["init", "--out", str(tmp_path)]) == 0
    (tmp_path / "groups.yaml").write_text("edited", encoding="utf-8")
    assert main(["init", "--out", str(tmp_path)]) == 0
    assert (tmp_path / "groups.yaml").read_text(encoding="utf-8") == "edited"
    assert (tmp_path / "subsets.yaml").is_file()
