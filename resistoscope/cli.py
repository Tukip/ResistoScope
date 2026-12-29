"""Command-line interface."""
import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

from . import __version__
from .common import require_results_folder
from .compare import run_compare
from .report import run_report

PACKAGE = Path(__file__).parent


def percentage(text):
    value = float(text)
    if not 0 <= value <= 100:
        raise argparse.ArgumentTypeError("must be between 0 and 100")
    return value


def non_negative(text):
    value = float(text)
    if value < 0:
        raise argparse.ArgumentTypeError("must be 0 or more")
    return value


def run_init(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    for name in ("groups.yaml", "subsets.yaml"):
        target = out / name
        if target.exists():
            print(f"Kept existing {target}")
        else:
            shutil.copyfile(PACKAGE / "data" / name, target)
            print(f"Created {target}")


def run_stats(args):
    results = require_results_folder(args.results)
    if args.min_group_size < 1 or not 0 < args.alpha < 1:
        raise ValueError("--min-group-size must be at least 1 and --alpha between 0 and 1")
    rscript = shutil.which("Rscript")
    if rscript is None:
        raise ValueError("Rscript was not found. Install R and add it to PATH.")
    script = PACKAGE / "r" / "compare_groups.R"
    subprocess.run([rscript, str(script), str(results), str(args.min_group_size),
                    str(args.alpha)], check=True)


def build_parser():
    parser = argparse.ArgumentParser(
        prog="resistoscope", description="Comparative analysis of RGI/CARD results.")
    parser.add_argument("--version", action="version", version=f"ResistoScope {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)

    init = commands.add_parser("init", help="copy the editable configuration files")
    init.add_argument("--out", default="resistoscope_config")
    init.set_defaults(run=run_init)

    compare = commands.add_parser("compare", help="run the comparative analysis")
    add = compare.add_argument
    add("--rgi", required=True, help="combined tab-delimited RGI table")
    add("--metadata", required=True, help="CSV, TSV, XLSX or XLS")
    add("--out", required=True, help="results folder (replaced if it is a previous run)")
    add("--rgi-version", required=True, help="from: rgi main --version")
    add("--card-version", required=True, help="from: rgi database --version --all")
    add("--groups", help="groups YAML (default: built-in rules)")
    add("--id-regex", help="extract the sample ID from names in both files")
    add("--sample-col", help="sample ID column in the RGI table")
    add("--metadata-id-col")
    add("--metadata-sheet", default=0, type=lambda s: int(s) if s.isdigit() else s,
        help="Excel sheet name or number (first sheet = 0)")
    add("--source-col")
    add("--host-col")
    add("--cluster-col", help="metadata column with a strain cluster (MLST, ANI...)")
    add("--cutoffs", nargs="+", type=str.capitalize, choices=["Perfect", "Strict", "Loose"],
        help="RGI cut-offs to keep (default: Perfect Strict)")
    add("--min-identity", type=percentage)
    add("--min-coverage", type=non_negative,
        help="minimum percentage length of the reference sequence")
    compare.set_defaults(run=run_compare)

    stats = commands.add_parser("stats", help="run the R statistics on a results folder")
    stats.add_argument("--results", required=True)
    stats.add_argument("--min-group-size", type=int, default=10)
    stats.add_argument("--alpha", type=float, default=0.05)
    stats.set_defaults(run=run_stats)

    report = commands.add_parser("report", help="summarize a subset of samples")
    report.add_argument("--results", required=True)
    report.add_argument("--subset", required=True, help="for example: mosquito")
    report.add_argument("--subsets", help="subsets YAML (default: built-in)")
    report.add_argument("--min-group-size", type=int, default=10)
    report.set_defaults(run=run_report)
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        args.run(args)
    except (ValueError, OSError, yaml.YAMLError, re.error) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    except subprocess.CalledProcessError as error:
        print("ERROR: the R script failed (see the messages above).", file=sys.stderr)
        return error.returncode or 1
    return 0
