"""File reading, column detection and the output-folder marker."""
import re
from pathlib import Path

import pandas as pd

ID = "sample_id"
UNASSIGNED = "Unknown"
MARKER = ".resistoscope_run"


def header_key(name):
    return re.sub(r"[^a-z0-9]+", "", str(name).casefold())


def read_table(path, sheet=0, sep=None):
    """Read CSV, TSV or Excel with every value kept as text."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"File not found: {path}")
    if path.suffix.lower() in {".xlsx", ".xls"}:
        frame = pd.read_excel(path, sheet_name=sheet, dtype=str)
    else:
        for encoding in ("utf-8-sig", "latin-1"):
            try:
                delimiter = sep
                if delimiter is None:
                    with open(path, encoding=encoding) as handle:
                        header = handle.readline()
                    delimiter = max("\t;,", key=header.count)
                frame = pd.read_csv(path, sep=delimiter, dtype=str, encoding=encoding,
                                    low_memory=False)
                break
            except UnicodeDecodeError:
                continue
    frame.columns = [str(c).strip() for c in frame.columns]
    return frame


def find_column(frame, explicit, aliases, what, preferred=(), required=True):
    if explicit:
        if explicit not in frame.columns:
            raise ValueError(f"Column '{explicit}' ({what}) not found. "
                             f"Columns: {list(frame.columns)}")
        return explicit
    lookup = {header_key(c): c for c in frame.columns}
    matches = list(dict.fromkeys(
        lookup[header_key(a)] for a in aliases if header_key(a) in lookup))
    if len(matches) == 1:
        return matches[0]
    if matches:
        for name in preferred:
            if header_key(name) in lookup:
                return lookup[header_key(name)]
        raise ValueError(f"Several columns could be the {what}: {matches}. "
                         "Choose one with the matching command-line option.")
    if required:
        raise ValueError(f"No {what} column found. Columns: {list(frame.columns)}")
    return None


def require_results_folder(path):
    path = Path(path)
    if not (path / MARKER).is_file():
        raise ValueError(f"{path} is not a ResistoScope results folder. "
                         "Run 'resistoscope compare' first.")
    return path
