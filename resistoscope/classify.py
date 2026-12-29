"""Assign samples to user-defined groups using the rules in a groups YAML file."""
import re

import pandas as pd
import yaml

from .common import UNASSIGNED


def normalize(text):
    return re.sub(r"\s+", " ", str(text).strip()).casefold()


def _strings(values, where):
    values = values or []
    if not isinstance(values, list) or not all(isinstance(v, str) for v in values):
        raise ValueError(f"{where} must be a list of quoted text values")
    return values


class Rules:
    def __init__(self, path):
        with open(path, encoding="utf-8") as handle:
            config = yaml.safe_load(handle)
        if not isinstance(config, dict) or not isinstance(config.get("source_rules"), dict):
            raise ValueError(f"{path}: a 'source_rules' section is required")
        self.missing = {normalize(v) for v in
                        _strings(config.get("missing_values"), "missing_values")} | {""}
        self.groups = list(config["source_rules"])
        if len(self.groups) < 2 or not all(isinstance(g, str) for g in self.groups):
            raise ValueError("source_rules needs at least two named groups")
        if UNASSIGNED in self.groups:
            raise ValueError(f"'{UNASSIGNED}' is reserved and cannot be a group name")

        self.exact, self.patterns = {}, {}
        for group, rule in config["source_rules"].items():
            rule = rule or {}
            for text in _strings(rule.get("exact"), f"{group}: exact"):
                if self.exact.setdefault(normalize(text), group) != group:
                    raise ValueError(f"'{text}' is listed as exact in two groups")
            words = _strings(rule.get("keywords"), f"{group}: keywords")
            if any(not w.strip() for w in words):
                raise ValueError(f"{group}: empty keyword")
            if words:
                self.patterns[group] = re.compile(
                    r"\b(" + "|".join(map(re.escape, words)) + r")\b", re.IGNORECASE)

        self.host_rules = []
        for rule in config.get("host_rules") or []:
            if rule.get("group") not in self.groups:
                raise ValueError(f"host_rules: unknown group '{rule.get('group')}'")
            words = _strings(rule.get("contains"), "host_rules: contains")
            if any(not w.strip() for w in words):
                raise ValueError("host_rules: empty text in 'contains'")
            self.host_rules.append(
                (str(rule.get("category")), rule["group"], [w.casefold() for w in words]))

    def clean(self, value):
        """Return the trimmed text, or NA when it means 'no information'."""
        if pd.isna(value) or normalize(value) in self.missing:
            return pd.NA
        return str(value).strip()

    def source_group(self, value):
        if pd.isna(value):
            return UNASSIGNED
        text = str(value).strip()
        if normalize(text) in self.exact:
            return self.exact[normalize(text)]
        found = [g for g, pattern in self.patterns.items() if pattern.search(text)]
        return found[0] if len(found) == 1 else UNASSIGNED

    def host_group(self, value):
        """Return (group, category) for a host description."""
        if pd.isna(value):
            return UNASSIGNED, UNASSIGNED
        text = str(value).strip().casefold()
        found = list(dict.fromkeys(
            (category, group) for category, group, words in self.host_rules
            if any(w in text for w in words)))
        if not found:
            return UNASSIGNED, "Other host / Unclassified"
        if len(found) > 1:
            return UNASSIGNED, "Mixed / Conflicting host description"
        return found[0][1], found[0][0]
