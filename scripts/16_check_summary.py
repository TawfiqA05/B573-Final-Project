#!/usr/bin/env python3
"""16. Check results/summary.md against results/numbers.json.

Every finding in summary.md quotes its values as `key = value` inside backticks,
for example `tcga.samples_final = 1194`. This script checks that every quoted key
exists in numbers.json and that the quoted value is the value in the file.
It prints SUMMARY_OK only if nothing is missing and nothing differs.
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PAIR = re.compile(r"`([A-Za-z0-9_.]+) = ([^`]+)`")


def same(quoted, actual):
    if isinstance(actual, bool):
        return quoted.strip().lower() == str(actual).lower()
    if isinstance(actual, (int, float)):
        try:
            return float(quoted.replace(",", "")) == float(actual)
        except ValueError:
            return False
    return quoted.strip() == str(actual)


def main():
    numbers = json.loads((ROOT / "results" / "numbers.json").read_text())
    text = (ROOT / "results" / "summary.md").read_text()
    pairs = PAIR.findall(text)
    missing = [k for k, _ in pairs if k not in numbers]
    wrong = [(k, v, numbers[k]) for k, v in pairs if k in numbers and not same(v, numbers[k])]
    for k in missing:
        print("MISSING KEY:", k)
    for k, v, actual in wrong:
        print(f"MISMATCH: {k} quoted as {v!r}, numbers.json has {actual!r}")
    print(f"checked {len(pairs)} quoted numbers: {len(missing)} missing, {len(wrong)} mismatched")
    if missing or wrong or not pairs:
        sys.exit("SUMMARY_CHECK_FAILED")
    print("SUMMARY_OK")


if __name__ == "__main__":
    main()
