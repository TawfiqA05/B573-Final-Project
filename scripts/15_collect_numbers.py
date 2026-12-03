#!/usr/bin/env python3
"""15. Merge the per-step number files into results/numbers.json.

Each analysis script writes the numbers it produces to results/numbers/<step>.json.
This script merges them into one flat file, results/numbers.json, which is the
single source for every number in the slides and the report.

Keys must be unique across steps, and the script stops if two steps disagree.
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PARTS = ROOT / "results" / "numbers"
OUT = ROOT / "results" / "numbers.json"


def main():
    merged, origin = {}, {}
    for part in sorted(PARTS.glob("*.json")):
        for key, value in json.loads(part.read_text()).items():
            if key in merged and merged[key] != value:
                sys.exit(f"CONFLICT: {key} is {merged[key]!r} in {origin[key]} and {value!r} in {part.name}")
            merged[key] = value
            origin[key] = part.name
    OUT.write_text(json.dumps(dict(sorted(merged.items())), indent=1) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)}: {len(merged)} numbers from {len(list(PARTS.glob('*.json')))} files")


if __name__ == "__main__":
    main()
