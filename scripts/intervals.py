"""Keep estimates, suppress non-estimable bounds in numeric output tables."""
import csv
from pathlib import Path

def fixed(row):
    return (row.get("se") not in (None, "", "NA") and float(row["se"]) < 1e-12
            or row["ci_low"] not in ("", "NA") and row["ci_low"] == row["ci_high"])

for path in Path("outputs").rglob("*.csv"):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not {"ci_low", "ci_high"}.issubset(reader.fieldnames or []):
            continue
        rows = list(reader)
    changed = False
    for row in rows:
        if fixed(row) and row["ci_low"] not in ("", "NA"):
            row["ci_low"] = row["ci_high"] = "NA"
            changed = True
    if changed:
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=reader.fieldnames)
            writer.writeheader()
            writer.writerows(rows)
