"""
Split a WebPlotDigitizer multi-dataset export into one CSV per probe.

WebPlotDigitizer's "export all datasets" file has one X,Y column pair per
dataset, with the dataset names in the first row (e.g. "5.6mm Canine 4").
This writes results/validation/<canine>_<radius>mm.csv (e.g.
canine4_5.6mm.csv) with columns time_s,T_C, sorted by time, which the
plotting scripts overlay automatically.

Usage (from the project root):
    python -m analysis.import_wpd path/to/wpd_datasets.csv
"""
import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "validation"
RADII = (5.6, 7.0, 8.4)


def parse_name(name):
    """'5.6mm Canine 4' or '5.6 Canine 5' -> ('canine4', 5.6)."""
    r = re.search(r"(\d+(?:\.\d+)?)\s*mm|^\s*(\d+(?:\.\d+)?)", name)
    c = re.search(r"canine\s*(\d+)", name, re.IGNORECASE)
    if not (r and c):
        raise ValueError(f"cannot parse dataset name {name!r}")
    radius = float(r.group(1) or r.group(2))
    radius = min(RADII, key=lambda x: abs(x - radius))
    return f"canine{c.group(1)}", radius


def main(path):
    rows = list(csv.reader(Path(path).read_text(encoding="utf-8-sig").splitlines()))
    names = rows[0]
    data_rows = rows[2:]
    OUT.mkdir(parents=True, exist_ok=True)
    for j in range(0, len(names), 2):
        if not names[j].strip():
            continue
        cid, radius = parse_name(names[j])
        pts = []
        for row in data_rows:
            try:
                pts.append((float(row[j]), float(row[j + 1])))
            except (ValueError, IndexError):
                continue
        pts.sort()
        f = OUT / f"{cid}_{radius:.1f}mm.csv"
        with f.open("w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["time_s", "T_C"])
            w.writerows(pts)
        print(f"{names[j]!r:20s} -> {f.name}  ({len(pts)} points)")


if __name__ == "__main__":
    main(sys.argv[1])
