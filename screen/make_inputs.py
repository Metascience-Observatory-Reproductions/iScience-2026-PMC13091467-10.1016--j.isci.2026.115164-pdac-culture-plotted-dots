"""Write the two CSV inputs of the independent `rngdetect screen` from the dots read by extract_figure_points.py.

figure8_y_pt_by_panel.csv  one column per panel A-K (J split by dot colour): the dots' page y coordinates (pt), in drawing order
figure8_y_pt_by_group.csv  one column per group (resected 15, primary 15, liver_meta 12 dots) of panels A, B, C, G, H, I

Panels D, E, F (reproduced) are in the first file only, as whole panels with three different groups each.
Run from the repository root: python screen/make_inputs.py
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
pts = list(csv.DictReader(open(HERE.parent / "iScience-2026-PMC13091467-10.1016--j.isci.2026.115164-pdac-culture-plotted-dots.csv")))


def write(name, cols):
    n = max(len(v) for v in cols.values())
    with open(HERE / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(list(cols))
        for i in range(n):
            w.writerow([v[i] if i < len(v) else "" for v in cols.values()])


by_panel = {}
for p in pts:
    key = "panel_J_" + p["color"] if p["panel"] == "J" else "panel_" + p["panel"]   # J: red control, cyan oligomycin
    by_panel.setdefault(key, []).append(p["y_pt"])
write("figure8_y_pt_by_panel.csv", dict(sorted(by_panel.items())))
by_group = {}
for pan in "ABCGHI":
    for g in ("resected", "primary", "liver_meta"):
        by_group[f"{pan}_{g}"] = [p["y_pt"] for p in pts if p["panel"] == pan and p["group"] == g]
write("figure8_y_pt_by_group.csv", by_group)
