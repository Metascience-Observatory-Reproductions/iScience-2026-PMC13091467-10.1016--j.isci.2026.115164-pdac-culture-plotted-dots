"""Regenerate the 126 plotted dots of Figure 8 D, E and F with Python's random.seed(7); random.uniform().

Paper: "Stage-resolved gene drivers of pancreatic ductal adenocarcinoma progression and therapeutic
vulnerabilities", iScience 29, 115164 (2026). https://doi.org/10.1016/j.isci.2026.115164

The values are the heights of the open circles in panels D (FHIT), E (IL17RD) and F (B2M) of Figure 8
(relative mRNA expression of 14 patient-derived cultures, three dots per culture), read from the vector
graphics of the article PDF by extract_figure_points.py and written to the CSV next to this script.
One stream, seeded once, draws them in panel order (D, E, then F), each panel in three groups:

    import random
    random.seed(7)
    for each gene:  group means m = (2, 1, 0.5) FHIT, (3.5, 2.45, 1.925) IL17RD, (5, 1.25, 4) B2M
        resected   (5 cultures x 3 dots = 15 draws):  random.uniform(0.6 * m, 1.4 * m)
        primary    (15 draws)
        liver_meta (4 cultures x 3 dots = 12 draws)

Draws 0-41 are panel D, 42-83 panel E and 84-125 panel F. A dot position in a PDF has no printed digits:
the page y coordinates are stored with 3 decimals and the axis ticks are located to about 0.03 pt. The
comparison therefore uses a tolerance of TOL_PT = 0.1 pt (0.3% to 1.3% of the 8 to 35 pt spread of a group),
measured on the page's y axis, instead of a printed rounding step.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import random
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "iScience-2026-PMC13091467-10.1016--j.isci.2026.115164-pdac-culture-plotted-dots.csv"
AXES = HERE / "axes.csv"
TOL_PT = 0.1

SEED = 7
GROUPS = [("resected", 15), ("primary", 15), ("liver_meta", 12)]
# panel -> (gene, group means m; each group is uniform on [0.6 m, 1.4 m])
PANELS = {
    "D": ("FHIT", [2.0, 1.0, 0.5]),
    "E": ("IL17RD", [3.5, 2.45, 1.925]),
    "F": ("B2M", [5.0, 1.25, 4.0]),
}


def generate():
    """{(panel, group, dot_in_group): (stream position, generated value)}"""
    rng = random.Random(SEED)
    out, pos = {}, 0
    for panel, (_, means) in PANELS.items():
        for (group, n), m in zip(GROUPS, means):
            for k in range(n):
                out[panel, group, k + 1] = (pos, rng.uniform(0.6 * m, 1.4 * m))
                pos += 1
    return out


def calibration():
    """panel -> (a, b) of value = a + b * y_pt, least squares over the axis ticks."""
    ticks = {}
    for r in csv.DictReader(open(AXES, encoding="utf-8")):
        ticks.setdefault(r["panel"], []).append((float(r["tick_y_pt"]), float(r["tick_label"])))
    cal = {}
    for p, t in ticks.items():
        t = np.array(t)
        b, a = np.polyfit(t[:, 0], t[:, 1], 1)
        cal[p] = (a, b)
    return cal


def main():
    gen, cal = generate(), calibration()
    rows, worst, bad = [], 0.0, 0
    for r in csv.DictReader(open(DATA, encoding="utf-8")):
        if r["panel"] not in PANELS:
            continue
        pos, g = gen[r["panel"], r["group"], int(r["dot_in_group"])]
        a, b = cal[r["panel"]]
        pub, y = float(r["value"]), float(r["y_pt"])
        y_gen = (g - a) / b
        dy = y - y_gen
        worst = max(worst, abs(dy))
        bad += abs(dy) > TOL_PT
        rows.append({"panel": r["panel"], "gene": PANELS[r["panel"]][0], "group": r["group"], "culture": r["culture"],
                     "dot_in_group": r["dot_in_group"], "stream_position": pos,
                     "published": r["value"], "generated": repr(g), "diff": f"{pub - g:.2e}",
                     "published_y_pt": r["y_pt"], "generated_y_pt": f"{y_gen:.4f}", "diff_y_pt": f"{dy:.4f}"})
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for p, (gene, _) in PANELS.items():
        sub = [x for x in rows if x["panel"] == p]
        ok = sum(abs(float(x["diff_y_pt"])) <= TOL_PT for x in sub)
        print(f"panel {p} ({gene}): {ok} of {len(sub)} dots within {TOL_PT} pt of the generated value")
    print(f"largest |published - generated| = {worst:.4f} pt")
    print(f"\n{len(rows) - bad} of {len(rows)} plotted dots reproduced (within {TOL_PT} pt) by random.seed({SEED}); random.uniform().")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
