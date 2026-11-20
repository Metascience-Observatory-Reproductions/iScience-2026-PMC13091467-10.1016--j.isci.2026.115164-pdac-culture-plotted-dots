"""Read the plotted dots of Figure 8 (page 12 of the article PDF) and convert them to axis units.

Needs PyMuPDF and the article PDF saved as sources/10.1016--j.isci.2026.115164.pdf
(open access, not redistributed with this repository).
Writes three CSV files that the other scripts read:

  axes.csv     the y-axis tick marks of each panel (PDF y coordinate and tick label)
  <name>.csv   one row per plotted dot: panel, measured quantity, group, culture, dot number, PDF x
               and y coordinates (pt) and the value read off the y axis
  bars.csv     one row per bar of panels A-I: the bar's top edge and the ends of its error bar
               (PDF y coordinate and value)

How it works: panels A-I are bar charts with three open circles per bar, J and K are dot plots.
Each open circle of A-I is a black filled 96-segment polygon (3.2-3.3 pt wide) plus a white
one; J and K dots are filled Bezier circles (3.8-4.0 pt wide, red or cyan). The dot's position
is the mean of the 96 polygon vertices (A-I) or the centre of the bounding box (J, K). Dots are kept in the order in which the PDF draws them. The
axis of each panel is a path of small rectangles: the centre of each rectangle is a tick mark,
and the number printed next to it is its value. value = a + b * y_pt is fitted by least squares
over the ticks of the panel (the largest tick residual is printed).

Run:  python extract_figure_points.py
"""

import csv
import re
import sys
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1016--j.isci.2026.115164.pdf"
OUT = HERE / "iScience-2026-PMC13091467-10.1016--j.isci.2026.115164-pdac-culture-plotted-dots.csv"
AXES = HERE / "axes.csv"
BARS = HERE / "bars.csv"
PAGE = 12

# panel letter -> (what is plotted, per the Figure 8 caption)
PANELS = {
    "A": "COQ7 mRNA expression (normalized to control)",
    "B": "EPAS1 mRNA expression",
    "C": "RAC3 mRNA expression",
    "D": "FHIT mRNA expression (normalized to control)",
    "E": "IL17RD mRNA expression",
    "F": "B2M mRNA expression",
    "G": "invasion of cell number",
    "H": "cellROS (Relative Fluorescence Units)",
    "I": "mitoROS (Relative Fluorescence Units)",
    "J": "living cells (red: control, cyan: with oligomycin)",
    "K": "percentage of living cells (after oligomycin)",
}
# bars: 5 resected, 5 primary, 4 liver_meta cultures; three dots per bar (panels A-I)
GROUPS = [("resected", 15), ("primary", 15), ("liver_meta", 12)]
# culture of each bar, left to right (Methods, "PDAC-derived primary cell cultures")
CULTURES = ["PDAC020T", "PDAC021T", "PDAC025T", "PDAC056T", "PDAC079T",
            "PDAC003T", "PDAC014T", "PDAC036T", "PDAC052T", "PDAC054T",
            "PDAC013T", "PDAC031T", "PDAC073T", "PDAC089T"]


def page_items(page):
    """Dots (black polygons of A-I, Bezier circles of J and K) and axis paths, in drawing order."""
    dots, axes, bars, errs = [], [], [], []
    order = 0
    for d in page.get_drawings(extended=True):
        if d.get("type") in ("clip", "group"):
            continue
        order += 1
        r, ops = d["rect"], "".join(it[0] for it in d["items"])
        if (d["type"] == "f" and set(ops) == {"l"} and len(ops) == 96 and 3.1 < r.width < 3.4
                and abs(r.width - r.height) < 0.1):
            # centre = mean of the 96 polygon vertices (rounding noise of single corners averages out)
            vx = np.array([it[1].x for it in d["items"]])
            vy = np.array([it[1].y for it in d["items"]])
            dots.append({"order": order, "x": float(vx.mean()), "y": float(vy.mean()),
                         "kind": "bar-dot", "color": "black"})
        elif (d["type"] == "f" and ops == "cccc" and 3.7 < r.width < 4.2
              and abs(r.width - r.height) < 0.15):
            col = tuple(round(float(v)) for v in d["fill"])
            dots.append({"order": order, "x": (r.x0 + r.x1) / 2, "y": (r.y0 + r.y1) / 2,
                         "kind": "dot-plot", "color": {(1, 0, 0): "red", (0, 1, 1): "cyan"}.get(col, str(col))})
        elif d["type"] == "f" and ops == "l" * 12 and 3.8 < r.width < 4.2 and r.height > 0.3:
            bars.append({"x": (r.x0 + r.x1) / 2, "top": r.y0, "bottom": r.y1})   # black outline of a bar
        elif d["type"] == "s" and ops == "lllll" and 1.8 < r.width < 2.1:
            errs.append((round((r.x0 + r.x1) / 2, 2), round(r.y0, 2), round(r.y1, 2)))   # error bar
        elif (d["type"] == "f" and len(ops) >= 4 and all(i[0] == "re" for i in d["items"])
              and r.height > 25 and r.width < 6):
            ticks = [(i[1].y0 + i[1].y1) / 2 for i in d["items"] if i[1].height < 1 and i[1].width > 1.5]
            axes.append({"x0": r.x0, "y0": r.y0, "y1": r.y1, "ticks": sorted(ticks)})
    return dots, axes, bars, sorted(set(errs))


def label_axes(page, axes):
    """Number printed next to each tick, a, b of value = a + b * y_pt, and the panel letter."""
    words = page.get_text("words")
    for ax in axes:
        vals = []
        for y in ax["ticks"]:
            lab = [w[4] for w in words if abs((w[1] + w[3]) / 2 - y) < 3 and ax["x0"] - 30 < w[2] < ax["x0"] + 1
                   and re.fullmatch(r"\d+(\.\d+)?", w[4])]
            vals.append(float(lab[0]) if lab else np.nan)
        ok = ~np.isnan(vals)
        b, a = np.polyfit(np.array(ax["ticks"])[ok], np.array(vals)[ok], 1)
        ax["a"], ax["b"] = a, b
        ax["vals"] = vals
        ax["resid"] = float(np.abs(a + b * np.array(ax["ticks"])[ok] - np.array(vals)[ok]).max())
    # letters: rows from top to bottom, left to right (A B C H / D E F I / G J K)
    row = lambda ax: 0 if ax["y0"] < 220 else (1 if ax["y0"] < 335 else 2)
    letters = {0: ["A", "B", "C", "H"], 1: ["D", "E", "F", "I"], 2: ["G", "J", "K"]}
    for r in (0, 1, 2):
        row_axes = sorted([ax for ax in axes if row(ax) == r], key=lambda ax: ax["x0"])
        assert len(row_axes) == len(letters[r]), (r, len(row_axes))
        for ax, letter in zip(row_axes, letters[r]):
            ax["panel"] = letter


def main():
    if not PDF.exists():
        sys.exit(f"missing {PDF}: save the open-access article PDF there first")
    page = fitz.open(str(PDF))[PAGE - 1]
    dots, axes, bars, errs = page_items(page)
    label_axes(page, axes)
    axes.sort(key=lambda ax: ax["panel"])
    axes_rows = []
    for ax in axes:
        print(f"panel {ax['panel']}: {len(ax['ticks'])} ticks, value = {ax['a']:.5f} + {ax['b']:.6f} * y, "
              f"largest tick residual {ax['resid']:.5f}")
        for y, v in zip(ax["ticks"], ax["vals"]):
            axes_rows.append({"panel": ax["panel"], "tick_y_pt": f"{y:.3f}", "tick_label": f"{v:g}"})
    for d in dots:
        cand = [ax for ax in axes if ax["x0"] < d["x"] - 1 and ax["y0"] - 15 <= d["y"] <= ax["y1"] + 3]
        d["ax"] = max(cand, key=lambda ax: ax["x0"])
    out_rows = []
    for ax in axes:
        ds = sorted([d for d in dots if d["ax"] is ax], key=lambda d: d["order"])
        if ax["panel"] == "J":
            # two legend keys sit above the plot; the plot holds red (control) then cyan
            # (oligomycin) dots, each colour read in drawing order
            ds = [d for d in ds if not (abs(d["x"] - 305.24) < 0.05 and (abs(d["y"] - 364.15) < 0.1 or abs(d["y"] - 373.05) < 0.1))]
            ds = sorted(ds, key=lambda d: (d["color"] != "red", d["order"]))
        n_dots = len(ds)
        for i, d in enumerate(ds):
            grp, j = "", i
            if ax["panel"] in "ABCDEFGHI":
                start = 0
                for name, n in GROUPS:
                    if i < start + n:
                        grp, j = name, i - start
                        break
                    start += n
            elif ax["panel"] == "J":
                grp, j = "", i   # not split by group: some cyan dots lie hidden under others
            elif ax["panel"] == "K":
                grp, j = ("resected" if i < 5 else "primary" if i < 10 else "liver_meta"), i
            cult = ""
            if ax["panel"] in "ABCDEFGHI":
                cult = CULTURES[i // 3]   # three dots per bar, in drawing order
            elif ax["panel"] == "K":
                cult = CULTURES[i]
            out_rows.append({"panel": ax["panel"], "quantity": PANELS[ax["panel"]], "group": grp, "culture": cult,
                             "dot_in_group": j + 1, "panel_dot": i + 1, "draw_order": d["order"],
                             "color": d["color"], "x_pt": f"{d['x']:.4f}", "y_pt": f"{d['y']:.4f}",
                             "value": f"{ax['a'] + ax['b'] * d['y']:.5f}"})
        print(f"panel {ax['panel']}: {n_dots} dots")
    bar_rows = []
    for ax in axes:
        if ax["panel"] not in "ABCDEFGHI":
            continue
        bs = [b for b in bars if ax["x0"] < b["x"] and ax["y0"] - 5 <= b["top"] <= ax["y1"] + 1
              and ax["x0"] == max(a["x0"] for a in axes if a["x0"] < b["x"] and a["y0"] - 15 <= b["top"] <= a["y1"] + 3)]
        bs.sort(key=lambda b: b["x"])
        assert len(bs) == 14, (ax["panel"], len(bs))
        val = lambda y: ax["a"] + ax["b"] * y
        for k, b in enumerate(bs):
            e = [t for t in errs if abs(t[0] - b["x"]) < 1.5 and ax["y0"] - 5 <= t[1] <= ax["y1"] + 1]
            lo, hi = (e[0][1], e[0][2]) if len(e) == 1 else (float("nan"), float("nan"))
            bar_rows.append({"panel": ax["panel"], "culture": CULTURES[k], "bar_x_pt": f"{b['x']:.3f}",
                             "bar_top_pt": f"{b['top']:.3f}", "bar_value": f"{val(b['top']):.5f}",
                             "err_top_pt": f"{lo:.2f}", "err_bottom_pt": f"{hi:.2f}"})
    with open(BARS, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(bar_rows[0]))
        w.writeheader()
        w.writerows(bar_rows)
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0]))
        w.writeheader()
        w.writerows(out_rows)
    with open(AXES, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(axes_rows[0]))
        w.writeheader()
        w.writerows(axes_rows)
    print(f"{len(out_rows)} dots written to {OUT.name}")


if __name__ == "__main__":
    main()
