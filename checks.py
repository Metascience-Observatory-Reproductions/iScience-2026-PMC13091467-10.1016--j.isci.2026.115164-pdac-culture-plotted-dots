"""Supporting observations for Figure 8 D, E, F (needs numpy and scipy; reads only the CSV files here).

Run:  python checks.py
"""

import csv
import random
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
DOTS = list(csv.DictReader(open(HERE / "iScience-2026-PMC13091467-10.1016--j.isci.2026.115164-pdac-culture-plotted-dots.csv", encoding="utf-8")))
BARS = list(csv.DictReader(open(HERE / "bars.csv", encoding="utf-8")))
AXES = list(csv.DictReader(open(HERE / "axes.csv", encoding="utf-8")))
CMP = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
TOL_PT = 0.1
GROUPS = [("resected", 15), ("primary", 15), ("liver_meta", 12)]
MEANS = {"D": [2.0, 1.0, 0.5], "E": [3.5, 2.45, 1.925], "F": [5.0, 1.25, 4.0]}
GENE = {"D": "FHIT", "E": "IL17RD", "F": "B2M"}
START = {"D": 0, "E": 42, "F": 84}
_r = random.Random(7)
STREAM = np.array([_r.random() for _ in range(20000)])

cal = {}
for p in "ABCDEFGHIJK":
    t = np.array([(float(r["tick_y_pt"]), float(r["tick_label"])) for r in AXES if r["panel"] == p])
    cal[p] = tuple(np.polyfit(t[:, 0], t[:, 1], 1)[::-1]) + (t,)     # a, b, ticks


def dots(panel, group=None):
    return [r for r in DOTS if r["panel"] == panel and (group is None or r["group"] == group)]


def val(rows):
    return np.array([float(r["value"]) for r in rows])


print("1. Dot positions against the generated values (pt on the page's y axis)")
for p in "DEF":
    rows = [r for r in CMP if r["panel"] == p]
    d = np.array([float(r["diff_y_pt"]) for r in rows])
    t = cal[p][2][:, 0]
    sp = np.diff(t)
    print(f"   panel {p} ({GENE[p]}): {len(d)} dots, published - generated: mean {d.mean():+.4f}, sd {d.std():.4f}, "
          f"largest {np.abs(d).max():.4f}; axis tick spacing varies by {sp.max() - sp.min():.4f} pt")

print("2. Unconstrained fit of each group, value = lo + (hi - lo) * u (axis units), and the group mean m")
for p in "DEF":
    for g, ((name, n), m) in enumerate(zip(GROUPS, MEANS[p])):
        i0 = START[p] + sum(k for _, k in GROUPS[:g])
        u = STREAM[i0:i0 + n]
        v = val(dots(p, name))
        lo, hi = np.linalg.lstsq(np.c_[1 - u, u], v, rcond=None)[0]
        b = cal[p][1]
        err = np.abs(np.c_[1 - u, u] @ [0.6 * m, 1.4 * m] - v).max() / abs(b)
        print(f"   {p} {name:10s} draws {i0:3d}-{i0 + n - 1:3d}: lo {lo:.4f}, hi {hi:.4f}, hi/lo {hi / lo:.3f} "
              f"(7/3 = {7 / 3:.3f}); m = {m}: [0.6 m, 1.4 m] = [{0.6 * m:.4g}, {1.4 * m:.4g}], largest miss {err:.3f} pt")

print("3. Other start positions and other seeds (same group sizes, tolerance 0.1 pt)")
for p in "DEF":
    for g, ((name, n), m) in enumerate(zip(GROUPS, MEANS[p])):
        v = val(dots(p, name))
        y = np.array([float(r["y_pt"]) for r in dots(p, name)])
        a, b = cal[p][0], cal[p][1]
        win = np.lib.stride_tricks.sliding_window_view(STREAM, n)
        gen = (0.6 * m + 0.8 * m * win - a) / b                   # page y of each candidate window
        hits = (np.abs(gen - y) <= TOL_PT).sum(axis=1)
        order = np.argsort(-hits)
        print(f"   {p} {name:10s}: start {order[0]} reproduces {hits[order[0]]} of {n} dots; best other start of the first "
              f"{len(STREAM)} draws: {max(h for k, h in zip(order, hits[order]) if k != order[0])}")
best = 0
for seed in range(5000):
    r = random.Random(seed)
    n_ok = 0
    for p in "DEF":
        a, b = cal[p][0], cal[p][1]
        for (name, n), m in zip(GROUPS, MEANS[p]):
            y = np.array([float(x["y_pt"]) for x in dots(p, name)])
            g = np.array([r.uniform(0.6 * m, 1.4 * m) for _ in range(n)])
            n_ok += int((np.abs((g - a) / b - y) <= TOL_PT).sum())
    best = max(best, n_ok) if seed != 7 else best
print(f"   seeds 0-4999 except 7, same program: at most {best} of 126 dots within the tolerance (seed 7: 126)")

print("4. Bars and error bars (panels A-I): bar = mean of its three dots, error bar half-length = SD")
for p in "ABCDEFGHI":
    dm, dsd = [], []
    for r in BARS:
        if r["panel"] != p:
            continue
        v = val([x for x in dots(p) if x["culture"] == r["culture"]])
        b = cal[p][1]
        dm.append((float(r["bar_value"]) - v.mean()) / abs(b))
        half = (float(r["err_bottom_pt"]) - float(r["err_top_pt"])) / 2
        dsd.append(half - v.std(ddof=1) / abs(b))
    print(f"   panel {p}: bar top - dot mean: mean {np.mean(dm):+.3f} pt, sd {np.std(dm):.3f}, largest {np.abs(dm).max():.3f}; "
          f"error half-length - SD: mean {np.mean(dsd):+.3f} pt, largest {np.abs(dsd).max():.3f} (14 bars)")

print("5. Stars of panels D-F against Kruskal-Wallis / Dunn tests (Bonferroni, 3 comparisons) on the plotted dots")
shown = {"D": ("*", "*", "*"), "E": ("ns", "*", "ns"), "F": ("*", "ns", "*")}    # resected-primary, resected-liver, primary-liver
agree = 0


def dunn(gs):
    allv = np.concatenate(gs)
    N = len(allv)
    rk = stats.rankdata(allv)
    idx = np.cumsum([0] + [len(g) for g in gs])
    R = [rk[idx[i]:idx[i + 1]].mean() for i in range(3)]
    ties = (lambda c: (c ** 3 - c).sum() / (12 * (N - 1)))(np.unique(allv, return_counts=True)[1])
    out = {}
    for i, j in ((0, 1), (0, 2), (1, 2)):
        se = np.sqrt((N * (N + 1) / 12 - ties) * (1 / len(gs[i]) + 1 / len(gs[j])))
        out[i, j] = min(1.0, 3 * 2 * stats.norm.sf(abs((R[i] - R[j]) / se)))
    return out


for p in "DEF":
    gs = [val(dots(p, g)) for g, _ in GROUPS]
    d = dunn(gs)
    calls = ["*" if d[k] < 0.05 else "ns" for k in ((0, 1), (0, 2), (1, 2))]
    agree += sum(a == b for a, b in zip(calls, shown[p]))
    print(f"   {p}: Kruskal-Wallis p = {stats.kruskal(*gs).pvalue:.1e}; adjusted Dunn p (resected-primary, resected-liver, "
          f"primary-liver) = {', '.join(f'{d[k]:.4f}' for k in ((0, 1), (0, 2), (1, 2)))}; figure shows {', '.join(shown[p])}")
print(f"   the figure's labels agree with the dot-based tests in {agree} of 9 comparisons "
      "(E, primary vs liver_meta: adjusted p = 0.0166, drawn as ns)")
print("   the same tests on the 14 culture means (5, 5, 4) mostly give ns, e.g. panel D resected-primary adjusted p = "
      f"{dunn([np.array([np.mean(val([x for x in dots('D') if x['culture'] == c])) for c in sorted({x['culture'] for x in dots('D', g)})]) for g, _ in GROUPS])[0, 1]:.2f}")

print("6. Caption of panel K: 'mean percentage reduction +/- SEM ... 60.9 +/- 8.4%, 84.9 +/- 2.8%, 81.4 +/- 5.0%'")
for g, cap in (("resected", "60.9 +/- 8.4"), ("primary", "84.9 +/- 2.8"), ("liver_meta", "81.4 +/- 5.0")):
    v = val(dots("K", g))
    print(f"   {g:10s}: {len(v)} dots, mean {v.mean():.1f}, SEM {v.std(ddof=1) / np.sqrt(len(v)):.1f} (caption {cap})")

print("7. Panels with no match to the seed-7 stream (A, B, C, G, H, I; J and K are not tested here, see screen/)")
for p in "ABCGHI":
    best_r = 0
    for name, n in GROUPS:
        y = np.array([float(r["y_pt"]) for r in dots(p, name)])
        win = np.lib.stride_tricks.sliding_window_view(STREAM, n)
        wc = win - win.mean(1, keepdims=True)
        yc = y - y.mean()
        rr = np.abs(wc @ yc) / np.sqrt((wc ** 2).sum(1) * (yc ** 2).sum())
        best_r = max(best_r, rr.max())
    print(f"   {p}: largest |r| between a group's dots and any window of the first {len(STREAM)} draws: {best_r:.3f} "
          "(reproduced groups: > 0.9999)")
