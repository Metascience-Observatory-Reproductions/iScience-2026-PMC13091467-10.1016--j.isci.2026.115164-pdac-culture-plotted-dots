"""Overlay the generated values on Figure 8 of the article PDF.

Left: the figure as published. Right: the same figure with
  - a red ring around every dot that replay.py reproduces (panels D, E, F),
  - a black + at the generated value (random.seed(7); random.uniform()), drawn at the dot's own x
    position and at the page y of the generated value,
  - a grey ring around every other dot read from the figure (panels A-C, G-K),
  - each reproduced group labelled with its stream positions and bounds.

Writes overlays/figure_8_overlay.png and overlays/figure_8_zoom_F.png. Needs PyMuPDF, NumPy and
matplotlib; run replay.py first (it writes compare.csv).
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from PIL import Image  # noqa: E402  (installed with matplotlib)
from matplotlib.lines import Line2D  # noqa: E402

import replay  # noqa: E402  (this repository's own script: the recipe constants)

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1016--j.isci.2026.115164.pdf"
DOTS = HERE / "iScience-2026-PMC13091467-10.1016--j.isci.2026.115164-pdac-culture-plotted-dots.csv"
OUT = HERE / "overlays"
PAGE = 12
ZOOM = 6          # render scale, pixels per pt
RED = "#d62728"


def render(page, clip):
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def main():
    OUT.mkdir(exist_ok=True)
    cmp_ = {(r["panel"], r["group"], r["dot_in_group"]): r for r in csv.DictReader(open(HERE / "compare.csv"))}
    pts = list(csv.DictReader(open(DOTS)))
    rep, other = [], []
    for r in pts:
        c = cmp_.get((r["panel"], r["group"], r["dot_in_group"]))
        x, y = float(r["x_pt"]), float(r["y_pt"])
        if c is not None and abs(float(c["diff_y_pt"])) <= replay.TOL_PT:
            rep.append({"x": x, "y": y, "yg": float(c["generated_y_pt"]), "panel": r["panel"], "group": r["group"],
                        "pos": int(c["stream_position"]), "d": abs(float(c["diff_y_pt"]))})
        else:
            other.append({"x": x, "y": y})
    doc = fitz.open(PDF)
    page = doc[PAGE - 1]
    clip = fitz.Rect(55, 98, 560, 458)
    img = render(page, clip)
    ext = [clip.x0, clip.x1, clip.y1, clip.y0]

    def frame(ax):
        ax.imshow(img, extent=ext, interpolation="lanczos")
        ax.set_xlim(clip.x0, clip.x1)
        ax.set_ylim(clip.y1, clip.y0)
        ax.axis("off")

    w_in = 12.0
    h_in = w_in * clip.height / clip.width + 1.0
    fig, axes = plt.subplots(1, 2, figsize=(2 * w_in, h_in), dpi=250)
    for ax in axes:
        frame(ax)
    axes[0].set_title("Figure 8 as published", fontsize=14)
    axes[1].set_title(f"Figure 8: {len(rep)} of {len(pts)} dots reproduced by Python random.seed(7); random.uniform()",
                      fontsize=14)
    ax = axes[1]
    ax.scatter([o["x"] for o in other], [o["y"] for o in other], s=40, facecolors="none", edgecolors="0.5", linewidths=0.7)
    ax.scatter([r["x"] for r in rep], [r["y"] for r in rep], s=46, facecolors="none", edgecolors=RED, linewidths=1.0)
    ax.scatter([r["x"] for r in rep], [r["yg"] for r in rep], s=22, marker="+", color="black", linewidths=0.9)
    for p, (gene, means) in replay.PANELS.items():
        for (g, n), m in zip(replay.GROUPS, means):
            sel = [r for r in rep if r["panel"] == p and r["group"] == g]
            lo, hi = 0.6 * m, 1.4 * m
            ax.annotate(f"draws {min(r['pos'] for r in sel)}-{max(r['pos'] for r in sel)}\nU({lo:.4g}, {hi:.4g})",
                        (np.mean([r["x"] for r in sel]), min(r["y"] for r in sel) - 6), ha="center", va="bottom", fontsize=5.5,
                        color=RED, bbox=dict(boxstyle="round,pad=0.12", fc="white", ec=RED, lw=0.4, alpha=0.9))
    handles = [Line2D([], [], ls="", marker="o", mfc="none", mec=RED, label="published dot, reproduced"),
               Line2D([], [], ls="", marker="+", color="black", label="generated value"),
               Line2D([], [], ls="", marker="o", mfc="none", mec="0.5", label="published dot, not reproduced")]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=11, frameon=False)
    fig.text(0.5, 0.045, f"largest |published - generated| in this figure: {max(r['d'] for r in rep):.3f} pt "
             f"(tolerance {replay.TOL_PT} pt)", ha="center", fontsize=10, color="0.3")
    fig.subplots_adjust(left=0.005, right=0.995, top=0.94, bottom=0.1, wspace=0.02)
    fig.savefig(OUT / "figure_8_overlay.png")
    plt.close(fig)
    # 256-colour palette keeps the PNG near 1 MB (the figure uses few colours)
    im = Image.open(OUT / "figure_8_overlay.png").convert("RGB").quantize(256, method=Image.Quantize.MEDIANCUT)
    im.save(OUT / "figure_8_overlay.png", optimize=True)

    # close-up of one group: panel F, resected (draws 84-98)
    sel = [r for r in rep if r["panel"] == "F" and r["group"] == "resected"]
    zc = fitz.Rect(min(r["x"] for r in sel) - 8, min(r["y"] for r in sel) - 8,
                   max(r["x"] for r in sel) + 8, max(r["y"] for r in sel) + 8)
    zimg = render(page, zc)
    fz, axz = plt.subplots(figsize=(6, 6 * zc.height / zc.width + 0.7), dpi=150)
    axz.imshow(zimg, extent=[zc.x0, zc.x1, zc.y1, zc.y0], interpolation="lanczos")
    axz.scatter([r["x"] for r in sel], [r["y"] for r in sel], s=520, facecolors="none", edgecolors=RED, linewidths=1.0)
    axz.scatter([r["x"] for r in sel], [r["yg"] for r in sel], s=90, marker="+", color="black", linewidths=1.0)
    axz.set_xlim(zc.x0, zc.x1)
    axz.set_ylim(zc.y1, zc.y0)
    axz.axis("off")
    axz.set_title("Figure 8F (B2M), resected cultures, 15 dots (close-up)\nred ring = published dot, "
                  "black + = random.uniform(3, 7), draws 84-98", fontsize=9)
    fz.tight_layout()
    fz.savefig(OUT / "figure_8_zoom_F.png")
    plt.close(fz)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
