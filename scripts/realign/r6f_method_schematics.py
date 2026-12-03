"""Realign R6f: three schematic method figures on one small generic example (not real data), in the colours of the
websites (Rfam orange, STAR3D blue, both grey, differing purple, RNA A teal, RNA B gold, base pairs dark slate).

  fig11_method_comparison   how the two alignments are compared: correspondences, consistent vs differing, disagreement
  fig12_method_proximity    evaluation 1: spatial proximity of the two proposed partners (superposition on the shared
                            correspondences, C1' distance, decision rule)
  fig13_method_basepairs    evaluation 2: base-pair conservation (base pairs of RNA A carried to RNA B by each alignment)

Example: RNA A = GGCAAAAGCU (hairpin, base pairs 2-9 and 3-8); RNA B = GGCAAAAAGCU (one more loop nucleotide, base
pairs 2-10 and 3-9). The Rfam seed rows place the gap after A9; STAR3D places it in the loop. Distances are illustrative.
Each figure is drawn on one canvas with equal axes, so every element has a fixed position.
Output: outputs_realign/r6/figures/fig11..13 (png, pdf)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Arc, Circle, FancyBboxPatch  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "outputs_realign", "r6", "figures")
RF, ST, BOTH, DIF = "#D55E00", "#0072B2", "#8d949a", "#9c3d8a"
TA, TB, BP, INK, MUT, OK, NO = "#0f9e96", "#e0a800", "#2b3a42", "#1f2328", "#6b7280", "#1a7f37", "#b42318"
plt.rcParams.update({"font.family": "DejaVu Sans", "savefig.dpi": 300})

A = "GGCAAAAGCU"
B = "GGCAAAAAGCU"
SEED_A = "GGCAAAAGC-U"
SEED_B = "GGCAAAAAGCU"
RFAM = [(i, i) for i in range(1, 10)] + [(10, 11)]
STAR = [(i, i) for i in range(1, 8)] + [(8, 9), (9, 10), (10, 11)]
BP_A = [(2, 9), (3, 8)]
BP_B = [(2, 10), (3, 9)]
R, STEP = 0.3, 0.78        # residue circle radius and spacing


def canvas(w, h):
    fig = plt.figure(figsize=(w * 0.38, h * 0.38))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, w)
    ax.set_ylim(0, h)
    ax.set_aspect("equal")
    ax.axis("off")
    return fig, ax


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), bbox_inches="tight", pad_inches=0.15, facecolor="white")
    plt.close(fig)


def heading(ax, x, y, letter, text, sub=None):
    ax.text(x, y, f"{letter}", fontsize=12, fontweight="bold", color=INK, va="baseline")
    ax.text(x + 0.7, y, text, fontsize=11, fontweight="bold", color=INK, va="baseline")
    if sub:
        ax.text(x + 0.7, y - 0.65, sub, fontsize=8.6, color=MUT, va="baseline")


def row(ax, seq, x0, y, col, label, numbers="below", highlight=(), num_off=0.55):
    xs = {}
    for i, ch in enumerate(seq, start=1):
        x = x0 + (i - 1) * STEP
        xs[i] = x
        ax.add_patch(Circle((x, y), R, fc=DIF if i in highlight else col, ec="white", lw=1.2, zorder=3))
        ax.text(x, y, ch, ha="center", va="center", fontsize=9, color="white", fontweight="bold", zorder=4)
        if numbers:
            ax.text(x, y + (num_off if numbers == "above" else -num_off), str(i), ha="center", va="center", fontsize=7, color=MUT)
    ax.text(x0 - 0.65, y, label, ha="right", va="center", fontsize=10, color=col, fontweight="bold")
    return xs


def link(ax, x1, y1, x2, y2, col, dashed=False, lw=2.2):
    ax.plot([x1, x2], [y1, y2], color=col, lw=lw, ls=(0, (3, 2)) if dashed else "-", zorder=2, solid_capstyle="round")


def card(ax, x, y, w, h, fc, ec=None, alpha=1.0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.35", fc=fc, ec=ec or "none", lw=1, alpha=alpha))


# ------------------------------------------------------------------ figure 11: comparison of the two alignments
def fig_comparison():
    fig, ax = canvas(33, 13)
    # (a) Rfam: seed-alignment columns
    heading(ax, 0.2, 12.2, "a", "Rfam alignment", "residues in the same seed column correspond")
    x0, d = 1.6, 0.72
    for k, (ca, cb) in enumerate(zip(SEED_A, SEED_B)):
        x = x0 + k * d
        if ca != "-" and cb != "-":
            card(ax, x - 0.3, 5.2, 0.6, 3.3, RF, alpha=0.13)
        for y, ch, col in ((7.7, ca, TA), (6.0, cb, TB)):
            ax.text(x, y, ch, ha="center", va="center", fontsize=12, family="DejaVu Sans Mono", fontweight="bold", color=col if ch != "-" else MUT)
    ax.text(x0 - 0.65, 7.7, "A", ha="right", va="center", fontsize=10, color=TA, fontweight="bold")
    ax.text(x0 - 0.65, 6.0, "B", ha="right", va="center", fontsize=10, color=TB, fontweight="bold")
    ax.text(x0 + 4 * d, 9.2, "seed alignment", ha="center", fontsize=8.6, color=MUT)
    ax.annotate("one column =\none correspondence", xy=(x0 + 7 * d, 5.15), xytext=(x0 + 3.2 * d, 3.2), ha="center", fontsize=8.4, color=RF,
                arrowprops=dict(arrowstyle="->", color=RF, lw=1))
    ax.text(x0 + 4 * d, 1.4, "STAR3D gives its correspondences\ndirectly: its residue mapping\nbetween the two 3D structures.",
            ha="center", fontsize=8.2, color=ST, va="center")

    # (b) both alignments as correspondences
    bx = 11.6
    heading(ax, bx - 0.6, 12.2, "b", "Correspondences of both alignments", "one line = one residue of A matched to one residue of B")
    ya, yb = 9.2, 4.4
    xa = row(ax, A, bx, ya, TA, "A", numbers="above", highlight=(8, 9))
    xb = row(ax, B, bx, yb, TB, "B", numbers="below", highlight=(8, 9, 10))
    for a, b in sorted(set(RFAM) & set(STAR)):
        link(ax, xa[a], ya - R, xb[b], yb + R, BOTH)
    for a, b in sorted(set(RFAM) - set(STAR)):
        link(ax, xa[a] - 0.07, ya - R, xb[b] - 0.07, yb + R, RF, dashed=True)
    for a, b in sorted(set(STAR) - set(RFAM)):
        link(ax, xa[a] + 0.07, ya - R, xb[b] + 0.07, yb + R, ST)
    for k, (col, lab, dashed) in enumerate(((BOTH, "made by both methods", False), (RF, "Rfam only", True), (ST, "STAR3D only", False))):
        y = 2.3 - k * 0.8
        link(ax, bx, y, bx + 0.9, y, col, dashed=dashed, lw=2.6)
        ax.text(bx + 1.2, y, lab, va="center", fontsize=8.8, color=INK)
    ax.add_patch(Circle((bx + 5.6, 2.3), R * 0.8, fc=DIF, ec="white"))
    ax.text(bx + 6.05, 2.3, "residue matched\ndifferently", va="center", fontsize=8.4, color=INK)

    # (c) agreement and disagreement
    cx = 23.3
    heading(ax, cx - 0.6, 12.2, "c", "Agreement score")
    nc, nd = len(set(RFAM) & set(STAR)), len(set(RFAM) ^ set(STAR))
    for k, (col, lab, sub, n) in enumerate(((BOTH, "Consistent", "made by both methods", nc), (DIF, "Differing", "made by one method only", nd))):
        y = 9.6 - k * 2.0
        card(ax, cx, y - 0.75, 9.4, 1.5, col, ec=col, alpha=0.15)
        ax.text(cx + 0.4, y + 0.2, lab, fontsize=10, fontweight="bold", color=INK, va="center")
        ax.text(cx + 0.4, y - 0.38, sub, fontsize=8.4, color=MUT, va="center")
        ax.text(cx + 9.0, y, str(n), fontsize=15, fontweight="bold", color=INK, ha="right", va="center")
    card(ax, cx, 3.6, 9.4, 2.5, "#f0f2ee")
    ax.text(cx + 4.7, 5.35, "Disagreement =", ha="center", fontsize=9.6, color=INK)
    ax.text(cx + 4.7, 4.35, "differing / (consistent + differing)", ha="center", fontsize=10, fontweight="bold", color=INK)
    ax.text(cx + 4.7, 2.55, f"= {nd} / ({nc} + {nd}) = {100 * nd / (nc + nd):.0f}%", ha="center", fontsize=13, fontweight="bold", color=DIF)
    ax.text(cx + 4.7, 1.1, "A residue matched differently gives two differing\ncorrespondences, one per method (here A8 and A9).",
            ha="center", fontsize=8, color=MUT, va="center")
    save(fig, "fig11_method_comparison")


# ------------------------------------------------------------------ figure 12: spatial proximity
def fig_proximity():
    fig, ax = canvas(33, 13)
    # (a) superposition on the shared correspondences
    heading(ax, 0.2, 12.2, "a", "Superpose the two structures", "fit only on correspondences both methods share")
    t = np.linspace(0, 1, 80)
    xs = 0.8 + 8.4 * t
    ya = 7.4 + 1.6 * np.sin(2.3 * np.pi * t)
    yb = ya - 0.45
    ax.plot(xs, ya, color=TA, lw=6, solid_capstyle="round", zorder=1)
    ax.plot(xs, yb, color=TB, lw=6, solid_capstyle="round", zorder=1)
    for k in (6, 17, 28, 50, 61, 72):
        ax.plot([xs[k], xs[k]], [ya[k], yb[k]], color=BOTH, lw=3, zorder=3)
        ax.scatter([xs[k], xs[k]], [ya[k], yb[k]], s=26, color=BOTH, zorder=4)
    ax.text(0.2, ya[0] + 0.5, "A", color=TA, fontsize=10, fontweight="bold")
    ax.text(0.2, yb[0] - 0.9, "B", color=TB, fontsize=10, fontweight="bold")
    ax.text(4.9, 3.6, "grey: correspondences both methods share.\nFitting only on these favours neither method\n"
                      "(STAR3D's own superposition is fitted on\nSTAR3D's correspondences and favours them).",
            ha="center", va="center", fontsize=8.2, color=MUT)

    # (b) distance to each proposed partner
    bx = 11.4
    heading(ax, bx - 0.6, 12.2, "b", "Measure the distance to each partner", "C1′–C1′ distance from residue A8 (illustrative values)")
    # two superposed strands, residues as beads: B has one extra loop residue, so A8 lies over B9 and B8 one step away
    ya_, yb_ = 8.3, 6.7
    xs_a = {k: bx + 0.6 + (k - 5) * 1.75 for k in range(5, 11)}           # A5..A10
    xs_b = {k: bx + 0.6 + (k - 6) * 1.75 + 0.18 for k in range(6, 12)}    # B6..B11, B9 under A8
    ax.plot([xs_a[5] - 0.6, xs_a[10] + 0.6], [ya_, ya_], color=TA, lw=5, solid_capstyle="round", zorder=1)
    ax.plot([xs_b[6] - 0.6, xs_b[11] + 0.6], [yb_, yb_], color=TB, lw=5, solid_capstyle="round", zorder=1)
    for k, x in xs_a.items():
        ax.add_patch(Circle((x, ya_), 0.3 if k != 8 else 0.36, fc=TA, ec="white", lw=1.5, zorder=5))
        ax.text(x, ya_ + 0.72, f"A{k}", ha="center", fontsize=8.6 if k != 8 else 9.6, color=TA, fontweight="bold" if k == 8 else "normal")
    for k, x in xs_b.items():
        edge = RF if k == 8 else ST if k == 9 else "white"
        ax.add_patch(Circle((x, yb_), 0.3 if k not in (8, 9) else 0.36, fc=TB, ec=edge, lw=2.4 if k in (8, 9) else 1.5, zorder=4))
        ax.text(x, yb_ - 0.78, f"B{k}", ha="center", fontsize=8.6 if k not in (8, 9) else 9.6, color=RF if k == 8 else ST if k == 9 else "#9a7b00",
                fontweight="bold" if k in (8, 9) else "normal")
    a8, b8, b9 = (xs_a[8], ya_), (xs_b[8], yb_), (xs_b[9], yb_)
    link(ax, a8[0] - 0.05, a8[1] - 0.36, b8[0] + 0.12, b8[1] + 0.33, RF, dashed=True, lw=2.6)
    link(ax, a8[0] + 0.1, a8[1] - 0.36, b9[0] + 0.0, b9[1] + 0.36, ST, lw=2.6)
    ax.text((a8[0] + b8[0]) / 2 - 0.35, (a8[1] + b8[1]) / 2, "6.8 Å", ha="right", va="center", fontsize=10.5, color=RF, fontweight="bold")
    ax.text(a8[0] + 0.45, (a8[1] + b9[1]) / 2, "0.6 Å", ha="left", va="center", fontsize=10.5, color=ST, fontweight="bold")
    ax.text(bx + 0.2, 4.55, "dashed: Rfam partner of A8 (B8)    solid: STAR3D partner of A8 (B9)", fontsize=8.2, color=MUT)
    ax.text(bx + 4.8, 3.2, "Aligned residues should occupy the same position\nin space: the closer partner is the better match.",
            ha="center", va="center", fontsize=8.8, color=INK)

    # (c) decision
    cx = 23.4
    heading(ax, cx - 0.6, 12.2, "c", "Decision")
    for k, (col, cond, res) in enumerate(((ST, "STAR3D partner closer", "supports STAR3D"),
                                          (RF, "Rfam partner closer", "supports Rfam"),
                                          (BOTH, "equal distances", "undecided"))):
        y = 9.8 - k * 2.1
        card(ax, cx, y - 0.8, 9.4, 1.6, col, ec=col, alpha=0.13)
        ax.text(cx + 0.4, y + 0.27, cond, fontsize=9, color=INK, va="center")
        ax.text(cx + 0.4, y - 0.35, "→ " + res, fontsize=9, color=col if col != BOTH else MUT, fontweight="bold", va="center")
    ax.text(cx + 4.7, 2.2, "Here: 0.6 Å vs 6.8 Å → supports STAR3D.\nA residue aligned by one method only has no\n"
                           "alternative partner: it is described, not judged.", ha="center", va="center", fontsize=8.2, color=MUT)
    save(fig, "fig12_method_proximity")


# ------------------------------------------------------------------ figure 13: base-pair conservation
def arcs(ax, xs, pairs, y, up):
    for i, j in pairs:
        x0, x1 = xs[i], xs[j]
        w = x1 - x0
        h = min(0.42 * w, 2.4)
        yc = y + R if up else y - R
        ax.add_patch(Arc(((x0 + x1) / 2, yc), w, 2 * h, theta1=0 if up else 180, theta2=180 if up else 360, color=BP, lw=2.4, zorder=1))


def bp_panel(ax, bx, mapping, col, dashed):
    ya, yb = 8.6, 4.6
    xa = row(ax, A, bx, ya, TA, "A", numbers="below", num_off=0.6)
    xb = row(ax, B, bx, yb, TB, "B", numbers="above", num_off=0.6)
    arcs(ax, xa, BP_A, ya, True)
    arcs(ax, xb, BP_B, yb, False)
    M = dict(mapping)
    bset = {tuple(sorted(p)) for p in BP_B}
    kept = 0
    for k, (i, j) in enumerate(BP_A):
        for r in (i, j):
            link(ax, xa[r], ya - R - 0.45, xb[M[r]], yb + R + 0.45, col, dashed=dashed)
        ok = tuple(sorted((M[i], M[j]))) in bset
        kept += ok
        y = 1.6 - k * 0.85
        ax.text(bx - 0.4, y, f"A{i}–A{j}  →  B{M[i]}–B{M[j]}", fontsize=9, color=INK, va="center")
        ax.text(bx + 4.0, y, "✓ kept" if ok else "✗ not kept", fontsize=9.2, color=OK if ok else NO, fontweight="bold", va="center")
        ax.text(bx + 7.1, y, f"(B{M[i]}–B{M[j]} {'pair' if ok else 'unpaired'})", fontsize=8.2, color=MUT, va="center")
    return kept


def fig_basepairs():
    fig, ax = canvas(34, 14.4)
    heading(ax, 0.2, 13.5, "a", "Carried over by the Rfam alignment", "arcs: base pairs annotated in each RNA (FR3D)")
    kR = bp_panel(ax, 1.4, RFAM, RF, True)
    heading(ax, 12.0, 13.5, "b", "Carried over by the STAR3D alignment", "the same base pairs, the other alignment")
    kS = bp_panel(ax, 13.2, STAR, ST, False)
    cx = 24.4
    heading(ax, cx - 0.6, 13.5, "c", "Rule")
    card(ax, cx, 7.2, 9.4, 4.9, "#f0f2ee")
    ax.text(cx + 0.45, 9.65, "A base pair of RNA A is kept by an\nalignment when the two residues it\n"
                              "is matched to in RNA B also form\na base pair of the same type\n(Leontis–Westhof class, e.g. cis\nWatson–Crick).",
            fontsize=9, color=INK, va="center", linespacing=1.45)
    card(ax, cx, 3.6, 9.4, 3.0, "white", ec="#dfe3df")
    ax.text(cx + 0.45, 5.85, "Base pairs kept", fontsize=9.6, fontweight="bold", color=INK, va="center")
    ax.text(cx + 0.45, 4.95, f"Rfam alignment:  {kR} of {len(BP_A)}", fontsize=9.6, color=RF, fontweight="bold", va="center")
    ax.text(cx + 0.45, 4.15, f"STAR3D alignment:  {kS} of {len(BP_A)}", fontsize=9.6, color=ST, fontweight="bold", va="center")
    ax.text(cx + 4.7, 1.8, "The alignment that keeps more of a residue's\nbase pairs is supported (here STAR3D):\n"
                           "a correct alignment preserves the structure.", ha="center", va="center", fontsize=8.4, color=MUT)
    save(fig, "fig13_method_basepairs")


if __name__ == "__main__":
    fig_comparison()
    fig_proximity()
    fig_basepairs()
    print("written: fig11_method_comparison, fig12_method_proximity, fig13_method_basepairs ->", OUT)
