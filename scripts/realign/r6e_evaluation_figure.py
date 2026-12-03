"""Realign R6e: figure of the systematic evaluation of the discrepancies (r4c_evaluation.py), for both parameter sets.
  (a, b) the two criteria on real residues of 9J1M B vs 9N5T B: spatial proximity of the two proposed partners of A84,
      and conservation of the C83-G88 base pair;
  (c) proximity verdict for residues with different partners: share won by STAR3D by superposition and residue
      representative (bias of STAR3D's own superposition);
  (d) verdicts of the residues with two different partners (recommended definition: closer partner, no margin);
      residues aligned by one method only are described, not judged;
  (e) agreement of the two criteria where both decide.
Output: outputs_realign/r6/figures/fig10_evaluation.(png|pdf) (default) and outputs_realign/min_stack_2/figures/ (stack 2)
"""
import collections
import csv
import gzip
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r4c_evaluation as EV  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
R = lambda *a: os.path.join(ROOT, "outputs_realign", *a)  # noqa: E731
RF, ST, INK, MUTED, GRID = "#D55E00", "#0072B2", "#1f2328", "#6b7280", "#e5e7eb"
RF3, ST3 = ("#8f3d00", "#D55E00", "#f2b48a"), ("#003f63", "#0072B2", "#8cc4ea")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlelocation": "left", "savefig.dpi": 300})
CASE = "RF00001__rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t_Bu_3_116"


def panel_a1(ax, rows):
    """Spatial proximity: residue a, its Rfam and STAR3D partners at their measured C1' distances."""
    ax.axis("off")
    ax.set_xlim(0, 10)
    ax.set_ylim(-1.2, 6)
    ax.set_title("a  Spatial proximity", loc="left")
    r = next(x for x in rows if x["pair_id"] == CASE and x["side"] == "A" and x["residue"] == "84")
    dR, dS = r["d_rfam_c1_unbiased"], r["d_star3d_c1_unbiased"]
    a, sc = (1.2, 3.6), 0.62
    b = (a[0] + dR * sc * 0.93, a[1] - dR * sc * 0.37)
    c = (a[0] + max(dS * sc, 0.32), a[1] + 0.05)
    ax.plot([a[0], b[0]], [a[1], b[1]], ls="--", color=RF, lw=1.6)
    ax.plot([a[0], c[0]], [a[1], c[1]], color=ST, lw=2)
    ax.scatter(*a, s=110, color="#0f9e96", zorder=3)
    ax.scatter(*b, s=110, color="#e0a800", zorder=3, edgecolor=RF, lw=1.6)
    ax.scatter(*c, s=110, color="#e0a800", zorder=3, edgecolor=ST, lw=1.6)
    ax.text(a[0], a[1] + 0.55, "A84", ha="center", fontsize=7.5, color="#0b7a74", fontweight="bold")
    ax.text(c[0] + 0.35, c[1] + 0.35, f"B{r['star3d_partner']}: STAR3D partner, {dS:.1f} Å", fontsize=7.2, color=ST)
    ax.text(b[0] + 0.3, b[1] - 0.15, f"B{r['rfam_partner']}: Rfam partner, {dR:.1f} Å", fontsize=7.2, color=RF, va="top")
    ax.text(0.1, -1.0, "C1′–C1′ distance after superposition on the correspondences both\nmethods share; the closer partner is supported (here STAR3D).",
            fontsize=6.8, color=MUTED)


def panel_a2(ax):
    """Base-pair conservation: the C83-G88 base pair of 9J1M B carried to 9N5T B by each alignment."""
    ax.axis("off")
    ax.set_xlim(0, 10)
    ax.set_ylim(-1.2, 6)
    ax.set_title("b  Base-pair conservation", loc="left")
    rowsy = [("9J1M B (A)", ("83", "88"), True, "#0b7a74", "#0f9e96", 4.9),
             ("9N5T B via Rfam", ("86", "91"), False, RF, "#e0a800", 3.2),
             ("9N5T B via STAR3D", ("85", "90"), True, ST, "#e0a800", 1.5)]
    for lab, (i, j), keep, tcol, dot, y in rowsy:
        ax.text(3.1, y, lab, ha="right", va="center", fontsize=7.2, color=tcol)
        if keep:
            ax.plot([3.8, 6.2], [y, y], color="#2b3a42", lw=2.4, zorder=2)
            ax.text(5.0, y + 0.22, "cWW", ha="center", fontsize=6.8, color="#2b3a42")
        ax.scatter([3.8, 6.2], [y, y], s=90, color=dot, zorder=3)
        ax.text(3.8, y - 0.55, i, ha="center", fontsize=7)
        ax.text(6.2, y - 0.55, j, ha="center", fontsize=7)
        if lab != "9J1M B (A)":
            ax.text(6.7, y, "kept" if keep else "not kept", va="center", fontsize=7.2, color=tcol, fontweight="bold")
    ax.text(0.1, -1.0, "A base pair is kept when the two matched residues form a base pair\nof the same Leontis–Westhof class (FR3D) in the other RNA.", fontsize=6.8, color=MUTED)


def panel_b(ax, ev):
    ax.set_title("c  Proximity verdicts: STAR3D share by superposition and residue representative", loc="left")
    frames = [("star3d", "STAR3D's own\nsuperposition"), ("consensus", "global fit on\nshared correspondences"), ("local", "local fit on shared\ncorrespondences (±10)"), ("unbiased", "recommended:\nlocal, else global")]
    reps = [("c1", "C1′", "#4d4d4d"), ("base", "base centroid", "#8c8c8c"), ("backbone", "backbone centroid (STAR3D's fit atoms)", "#c7c7c7")]
    w = 0.26
    for k, (t, lab, col) in enumerate(reps):
        vals = [ev["geometry_sensitivity"][f"{t}|{f}|0.0"]["star3d_share_of_decided"] for f, _ in frames]
        xs = [i + (k - 1) * w for i in range(len(frames))]
        ax.bar(xs, vals, w * 0.92, color=col, label=lab)
        for x, v in zip(xs, vals):
            ax.text(x, v + 1, f"{v:.0f}", ha="center", fontsize=6.3)
    ax.axhline(50, color=MUTED, lw=0.8, ls=":")
    ax.set_xticks(range(len(frames)))
    ax.set_xticklabels([l for _, l in frames], fontsize=7)
    ax.set_ylim(0, 112)
    ax.set_ylabel("STAR3D partner closer\n(% of decided residues)")
    ax.legend(frameon=False, fontsize=6.6, loc="upper right", ncol=3)
    ax.text(3.5, 51.5, "50%", fontsize=6.5, color=MUTED)


CATS = [("both_Rfam", "both criteria: Rfam", RF3[0]), ("geometry_only_Rfam", "proximity only: Rfam", RF3[1]),
        ("base_pairs_only_Rfam", "base pairs only: Rfam", RF3[2]), ("undecided", "undecided", "#d9d9d9"),
        ("conflict", "criteria conflict", "#7f7f7f"), ("base_pairs_only_STAR3D", "base pairs only: STAR3D", ST3[2]),
        ("geometry_only_STAR3D", "proximity only: STAR3D", ST3[1]), ("both_STAR3D", "both criteria: STAR3D", ST3[0])]


def panel_c(ax, ev):
    ax.set_title("d  Verdict (residues with two different partners)", loc="left")
    rec = ev["recommended"]["verdict_by_outcome"]
    rowsd = [("different\npartners", rec["different"])]
    om = ev["one_method_described"]
    ax.text(0.0, 0.2, f"Not judged (no alternative partner):\n{om['rfam_only']['residues']:,} residues aligned by Rfam only,\n"
            f"{om['star3d_only']['residues']:,} by STAR3D only", fontsize=6.6, color=MUTED, va="center", transform=ax.transAxes)
    for i, (lab, c) in enumerate(rowsd):
        tot = sum(c.values())
        left = 0
        for k, name, col in CATS:
            v = 100 * c.get(k, 0) / tot
            ax.barh(i, v, left=left, color=col, height=0.62, edgecolor="white", lw=0.6)
            if v >= 7:
                ax.text(left + v / 2, i, f"{v:.0f}", ha="center", va="center", fontsize=6.3, color="white" if col in (RF3[0], RF3[1], ST3[0], ST3[1], "#7f7f7f") else INK)
            left += v
        ax.text(100, i + 0.42, f"n = {tot:,}", ha="right", va="top", fontsize=6.6, color=MUTED)
    ax.set_yticks(range(len(rowsd)))
    ax.set_yticklabels([l for l, _ in rowsd], fontsize=7.2)
    ax.set_ylim(1.9, -0.6)                       # one bar at the top; the note below it
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of residues")
    hs = [plt.Rectangle((0, 0), 1, 1, color=col) for _, _, col in CATS]
    ax.legend(hs, [n for _, n, _ in CATS], ncol=2, fontsize=6.2, frameon=False, loc="upper center", bbox_to_anchor=(0.45, -0.2))


def panel_d(ax, rows):
    ax.set_title("e  Agreement of the two criteria", loc="left")
    M = collections.Counter()
    for r in rows:
        if r["outcome"] != "different":
            continue
        g, b = EV.rec_geo(r), EV.bp_verdict(r)
        if g in ("Rfam", "STAR3D") and b in ("Rfam", "STAR3D"):
            M[(g, b)] += 1
    labs = ["STAR3D", "Rfam"]
    tot = sum(M.values())
    for i, g in enumerate(labs):
        for j, b in enumerate(labs):
            v = M[(g, b)]
            col = (ST if g == "STAR3D" else RF) if g == b else "#bdbdbd"
            ax.add_patch(plt.Rectangle((j, 1 - i), 1, 1, color=col, alpha=0.18 + 0.6 * v / max(M.values())))
            ax.text(j + 0.5, 1.5 - i, f"{v:,}\n({100 * v / tot:.0f}%)", ha="center", va="center", fontsize=7.6, color=INK)
    ax.set_xlim(0, 2)
    ax.set_ylim(0, 2)
    ax.set_xticks([0.5, 1.5])
    ax.set_xticklabels([f"base pairs:\n{x}" for x in labs], fontsize=7)
    ax.set_yticks([1.5, 0.5])
    ax.set_yticklabels([f"proximity:\n{x}" for x in labs], fontsize=7)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    agree = M[("STAR3D", "STAR3D")] + M[("Rfam", "Rfam")]
    ax.text(1, -0.55, f"agree in {agree:,} of {tot:,} residues ({100 * agree / tot:.0f}%)", ha="center", fontsize=7, color=MUTED)


def main():
    for r4dir, out in ((R("r4"), R("r6", "figures")), (R("min_stack_2", "r4"), R("min_stack_2", "figures"))):
        ev = json.load(open(os.path.join(r4dir, "evaluation.json")))
        rows = list(csv.DictReader(gzip.open(os.path.join(r4dir, "evaluation_residues.tsv.gz"), "rt"), delimiter="\t"))
        for r in rows:
            for k, v in list(r.items()):
                if k.startswith("d_"):
                    r[k] = float(v) if v not in ("", "None") else None
                elif k.startswith("bp_") or k == "local_fit_n":
                    r[k] = int(v)
        fig = plt.figure(figsize=(7.6, 10.2))
        gs = fig.add_gridspec(3, 2, height_ratios=[0.8, 0.85, 1.15], width_ratios=[1.35, 1], hspace=0.55, wspace=0.42)
        panel_a1(fig.add_subplot(gs[0, 0]), rows)
        panel_a2(fig.add_subplot(gs[0, 1]))
        panel_b(fig.add_subplot(gs[1, :]), ev)
        panel_c(fig.add_subplot(gs[2, 0]), ev)
        panel_d(fig.add_subplot(gs[2, 1]), rows)
        os.makedirs(out, exist_ok=True)
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(out, f"fig10_evaluation.{ext}"), bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print("written", os.path.join(out, "fig10_evaluation.png"))


if __name__ == "__main__":
    main()
