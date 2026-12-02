"""Methodology figure (A4, panel letters only) built from the analysis data.

A  dataset construction as a flow of PDB chains: main stream narrowing at each criterion, excluded chains branching off
   with their counts and reasons (band width proportional to the square root of the number of chains)
B  extraction of the compared region: deposited chain sequence, matched Rfam seed sequence, removed flanking residues
C  Rfam seed-alignment excerpt (SS_cons and two seed sequences) with the placement of RNA B by STAR3D
D  helix V of the case-study pair: Rfam and STAR3D matchings with FR3D base pairs
E  residue matchings of both alignments around helix V (dot plot)
F  geometric criterion: C1'-C1' distances to both partners in the superposition (real coordinates)
Output: outputs_realign/r6/figures/fig_methods_a4.{png,pdf}
"""
import collections
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import PathPatch, Rectangle  # noqa: E402
from matplotlib.path import Path  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r6c_method_variants as V  # noqa: E402

ROOT = V.ROOT
R = V.R
RF, ST, INK, MID, LIGHT = V.RF, V.ST, "#1a1a1a", "#6e6e6e", "#c8c8c8"
STREAM, CUT, BPC, MONO = "#2f4b7c", "#b9c3d3", "#7a5195", "Menlo"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "savefig.dpi": 600})


def label(fig, ax, s, dx=0.0, dy=0.0):
    bb = ax.get_position()
    fig.text(bb.x0 + dx, bb.y1 + dy, s, fontsize=11, fontweight="bold", va="top", ha="left")


# ------------------------------------------------------------------ A: flow of chains
def chain_flow():
    rows = V.rd(R("r2", "candidate_review.tsv"))
    cc = V.rd(os.path.join(ROOT, "methodology_site", "data", "step2_stages", "candidate_chains.tsv"))
    cand = {(c["pdb_id"], c["auth_chain"]) for c in cc}
    # criteria in the order of the methods (Step 2, 3, 4), as in r2b_select.py / r2d_funnel.py
    order = ["seed_row_not_assignable", "match_not_confirmed_in_structure", "structure_unusable",
             "documented_engineering", "seed_row_synthetic", "unknown_or_abasic_residue",
             "modified_nucleotide_in_region", "unobserved_residue_in_region", "species_unknown"]
    best = {}
    for r in rows:
        k = (r["pdb_id"], r["auth_chain"])
        rank = len(order) if not r["exclusion"] else order.index(r["exclusion"])
        best[k] = max(best.get(k, -1), rank)
    matched = set(best)
    reason = collections.Counter(("eligible" if v == len(order) else order[v]) for v in best.values())
    pairs = V.rd(R("r2", "pairs.tsv"))
    used = {tuple(p[f"{s}_pdb_chain"].split("_", 1)) for p in pairs for s in ("query", "target")}
    p4 = V.rd(R("r4", "pairs.tsv"))
    return dict(candidates=len(cand), matched=len(matched), reason=reason, used=len(used), pairs=len(pairs),
                aligned=sum(r["status"] == "ok" for r in p4), families_pairs=len({p["family"] for p in pairs}),
                families_aligned=len({r["family"] for r in p4 if r["status"] == "ok"}))


def band(ax, x0, x1, y0a, y0b, y1a, y1b, color, alpha=1.0):
    """Curved band from vertical segment (x0, y0a..y0b) to (x1, y1a..y1b)."""
    xm = (x0 + x1) / 2
    verts = [(x0, y0a), (xm, y0a), (xm, y1a), (x1, y1a), (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0a)]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(verts, codes), fc=color, ec="none", alpha=alpha))


def panel_A(ax):
    f = chain_flow()
    rz = f["reason"]
    no_match = f["candidates"] - f["matched"] + rz["seed_row_not_assignable"] + rz["match_not_confirmed_in_structure"] + rz["structure_unusable"]
    s1 = f["candidates"] - no_match
    not_wt = rz["documented_engineering"] + rz["seed_row_synthetic"] + rz["unknown_or_abasic_residue"]
    s2 = s1 - not_wt
    incompl = rz["modified_nucleotide_in_region"] + rz["unobserved_residue_in_region"] + rz["species_unknown"]
    s3 = s2 - incompl
    s4 = f["used"]
    stages = [("Candidate chains\nnamed by Rfam", f["candidates"]), ("Identical to an\nRfam seed sequence", s1), ("Wild-type RNA", s2),
              ("Complete, unmodified\nregion", s3), ("Representative of a\ncross-species pair", s4)]
    cuts = [(no_match, f"No identical, uniquely assignable\nseed sequence, or no coordinates ({rz['structure_unusable']})"),
            (not_wt, f"Engineered construct ({rz['documented_engineering']}) · abasic site ({rz['unknown_or_abasic_residue']})\nSynthetic seed sequence ({rz['seed_row_synthetic']})"),
            (incompl, f"Modified nucleotide ({rz['modified_nucleotide_in_region']}) · unobserved residue ({rz['unobserved_residue_in_region']})\nSpecies unresolved ({rz['species_unknown']})"),
            (s3 - s4, "No partner from another species, or a\nbetter-resolved structure of the same sequence")]
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    W = lambda n: 0.0021 * np.sqrt(n)  # noqa: E731
    xc, h = 0.40, 0.045
    ys = np.linspace(0.93, 0.21, len(stages))
    for k, (lab, n) in enumerate(stages):
        y, w = ys[k], max(W(n), 0.006)
        ax.add_patch(Rectangle((xc - w / 2, y - h / 2), w, h, fc=STREAM, ec="none"))
        ax.text(xc - 0.16, y, lab, ha="right", va="center", fontsize=6.6, color=INK, linespacing=1.12)
        ax.plot([xc - 0.15, xc - w / 2 - 0.006], [y, y], color=LIGHT, lw=0.5)
        ax.text(xc - w / 2 - 0.01, y + h / 2 + 0.004, f"{n:,}", ha="right", va="bottom", fontsize=7, fontweight="bold", color=STREAM)
        if k < len(stages) - 1:
            yn, wn = ys[k + 1], max(W(stages[k + 1][1]), 0.006)
            ax.add_patch(plt.Polygon([(xc - w / 2, y - h / 2), (xc + w / 2, y - h / 2), (xc + wn / 2, yn + h / 2), (xc - wn / 2, yn + h / 2)],
                                     closed=True, fc=STREAM, ec="none", alpha=0.25))
            cn, why = cuts[k]
            ym = (y + yn) / 2
            hc = max(0.0018 * np.sqrt(cn), 0.008)
            x0 = xc + (w + wn) / 4 + 0.01
            ax.add_patch(Rectangle((x0, ym - hc / 2), 0.58 - x0, hc, fc=CUT, ec="none"))
            ax.annotate("", xy=(0.6, ym), xytext=(0.575, ym), arrowprops=dict(arrowstyle="-|>", color=CUT, lw=1.2))
            ax.text(0.615, ym + 0.012, f"{cn:,} excluded", ha="left", va="bottom", fontsize=6.6, fontweight="bold", color="#45526b")
            ax.text(0.615, ym + 0.006, why, ha="left", va="top", fontsize=5.7, color=MID, linespacing=1.2)
    yp = 0.07
    ax.annotate("", xy=(xc, yp + 0.03), xytext=(xc, ys[-1] - h / 2 - 0.005), arrowprops=dict(arrowstyle="-|>", color=STREAM, lw=0.9))
    ax.text(xc - 0.16, yp, "Pairwise structural\nalignment (STAR3D)", ha="right", va="center", fontsize=6.6, linespacing=1.12)
    ax.text(xc - 0.03, yp, f"{f['pairs']} pairs ({f['families_pairs']} families) → {f['aligned']} aligned ({f['families_aligned']} families)",
            ha="left", va="center", fontsize=6.8, fontweight="bold", color=STREAM)
    ax.text(0.0, 0.0, "Units: PDB RNA chains. Bar widths scale with the square root of the count.", fontsize=5.4, color=MID, va="bottom")


# ------------------------------------------------------------------ B: compared region
def panel_B(ax, d):
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    cw, x0 = 0.0185, 0.2
    y = 0.86
    for key in ("A", "B"):
        s = d[key]
        seq, dep, lo = s["seq"], s["dep_seq"], s["lo"]
        pre, post = dep[:lo - 1], dep[lo - 1 + len(seq):]
        ax.text(0.0, y + 0.075, f"{s['pdb']} chain {s['chain']} ({s['species']}), {len(dep)} nt", fontsize=6.3, color=INK, style="italic")
        ax.text(0.0, y, "deposited", fontsize=5.8, color=MID, va="center")
        ax.text(0.0, y - 0.11, "seed sequence", fontsize=5.8, color=MID, va="center")
        xr = x0 + cw * 3
        for i, ch in enumerate(pre[-3:]):
            ax.text(xr - cw * (len(pre[-3:]) - i), y, ch, family=MONO, fontsize=6.6, color=LIGHT, va="center", ha="center")
        body = seq[:6] + "…" + seq[-6:]
        ax.add_patch(Rectangle((xr - cw / 2, y - 0.045), cw * len(body), 0.09, fc="#e6ecf5", ec="none"))
        for i, ch in enumerate(body):
            ax.text(xr + cw * i, y, ch, family=MONO, fontsize=6.6, color=INK, va="center", ha="center")
            ax.text(xr + cw * i, y - 0.11, ch, family=MONO, fontsize=6.6, color=STREAM, va="center", ha="center")
        for i, ch in enumerate(post[:3]):
            ax.text(xr + cw * (len(body) + i), y, ch, family=MONO, fontsize=6.6, color=LIGHT, va="center", ha="center")
        xe = xr + cw * (len(body) + 3.5)
        ax.text(xe, y, f"positions {lo}–{lo + len(seq) - 1}", fontsize=5.8, color=MID, va="center")
        ax.text(xe, y - 0.11, s["row"], fontsize=5.8, color=STREAM, va="center")
        y -= 0.42
    ax.text(0.0, 0.03, "Flanking residues (grey) are removed; coordinates of the\ncompared region are unchanged.", fontsize=5.6, color=MID, va="bottom")


def panel_geom(ax, d, res="84"):
    """Real C1' positions in the STAR3D superposition: one residue of A, its Rfam and its STAR3D partner in B."""
    ia = d["A"]["auth"].index(res)
    ra, sb = d["R"][ia], d["S"][ia]
    C1A, C1B = d["xyz"][("A", "C1'")], d["xyz"][("B", "C1'")]
    pa, pr, ps = C1A[res], C1B[d["B"]["auth"][ra]], C1B[d["B"]["auth"][sb]]
    nbA = [C1A[d["A"]["auth"][i]] for i in range(max(0, ia - 4), min(len(d["A"]["auth"]), ia + 5)) if d["A"]["auth"][i] in C1A]
    nbB = [C1B[d["B"]["auth"][i]] for i in range(max(0, min(ra, sb) - 4), min(len(d["B"]["auth"]), max(ra, sb) + 5)) if d["B"]["auth"][i] in C1B]
    allp = np.array(nbA + nbB)
    ctr = allp.mean(0)
    _, _, vt = np.linalg.svd(allp - ctr)
    P = lambda v: (v - ctr) @ vt[:2].T  # noqa: E731
    for pts, col, lab in ((nbA, "#2b2b2b", f"{d['A']['pdb']} {d['A']['chain']}"), (nbB, "#9a9a9a", f"{d['B']['pdb']} {d['B']['chain']}")):
        q = np.array([P(v) for v in pts])
        ax.plot(q[:, 0], q[:, 1], color=col, lw=1.0, marker="o", ms=2.4, label=f"{lab} (C1′ trace)")
    qa, qr, qs = P(pa), P(pr), P(ps)
    ax.plot([qa[0], qr[0]], [qa[1], qr[1]], color=RF, lw=1.4, ls=(0, (2, 1.2)))
    ax.plot([qa[0], qs[0]], [qa[1], qs[1]], color=ST, lw=1.8)
    ax.scatter(*qa, s=34, facecolor="white", edgecolor=INK, lw=1.2, zorder=6)
    ax.scatter(*qr, s=26, color=RF, zorder=6)
    ax.scatter(*qs, s=26, color=ST, zorder=7)
    dr, ds = np.linalg.norm(pa - pr), np.linalg.norm(pa - ps)
    ax.legend(loc="upper left", frameon=False, fontsize=5.8)
    ax.text(0.0, 0.02, f"Residue {res} of {d['A']['pdb']} {d['A']['chain']} (open circle):\n"
            f"Rfam partner {d['B']['auth'][ra]}  d = {dr:.1f} Å\nSTAR3D partner {d['B']['auth'][sb]}  d = {ds:.1f} Å",
            transform=ax.transAxes, fontsize=6.0, va="bottom")
    ax.set_aspect("equal")
    ax.axis("off")


def main():
    d = V.pair_data(("9j1m", "9n5t"))
    sq = {}
    import gzip
    cur = None
    for l in gzip.open(os.path.join(ROOT, "inputs", "pdb", "pdb_seqres.txt.gz"), "rt"):
        if l.startswith(">"):
            cur = l[1:].split()[0]
        elif cur:
            sq[cur] = l.strip()
            cur = None
    for k in ("A", "B"):
        d[k]["dep_seq"] = sq[f"{d[k]['pdb'].lower()}_{d[k]['chain']}"]
    fig = plt.figure(figsize=(7.2, 9.4))
    gs = fig.add_gridspec(3, 6, height_ratios=[1.5, 0.8, 0.95], hspace=0.24, wspace=0.5, left=0.05, right=0.99, top=0.985, bottom=0.075)
    a = fig.add_subplot(gs[0, :3]); panel_A(a)
    b = fig.add_subplot(gs[0, 3:]); b.axis("off")
    bb = b.get_position()
    b1 = fig.add_axes([bb.x0 + 0.01, bb.y0 + bb.height * 0.56, bb.width - 0.01, bb.height * 0.44]); panel_B(b1, d)
    b2 = fig.add_axes([bb.x0 + 0.01, bb.y0, bb.width - 0.01, bb.height * 0.5]); V.p_alignment_text(b2, d, 80, 95)
    c = fig.add_subplot(gs[1, :]); V.p_arcs(c, d, (76, 94), (78, 96))
    e = fig.add_subplot(gs[2, :3]); V.p_dotplot(e, d, zoom=None, legend=True); e.set_xlim(74, 98); e.set_ylim(76, 100); e.set_xticks(range(75, 99, 5)); e.set_yticks(range(80, 101, 5))
    g = fig.add_subplot(gs[2, 3:]); panel_geom(g, d)
    for ax, s_, dx in ((a, "a", -0.04), (b1, "b", -0.012), (b2, "c", -0.012), (c, "d", -0.04), (e, "e", -0.045), (g, "f", -0.01)):
        label(fig, ax, s_, dx=dx, dy=0.012)
    V.legend_strip(fig, 0.003)
    out = R("r6", "figures")
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"fig_methods_a4.{ext}"), facecolor="white")
    print("written fig_methods_a4")


if __name__ == "__main__":
    main()
