"""Single full-width methodology figure (panel letters only; all descriptions belong in the caption).

A  data collection: process -> data, with counts
B  shared region: two structures, matched region kept, residues outside removed
C  matchings: consistent and every kind of inconsistent matching
D  base pairs at inconsistent matchings: every combination (kept by both / Rfam only / STAR3D only / neither)
E  geometric check: C1'-C1' distance to the Rfam and STAR3D partner after superposition
F  real example: 5S rRNA helix V (9J1M B vs 9N5T B), base pairs and both matchings
Output: outputs_realign/r6/figures/fig_methods.{png,pdf}
"""
import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = lambda *a: os.path.join(ROOT, "outputs_realign", *a)  # noqa: E731
RF, ST, BP, DATA, INK, GREY, LIGHT = "#F76707", "#1971C2", "#9C36B5", "#0CA678", "#212529", "#868E96", "#DEE2E6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "savefig.dpi": 400})


def letter(ax, s, x=-0.01, y=1.0):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=12, fontweight="bold", va="top", ha="left", color=INK)


def rbox(ax, x, y, w, h, fc, ec, lw=1.0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.012", fc=fc, ec=ec, lw=lw))


def panel_A(ax):
    f = json.load(open(R("r2", "funnel_figure.json")))
    n = lambda v: f"{v:,}"  # noqa: E731
    data = [f"Rfam 15.1 seed\n{n(f['rfam']['families'])} families\n{n(f['rfam']['seed_rows'])} seqs",
            f"{f['with_3d']['families']} families\n{f['with_3d']['sequences']} sequences\n{n(f['with_3d']['chains'])} chains",
            f"{f['wild_type']['families']} families\n{f['wild_type']['sequences']} sequences\n{n(f['wild_type']['chains'])} chains",
            f"{f['usable']['families']} families\n{f['usable']['sequences']} sequences\n{f['usable']['chains']} chains",
            f"{f['pairs']['pairs']} pairs\n{f['pairs']['families']} families",
            f"{f['aligned']['pairs']} aligned\npairs\n{f['aligned']['families']} families",
            "matchings\nbase pairs\nC1′ distances"]
    acts = [None, "Exact match of\na seed sequence\nin a PDB chain", "Keep wild type\n(no engineering,\nnatural seed)",
            "Keep complete,\nunmodified\nresidues", "Pair within family\n(other species,\nbest resolution)",
            "Align each pair\nwith STAR3D", "Compare with\nRfam (C–F)"]
    ax.axis("off")
    ax.set_xlim(0, 7)
    ax.set_ylim(0, 1)
    w = 0.86
    for i in range(7):
        x = i + 0.07
        rbox(ax, x, 0.04, w, 0.40, "#087F5B" if i == 0 else DATA, "none")
        ax.text(x + w / 2, 0.24, data[i], ha="center", va="center", fontsize=6.3, color="white", fontweight="bold", linespacing=1.15)
        if acts[i]:
            rbox(ax, x, 0.56, w, 0.40, "white", INK, 1.0)
            ax.text(x + w / 2, 0.76, acts[i], ha="center", va="center", fontsize=6.0, color=INK, linespacing=1.15)
            ax.annotate("", xy=(x + w / 2, 0.445), xytext=(x + w / 2, 0.56), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9))
            ax.annotate("", xy=(x + 0.02, 0.62), xytext=(x - 0.16, 0.42), arrowprops=dict(arrowstyle="-|>", color=GREY, lw=0.9))
    ax.text(0.5, 0.76, "process ↗\ndata ↓", ha="center", va="center", fontsize=6, color=GREY)


def panel_B(ax):
    ax.axis("off")
    ax.set_xlim(-0.2, 1.0)
    ax.set_ylim(0, 1)
    for name, y, s0, lo, hi, s1 in (("RNA A", 0.80, 0.02, 0.10, 0.86, 0.92), ("RNA B", 0.44, 0.00, 0.14, 0.80, 0.97)):
        ax.add_patch(plt.Rectangle((s0, y - 0.07), lo - s0, 0.14, fc="white", ec=GREY, hatch="////", lw=0.8))
        ax.add_patch(plt.Rectangle((hi, y - 0.07), s1 - hi, 0.14, fc="white", ec=GREY, hatch="////", lw=0.8))
        ax.add_patch(plt.Rectangle((lo, y - 0.07), hi - lo, 0.14, fc=DATA, ec="none"))
        ax.text((lo + hi) / 2, y, "= Rfam seed sequence", ha="center", va="center", color="white", fontsize=6.5, fontweight="bold")
        ax.text(-0.02, y, name, ha="right", va="center", fontsize=6.8, color=INK)
    for xa, xb in ((0.10, 0.14), (0.86, 0.80)):
        ax.plot([xa, xb], [0.73, 0.51], color=INK, lw=0.8, ls=(0, (2, 2)))
    ax.text(0.48, 0.62, "compared", ha="center", va="center", fontsize=6.3, color=INK)
    ax.add_patch(plt.Rectangle((0.02, 0.12), 0.05, 0.09, fc="white", ec=GREY, hatch="////", lw=0.8))
    ax.text(0.10, 0.165, "removed", va="center", fontsize=6.0, color=GREY)
    ax.add_patch(plt.Rectangle((0.50, 0.12), 0.05, 0.09, fc=DATA, ec="none"))
    ax.text(0.58, 0.165, "kept (coordinates unchanged)", va="center", fontsize=6.0, color=GREY)


def nodes(ax, xs, y, labels=None, filled=None):
    for i, x in enumerate(xs):
        ax.add_patch(Circle((x, y), 0.055, fc=(filled or {}).get(i, "white"), ec=INK, lw=0.8))


def panel_C(ax):
    s = json.load(open(R("r4", "summary.json")))
    c = s["inconsistent_categories"]
    cases = [("consistent", [((0, 0), "both")], s["consistent"]),
             ("A residue\ndiffers", [((1, 0), "r"), ((1, 1), "s")], c["conflict_A"]),
             ("B residue\ndiffers", [((0, 1), "r"), ((1, 1), "s")], c["conflict_B"]),
             ("both\ndiffer", [((0, 1), "r"), ((1, 0), "s")], c["conflict_AB"]),
             ("one method\nonly", [((0, 0), "r")], c["unmatched_other"])]
    ax.axis("off")
    ax.set_xlim(0, 5)
    ax.set_ylim(-0.55, 1.45)
    ax.set_aspect("equal")
    for k, (lab, links, cnt) in enumerate(cases):
        x0 = k + 0.25
        xs = [x0 + 0.15, x0 + 0.55]
        for (ia, ib), m in links:
            if m == "both":
                ax.plot([xs[ia] - 0.03, xs[ib] - 0.03], [0.95, 0.15], color=RF, lw=1.6)
                ax.plot([xs[ia] + 0.03, xs[ib] + 0.03], [0.95, 0.15], color=ST, lw=1.6)
            else:
                ax.plot([xs[ia], xs[ib]], [0.95, 0.15], color=RF if m == "r" else ST, lw=1.6)
        nodes(ax, xs, 1.0)
        nodes(ax, xs, 0.1)
        ax.text(x0 + 0.35, 1.28, lab, ha="center", va="center", fontsize=6.0, color=INK)
        ax.text(x0 + 0.35, -0.22, f"{cnt:,}", ha="center", va="center", fontsize=7.2, fontweight="bold", color=INK)
    ax.text(0.02, 1.0, "A", fontsize=6.5, color=GREY, va="center")
    ax.text(0.02, 0.1, "B", fontsize=6.5, color=GREY, va="center")
    ax.text(5.0, -0.48, "matchings, all pairs", ha="right", fontsize=6, color=GREY)


def panel_D(ax):
    o = json.load(open(R("r4", "bp_outcomes_inconsistent.json")))
    combos = [("kept by\nboth", "both", True, True), ("kept by\nRfam only", "rfam_only", True, False),
              ("kept by\nSTAR3D only", "star3d_only", False, True), ("kept by\nneither", "neither", False, False)]
    ax.axis("off")
    ax.set_xlim(-0.2, 4.7)
    ax.set_ylim(-0.75, 1.75)
    ax.set_aspect("equal")
    t = np.linspace(0, np.pi, 30)
    for k, (lab, key, rk, sk) in enumerate(combos):
        x0 = k + 0.2
        xa = [x0 + 0.1, x0 + 0.5]
        ax.plot(xa[0] + 0.2 * (1 - np.cos(t)), 1.05 + 0.22 * np.sin(t), color=BP, lw=1.4)
        for x in xa:
            ax.add_patch(Circle((x, 1.0), 0.05, fc="white", ec=INK, lw=0.8))
        # partner positions in B: Rfam -> left pair, STAR3D -> right pair
        xr, xs = [x0 + 0.0, x0 + 0.4], [x0 + 0.2, x0 + 0.6]
        for x in sorted(set(xr + xs)):
            ax.add_patch(Circle((x, 0.1), 0.05, fc="white", ec=INK, lw=0.8))
        for a, b in zip(xa, xr):
            ax.plot([a, b], [0.95, 0.15], color=RF, lw=1.2)
        for a, b in zip(xa, xs):
            ax.plot([a, b], [0.95, 0.15], color=ST, lw=1.2)
        tt = np.linspace(np.pi, 2 * np.pi, 30)
        if rk:
            ax.plot(xr[0] + 0.2 * (1 - np.cos(tt - np.pi)), 0.05 + 0.2 * np.sin(tt), color=BP, lw=1.4)
        if sk:
            ax.plot(xs[0] + 0.2 * (1 - np.cos(tt - np.pi)), 0.05 + 0.2 * np.sin(tt) - 0.05, color=BP, lw=1.4, ls=(0, (2, 1)) if rk else "-")
        ax.text(x0 + 0.3, 1.45, lab, ha="center", fontsize=6.0, color=INK)
        ax.text(x0 + 0.3, -0.45, f"{o['FR3D'][key]:,}\n{o['MC-Annotate'][key]:,}", ha="center", va="center", fontsize=6.2, fontweight="bold", color=INK)
    ax.text(-0.05, 1.0, "A", fontsize=6.5, color=GREY, va="center")
    ax.text(-0.05, 0.1, "B", fontsize=6.5, color=GREY, va="center")
    ax.text(4.05, -0.37, "FR3D", fontsize=5.6, color=GREY, va="center")
    ax.text(4.05, -0.55, "MC-Annotate", fontsize=5.6, color=GREY, va="center")


def panel_E(ax):
    ax.axis("off")
    ax.set_xlim(-0.15, 1.25)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    a, br, bs = (0.28, 0.55), (0.80, 0.82), (0.44, 0.30)
    ax.plot([a[0], br[0]], [a[1], br[1]], color=RF, lw=1.6)
    ax.plot([a[0], bs[0]], [a[1], bs[1]], color=ST, lw=1.6)
    ax.add_patch(Circle(a, 0.035, fc=INK, ec=INK))
    ax.add_patch(Circle(br, 0.035, fc="white", ec=INK, lw=0.9))
    ax.add_patch(Circle(bs, 0.035, fc="white", ec=INK, lw=0.9))
    ax.text(a[0] - 0.08, a[1], "C1′ of\nresidue in A", ha="right", va="center", fontsize=6.2)
    ax.text(br[0] + 0.07, br[1], "Rfam partner", ha="left", va="center", fontsize=6.2, color=RF)
    ax.text(bs[0] + 0.07, bs[1] - 0.02, "STAR3D partner", ha="left", va="center", fontsize=6.2, color=ST)
    ax.text(0.52, 0.77, "d$_{Rfam}$", fontsize=7, color=RF, ha="center")
    ax.text(0.27, 0.36, "d$_{STAR3D}$", fontsize=7, color=ST, ha="center")
    ax.text(0.55, 0.05, "superposed structures:\nthe closer partner is recorded", ha="center", fontsize=6.0, color=GREY)


def panel_F(ax):
    j = [x for x in csv.DictReader(open(R("r3", "jobs.tsv")), delimiter="\t") if "9j1m" in x["pair_id"] and "9n5t" in x["pair_id"]][0]
    pid = j["pair_id"]
    st = {r["candidate_id"]: r for r in csv.DictReader(open(R("r2", "staged.tsv")), delimiter="\t")}
    comp = {}
    for side, cid in (("A", j["query_candidate"]), ("B", j["target_candidate"])):
        for c in csv.DictReader(open(R("r2", "inputs_star3d", st[cid]["stem"] + ".conversion.tsv")), delimiter="\t"):
            comp[(side, c["auth_seq_num"])] = c["comp_id"]
    S = {(l.strip().split("<->")[0].split(":")[1], l.strip().split("<->")[1].split(":")[1])
         for l in open(R("r3", "aln", pid + ".aln")) if "<->" in l and not l.startswith("#")}
    m = pd.read_csv(R("r4", "inconsistent_matchings.tsv.gz"), sep="\t", dtype=str)
    m = m[m.pair_id == pid]
    Rm = (S - set(map(tuple, m[m.method_only == "STAR3D"][["a", "b"]].values))) | set(map(tuple, m[m.method_only == "Rfam"][["a", "b"]].values))
    bpt = pd.read_csv(R("r4", "base_pairs.tsv.gz"), sep="\t", dtype=str)
    bpt = bpt[(bpt.pair_id == pid) & (bpt.annotator == "FR3D")]
    geo = pd.read_csv(R("r4", "geometry.tsv.gz"), sep="\t", dtype=str)
    geo = {r.residue: r for r in geo[(geo.pair_id == pid) & (geo.side == "A")].itertuples()}
    A = [str(i) for i in range(78, 94)]
    B = [str(i) for i in range(80, 96)]
    xa = {r: k for k, r in enumerate(A)}
    xb = {r: k + 0.0 for k, r in enumerate(B)}
    ax.axis("off")
    ax.set_xlim(-2.4, len(A) + 3.2)
    ax.set_ylim(-0.95, 1.95)
    t = np.linspace(0, np.pi, 40)
    for _, r in bpt.iterrows():
        x = xa if r.side == "A" else xb
        if r.i in x and r.j in x:
            i, k = sorted((x[r.i], x[r.j]))
            amp = 0.045 * (k - i)
            yy = (1.18 + amp * np.sin(t)) if r.side == "A" else (-0.18 - amp * np.sin(t))
            ax.plot(i + (k - i) * (1 - np.cos(t)) / 2, yy, color=BP, lw=1.0)
    for (a, b) in Rm | S:
        if a in xa and b in xb:
            if (a, b) in Rm and (a, b) in S:
                ax.plot([xa[a], xb[b]], [0.86, 0.14], color=LIGHT, lw=1.3)
            else:
                col = RF if (a, b) in Rm else ST
                ax.plot([xa[a], xb[b]], [0.86, 0.14], color=col, lw=1.5)
    for side, lst, x, y in (("A", A, xa, 1.0), ("B", B, xb, 0.0)):
        for r in lst:
            ax.text(x[r], y, comp.get((side, r), "?"), ha="center", va="center", fontsize=7.2, fontweight="bold", color=INK)
            ax.text(x[r], y + (0.15 if side == "A" else -0.15), r, ha="center", va="center", fontsize=4.8, color=GREY)
    ax.text(-0.9, 1.0, "9J1M B", ha="right", va="center", fontsize=6.4, style="italic")
    ax.text(-0.9, 0.0, "9N5T B", ha="right", va="center", fontsize=6.4, style="italic")
    kept_r = int((bpt.status.eq("inconsistent") & bpt.rfam_same_class.eq("yes")).sum())
    kept_s = int((bpt.status.eq("inconsistent") & bpt.star3d_same_class.eq("yes")).sum())
    n_inc = int(bpt.status.eq("inconsistent").sum())
    closer_s = sum(1 for g in geo.values() if g.closer == "STAR3D")
    ax.text(len(A) + 0.4, 1.05, f"base pairs kept\n(FR3D, n={n_inc})", fontsize=6.2, va="center", color=INK)
    ax.text(len(A) + 0.4, 0.55, f"Rfam {kept_r}", fontsize=7, fontweight="bold", color=RF, va="center")
    ax.text(len(A) + 0.4, 0.25, f"STAR3D {kept_s}", fontsize=7, fontweight="bold", color=ST, va="center")
    ax.text(len(A) + 0.4, -0.25, f"closer partner:\nSTAR3D {closer_s}/{len(geo)}", fontsize=6.2, va="center", color=INK)


def main():
    fig = plt.figure(figsize=(7.2, 7.6))
    gs = fig.add_gridspec(4, 12, height_ratios=[1.1, 0.95, 1.05, 1.0], hspace=0.10, wspace=0.0,
                          left=0.03, right=0.995, top=0.99, bottom=0.045)
    axes = {"A": fig.add_subplot(gs[0, :]), "B": fig.add_subplot(gs[1, :5]), "C": fig.add_subplot(gs[1, 5:]),
            "D": fig.add_subplot(gs[2, :7]), "E": fig.add_subplot(gs[2, 7:]), "F": fig.add_subplot(gs[3, :])}
    panel_A(axes["A"]); panel_B(axes["B"]); panel_C(axes["C"]); panel_D(axes["D"]); panel_E(axes["E"]); panel_F(axes["F"])
    for k, ax in axes.items():
        bb = ax.get_position()
        fig.text(max(bb.x0 - 0.025, 0.003), bb.y1 - 0.002, k, fontsize=12, fontweight="bold", va="top", ha="left", color=INK)
    fig.legend(handles=[plt.Line2D([], [], color=RF, lw=2, label="Rfam matching"), plt.Line2D([], [], color=ST, lw=2, label="STAR3D matching"),
                        plt.Line2D([], [], color=LIGHT, lw=2, label="same in both"), plt.Line2D([], [], color=BP, lw=2, label="base pair")],
               loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=4, frameon=False, fontsize=6.6)
    out = R("r6", "figures")
    fig.savefig(os.path.join(out, "fig_methods.png"), facecolor="white")
    fig.savefig(os.path.join(out, "fig_methods.pdf"), facecolor="white")
    print("written", os.path.join(out, "fig_methods.png"))


if __name__ == "__main__":
    main()
