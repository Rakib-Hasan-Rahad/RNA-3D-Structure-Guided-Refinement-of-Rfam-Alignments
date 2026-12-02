"""Realign R6: paper figures (PNG 300 dpi + PDF) from the R2-R4 outputs.

Fig 1 data collection (data -> action -> data, with counts)   Fig 2 matched region and cropping (real example)
Fig 3 matchings: consistent and the inconsistent cases        Fig 4 disagreement by family
Fig 5 base pairs at consistent matchings (FR3D, MC-Annotate)  Fig 6 base pairs at inconsistent matchings
Fig 7 geometric check (C1'-C1' distance)                     Fig 8 case study (5S rRNA, M. tuberculosis vs M. smegmatis)
Fig 9 base pairs at disagreements: rate A (composition) and rate B (share of each type)
Disagreement = differing / (consistent + differing), differing = made by one method only (professor, 1 Dec 2026); base-pair
figures use the same basis (a residue aligned by one method only counts as matched differently).
Colours: Rfam #D55E00, STAR3D #0072B2 (Okabe-Ito), neutral greys. One style for every comparison panel.
"""
import collections
import csv
import gzip
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = lambda *a: os.path.join(ROOT, "outputs_realign", *a)  # noqa: E731
OUT = R("r6", "figures")
RF, ST, INK, MUTED, GRID = "#D55E00", "#0072B2", "#1f2328", "#6b7280", "#e5e7eb"
FAMNAME = {"RF00001": "5S rRNA", "RF00005": "tRNA", "RF00002": "5.8S rRNA", "RF00162": "SAM-I riboswitch",
           "RF00522": "PreQ1 riboswitch", "RF01852": "tRNA-Sec", "RF00029": "Group II intron", "RF00169": "SRP RNA (bacterial, small)",
           "RF00622": "CPEB3 ribozyme", "RF00023": "tmRNA"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlelocation": "left", "savefig.dpi": 300})


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(os.path.join(OUT, name + ".png"), bbox_inches="tight", facecolor="white")
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def box(ax, x, y, w, h, text, fc, ec, bold=False, size=8.2):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.012,rounding_size=0.02", fc=fc, ec=ec, lw=1))
    ax.text(x, y, text, ha="center", va="center", fontsize=size, color=INK, fontweight="bold" if bold else "normal", wrap=True)


def fig1():
    f = json.load(open(R("r2", "funnel_figure.json")))
    n = lambda v: f"{v:,}"  # noqa: E731
    data = [f"Rfam 15.1 seed alignments\n{n(f['rfam']['families'])} families · {n(f['rfam']['seed_rows'])} sequences",
            f"{f['with_3d']['families']} families · {f['with_3d']['sequences']} sequences\n{n(f['with_3d']['chains'])} chains · {n(f['with_3d']['entries'])} PDB entries",
            f"{f['wild_type']['families']} families · {f['wild_type']['sequences']} sequences\n{n(f['wild_type']['chains'])} chains",
            f"{f['usable']['families']} families · {f['usable']['sequences']} sequences\n{n(f['usable']['chains'])} chains",
            f"{f['pairs']['pairs']} RNA pairs\n{f['pairs']['families']} families",
            f"{f['aligned']['pairs']} aligned pairs\n{f['aligned']['families']} families"]
    acts = ["Identify Rfam sequences with 3D structures\n(seed sequence found exactly in a PDB RNA chain\nwith coordinates)",
            "Select wild-type RNAs\n(no documented engineering or abasic site;\nseed sequence not synthetic)",
            "Keep complete, unmodified regions\n(no modified or unobserved nucleotide; species known)",
            "Pair sequences within each family\n(different species and PDB entries; best resolution)",
            "Pairwise 3D alignment with STAR3D", "Analysis"]
    seq = []
    for k in range(6):
        seq.append(("data", data[k]))
        seq.append(("action", acts[k]))
    fig, ax = plt.subplots(figsize=(4.6, 7.6))
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.012, 1.012)
    ax.axis("off")
    ys = np.linspace(0.965, 0.035, len(seq))
    for k, ((kind, text), y) in enumerate(zip(seq, ys)):
        if kind == "data":
            box(ax, 0.5, y, 0.9, 0.056, text, "#e5e7eb", "#9ca3af", bold=True, size=7.6)
        else:
            box(ax, 0.5, y, 0.9, 0.056, text, "#ffffff", INK, size=7.2)
        if k < len(seq) - 1:
            ax.annotate("", xy=(0.5, ys[k + 1] + 0.029), xytext=(0.5, y - 0.029),
                        arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.9))
    save(fig, "fig1_data_collection")


def fig2():
    """Real example: the two chains of the case-study pair, their matched regions and the cropping."""
    el = {r["candidate_id"]: r for r in csv.DictReader(open(R("r2", "eligible_intervals.tsv")), delimiter="\t")}
    a, b = el["RF00001__9J1M_B__2-114"], el["RF00001__9N5T_B__3-116"]
    fig, ax = plt.subplots(figsize=(6.6, 2.3))
    ax.axis("off")
    ax.set_xlim(-0.30, 1.04)
    ax.set_ylim(0, 1)
    for y, r, name in ((0.72, a, "M. tuberculosis 5S rRNA\n9J1M chain B"), (0.32, b, "M. smegmatis 5S rRNA\n9N5T chain B")):
        L = int(r["deposited_length"])
        lo, hi = map(int, r["seqres_interval"].split("-"))
        sx = lambda p: 0.06 + 0.9 * (p - 1) / L  # noqa: E731
        ax.add_patch(FancyBboxPatch((sx(1), y - 0.05), sx(L + 1) - sx(1), 0.1, boxstyle="square,pad=0", fc="#ffffff", ec=MUTED, hatch="////", lw=0.8))
        ax.add_patch(FancyBboxPatch((sx(lo), y - 0.05), sx(hi + 1) - sx(lo), 0.1, boxstyle="square,pad=0", fc="#d1d5db", ec=INK, lw=0.8))
        ax.text(-0.29, y, name, va="center", fontsize=7.5, color=INK, style="italic")
        ax.text(sx(lo), y + 0.08, f"{lo}", fontsize=7, color=INK, ha="center")
        ax.text(sx(hi + 1), y + 0.08, f"{hi}", fontsize=7, color=INK, ha="center")
        ax.text(sx(L + 1) + 0.005, y, f"{L} nt", fontsize=7, color=MUTED, va="center")
        ax.text(sx((lo + hi) / 2), y, "matches its Rfam seed sequence exactly", fontsize=7, ha="center", va="center", color=INK)
    ax.text(0.06, 0.06, "Grey: compared region (coordinates kept unchanged).  Hatched: residues outside the region, removed before alignment.",
            fontsize=7, color=MUTED)
    save(fig, "fig2_matched_region")


def fig3():
    s = json.load(open(R("r4", "summary.json")))
    cat = s["inconsistent_categories"]
    cases = [("Consistent\n(in both alignments)", "", [(1, 1, "both")], s["consistent"]),
             ("Differing:\nshared residue in A", "", [(2, 1, "rfam"), (2, 2, "star3d")], cat.get("conflict_A", 0)),
             ("Differing:\nshared residue in B", "", [(1, 2, "rfam"), (2, 2, "star3d")], cat.get("conflict_B", 0)),
             ("Differing:\nshared in A and in B", "", [(1, 2, "rfam"), (2, 1, "star3d"), (1, 1, "x"), (2, 2, "x")], cat.get("conflict_AB", 0)),
             ("Differing:\nno shared residue", "", [(1, 1, "rfam")], cat.get("unmatched_other", 0))]
    fig, axs = plt.subplots(1, 5, figsize=(7.2, 1.9))
    for ax, (title, _, links, n) in zip(axs, cases):
        ax.axis("off")
        ax.set_xlim(0.3, 2.7)
        ax.set_ylim(-0.62, 1.6)
        ax.set_aspect("equal")
        for x in (1, 2):
            ax.add_patch(plt.Circle((x, 1), 0.17, fc="white", ec=INK, lw=0.8))
            ax.add_patch(plt.Circle((x, 0), 0.17, fc="white", ec=INK, lw=0.8))
        ax.text(0.45, 1, "A", va="center", fontsize=8, color=MUTED)
        ax.text(0.45, 0, "B", va="center", fontsize=8, color=MUTED)
        for xa, xb, m in links:
            if m == "x":
                continue
            if m == "both":
                ax.plot([xa - 0.05, xb - 0.05], [0.83, 0.17], color=RF, lw=1.6)
                ax.plot([xa + 0.05, xb + 0.05], [0.83, 0.17], color=ST, lw=1.6)
            else:
                ax.plot([xa, xb], [0.83, 0.17], color=RF if m == "rfam" else ST, lw=1.6, ls="-" if m == "rfam" else "-")
        ax.text(1.5, 1.32, title, ha="center", va="bottom", fontsize=7, color=INK)
        ax.text(1.5, -0.5, f"{n:,} matchings", ha="center", fontsize=7.5, color=INK, fontweight="bold")
    fig.legend(handles=[plt.Line2D([], [], color=RF, lw=2, label="Rfam"), plt.Line2D([], [], color=ST, lw=2, label="STAR3D")],
               loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.02))
    save(fig, "fig3_matching_cases")


def fig4():
    fm = pd.read_csv(R("r4", "family_metrics.tsv"), sep="\t").sort_values("disagreement_pct")
    mt = json.load(open(R("r4", "metrics.json")))
    fig, ax = plt.subplots(figsize=(5.4, 2.8))
    y = np.arange(len(fm))
    ax.barh(y, fm.disagreement_pct, color="#8c8c8c", height=0.6)
    tot = mt["all"]["disagreement_pct"]
    ax.axvline(tot, color=INK, lw=0.8, ls=(0, (3, 2)))
    ax.text(tot + 0.8, len(fm) - 0.45, f"all pairs {tot:.1f}%", fontsize=7, color=INK)
    ax.set_yticks(y, [f"{FAMNAME.get(f, f)} ({n} {'pair' if n == 1 else 'pairs'}; STAR3D coverage {100 * c:.0f}%)"
                      for f, n, c in zip(fm.family, fm.pairs, fm.star3d_coverage_median)])
    for yy, v in zip(y, fm.disagreement_pct):
        ax.text(v + 0.5, yy, f"{v:.1f}%", va="center", fontsize=6.8, color=INK)
    ax.set_xlabel("Disagreement = differing / (consistent + differing) correspondences (%)")
    ax.xaxis.grid(True, color=GRID)
    ax.set_axisbelow(True)
    save(fig, "fig4_disagreement_by_family")


def bp():
    """Base pairs evaluated on the same basis as disagreement (a residue aligned by one method only counts as matched
    differently; base pairs with a residue aligned by neither method are left out)."""
    b = pd.read_csv(R("r4", "base_pairs.tsv.gz"), sep="\t", dtype=str)
    b = b[b.residues_differing.notna()].copy()
    b["rd"] = b.residues_differing.astype(int)
    b["group"] = b.family.map(lambda f: "5S rRNA" if f == "RF00001" else "tRNA" if f == "RF00005" else "Other families")
    return b


TYPES = (("canonical", "Canonical (A-U, G-C, G-U)"), ("noncanonical", "Noncanonical"))


def fig5(b):
    """Consistent base pairs: conserved with the same bases, conserved with substituted bases, not conserved."""
    c = b[b.rd == 0]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 1.9), sharey=True)
    cols = [("#4b5563", "same class, same bases"), ("#9ca3af", "same class, substituted bases"), ("#e5e7eb", "class not conserved")]
    for ax, ann in zip(axs, ("FR3D", "MC-Annotate")):
        for yy, (t, lab) in zip((1, 0), TYPES):
            x = c[(c.annotator == ann) & (c.type == t)]
            same = x.rfam_same_class == "yes"
            sub = same & (x.letters != x.rfam_target_letters)
            parts = [100 * (same & ~sub).mean(), 100 * sub.mean(), 100 * (~same).mean()]
            left = 0
            for v, (col, _) in zip(parts, cols):
                ax.barh(yy, v, left=left, color=col, ec="white", lw=0.8, height=0.55)
                if v >= 7:
                    ax.text(left + v / 2, yy, f"{v:.0f}", ha="center", va="center", fontsize=7,
                            color="white" if col == "#4b5563" else INK)
                left += v
            ax.text(101.5, yy, f"n={len(x):,}", va="center", fontsize=6.8, color=MUTED)
        ax.set_yticks([1, 0], [lab for _, lab in TYPES])
        ax.set_xlim(0, 100)
        ax.set_xlabel("% of consistent base pairs")
        ax.set_title(ann)
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c0, label=l) for c0, l in cols], loc="lower center", ncol=3,
               frameon=False, bbox_to_anchor=(0.5, -0.3))
    fig.subplots_adjust(wspace=0.25)
    save(fig, "fig5_basepairs_consistent")


def diverging(ax, rows, title, xlab, n_in_label=False):
    y = np.arange(len(rows))[::-1]
    for yy, (lab, left, right, n) in zip(y, rows):
        ax.barh(yy, -left, color=RF, height=0.6)
        ax.barh(yy, right, color=ST, height=0.6)
        ax.text(-left - 1, yy, f"{left:.1f}", ha="right", va="center", fontsize=6.8, color=INK)
        ax.text(right + 1, yy, f"{right:.1f}", ha="left", va="center", fontsize=6.8, color=INK)
    ax.set_yticks(y, [f"{r[0]} (n={r[3]:,})" if n_in_label else r[0] for r in rows])
    ax.axvline(0, color=INK, lw=0.8)
    lim = max(max(r[1], r[2]) for r in rows) + (16 if n_in_label else 32)
    ax.set_xlim(-lim if n_in_label else -lim + 14, lim)
    if not n_in_label:
        for yy, r in zip(y, rows):
            ax.text(lim, yy, f"n={r[3]:,}", ha="right", va="center", fontsize=6.3, color=MUTED)
    ticks = [t for t in range(-60, 61, 20) if abs(t) < lim]
    ax.set_xticks(ticks, [str(abs(t)) for t in ticks])
    ax.set_title(title)
    ax.set_xlabel(xlab)
    ax.xaxis.grid(True, color=GRID)
    ax.set_axisbelow(True)


def fig6(b):
    i = b[b.rd > 0]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
    for ax, ann in zip(axs, ("FR3D", "MC-Annotate")):
        rows = []
        for grp in ("All families", "5S rRNA", "tRNA", "Other families"):
            for t in ("canonical", "noncanonical"):
                x = i[(i.annotator == ann) & (i.type == t) & ((i.group == grp) if grp != "All families" else True)]
                if not len(x):
                    continue
                left = 100 * ((x.rfam_same_class == "yes") & (x.star3d_same_class == "no")).mean()
                right = 100 * ((x.star3d_same_class == "yes") & (x.rfam_same_class == "no")).mean()
                rows.append((f"{grp}, {'canonical' if t == 'canonical' else 'noncanonical'}", left, right, len(x)))
        diverging(ax, rows, ann, "% of base pairs at a disagreement")
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=RF, label="kept only under the Rfam matching"),
                        plt.Rectangle((0, 0), 1, 1, color=ST, label="kept only under the STAR3D matching")],
               loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.13))
    fig.subplots_adjust(wspace=0.08)
    save(fig, "fig6_basepairs_inconsistent")


def fig9(b):
    """(a) Rate A: composition of base pairs at a disagreement. (b) Rate B: share of each base-pair type at a
    disagreement, split by the number of its residues matched differently (one or both)."""
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.1), gridspec_kw=dict(width_ratios=[1, 1.15], wspace=0.62))
    anns = ("FR3D", "MC-Annotate")
    ax = axs[0]
    for yy, ann in zip((1, 0), anns):
        at = b[(b.annotator == ann) & (b.rd > 0)]
        nc = 100 * (at.type == "noncanonical").mean()
        ax.barh(yy, 100 - nc, color="#6b7280", height=0.55, ec="white", lw=0.8)
        ax.barh(yy, nc, left=100 - nc, color="#d1d5db", height=0.55, ec="white", lw=0.8)
        ax.text((100 - nc) / 2, yy, f"{100 - nc:.1f}", ha="center", va="center", fontsize=7, color="white")
        ax.text(100 - nc / 2, yy, f"{nc:.1f}", ha="center", va="center", fontsize=7, color=INK)
        ax.text(101.5, yy, f"n={len(at):,}", va="center", fontsize=6.8, color=MUTED)
    ax.set_yticks([1, 0], anns)
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of base pairs at a disagreement")
    ax.set_title("a")
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color="#6b7280", label="canonical"),
                       plt.Rectangle((0, 0), 1, 1, color="#d1d5db", label="noncanonical")],
              loc="upper center", bbox_to_anchor=(0.5, -0.38), ncol=1, frameon=False, fontsize=7)
    ax = axs[1]
    labs, y = [], 3
    for ann in anns:
        for t, tl in TYPES:
            x = b[(b.annotator == ann) & (b.type == t)]
            one, two = 100 * (x.rd == 1).mean(), 100 * (x.rd == 2).mean()
            ax.barh(y, one, color="#9ca3af", height=0.6, ec="white", lw=0.8)
            ax.barh(y, two, left=one, color="#4b5563", height=0.6, ec="white", lw=0.8)
            ax.text(one + two + 0.4, y, f"{one + two:.1f}% (n={len(x):,})", va="center", fontsize=6.8, color=INK)
            labs.append((y, f"{ann}\n{t}"))
            y -= 1
    ax.set_yticks([p for p, _ in labs], [l for _, l in labs], fontsize=7)
    ax.set_xlim(0, 30)
    ax.set_xlabel("% of base pairs of the type")
    ax.set_title("b")
    ax.xaxis.grid(True, color=GRID)
    ax.set_axisbelow(True)
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color="#9ca3af", label="one residue matched differently"),
                       plt.Rectangle((0, 0), 1, 1, color="#4b5563", label="both residues matched differently")],
              loc="upper center", bbox_to_anchor=(0.45, -0.38), ncol=1, frameon=False, fontsize=7)
    save(fig, "fig9_basepairs_rates")


def fig7():
    g0 = pd.read_csv(R("r4", "geometry.tsv.gz"), sep="\t")
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.9), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.55))
    rows = []
    for col, lab in (("closer", "STAR3D superposition"), ("closer_consensus_frame", "Superposition on consistent matchings")):
        g = g0[g0[col].isin(["Rfam", "STAR3D"])]
        rows.append((f"All families, {lab}", 100 * (g[col] == "Rfam").mean(), 100 * (g[col] == "STAR3D").mean(), len(g)))
    g = g0[g0.closer.isin(["Rfam", "STAR3D"])]
    for fam, x in sorted(g.groupby("family"), key=lambda kv: -len(kv[1])):
        rows.append((FAMNAME.get(fam, fam), 100 * (x.closer == "Rfam").mean(), 100 * (x.closer == "STAR3D").mean(), len(x)))
    diverging(axs[0], rows, "a  Which partner is closer?", "% of residues: Rfam partner closer | STAR3D partner closer", n_in_label=True)
    d = (g.c1_dist_rfam - g.c1_dist_star3d).clip(-15, 15)
    axs[1].hist(d, bins=np.arange(-15, 15.5, 0.5), color="#9ca3af")
    axs[1].axvline(0, color=INK, lw=0.8)
    axs[1].set_title("b  Distance difference (STAR3D superposition)")
    axs[1].set_xlabel("C1'-C1' distance, Rfam partner − STAR3D partner (Å)\n(values beyond ±15 Å shown at ±15)")
    axs[1].set_ylabel("Residues")
    axs[1].yaxis.grid(True, color=GRID)
    axs[1].set_axisbelow(True)
    save(fig, "fig7_geometric_check")


def fig8():
    """Case study 9J1M B (M. tuberculosis) vs 9N5T B (M. smegmatis), 5S rRNA helix V."""
    j = [x for x in csv.DictReader(open(R("r3", "jobs.tsv")), delimiter="\t") if "9j1m" in x["pair_id"] and "9n5t" in x["pair_id"]][0]
    pid = j["pair_id"]
    st = {r["candidate_id"]: r for r in csv.DictReader(open(R("r2", "staged.tsv")), delimiter="\t")}
    comp = {}
    for side, cid in (("A", j["query_candidate"]), ("B", j["target_candidate"])):
        for c in csv.DictReader(open(R("r2", "inputs_star3d", st[cid]["stem"] + ".conversion.tsv")), delimiter="\t"):
            comp[(side, c["auth_seq_num"] + c["auth_ins_code"])] = c["comp_id"]
    S = {(l.strip().split("<->")[0].split(":")[1], l.strip().split("<->")[1].split(":")[1])
         for l in open(R("r3", "aln", pid + ".aln")) if "<->" in l and not l.startswith("#")}
    m = pd.read_csv(R("r4", "inconsistent_matchings.tsv.gz"), sep="\t", dtype=str)
    m = m[m.pair_id == pid]
    Rm = (S - set(map(tuple, m[m.method_only == "STAR3D"][["a", "b"]].values))) | set(map(tuple, m[m.method_only == "Rfam"][["a", "b"]].values))
    bpt = pd.read_csv(R("r4", "base_pairs.tsv.gz"), sep="\t", dtype=str)
    bpt = bpt[bpt.pair_id == pid]
    geo = pd.read_csv(R("r4", "geometry.tsv.gz"), sep="\t", dtype=str)
    geo = geo[(geo.pair_id == pid) & (geo.side == "A")]
    A = [str(i) for i in range(77, 95)]
    B = [str(i) for i in range(79, 97)]
    fig = plt.figure(figsize=(7.2, 5.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], hspace=0.45, wspace=0.35)
    ax = fig.add_subplot(gs[0, :])
    ax.axis("off")
    xa = {r: k for k, r in enumerate(A)}
    xb = {r: k for k, r in enumerate(B)}
    for side, lst, x, y in (("A", A, xa, 1.0), ("B", B, xb, 0.0)):
        for r in lst:
            ax.text(x[r], y, comp.get((side, r), "?"), ha="center", va="center", fontsize=8, fontweight="bold", color=INK)
            ax.text(x[r], y + (0.17 if side == "A" else -0.17), r, ha="center", va="center", fontsize=5.6, color=MUTED)
    fr = bpt[(bpt.annotator == "FR3D")]
    for _, r in fr.iterrows():
        x = xa if r.side == "A" else xb
        if r.i in x and r.j in x:
            i, k = sorted((x[r.i], x[r.j]))
            t = np.linspace(0, np.pi, 40)
            yy = (1.28 + 0.12 * (k - i) * np.sin(t)) if r.side == "A" else (-0.28 - 0.12 * (k - i) * np.sin(t))
            ax.plot(i + (k - i) * (1 - np.cos(t)) / 2, yy, color="#9ca3af", lw=0.8)
    for (a, b), col, off in [(x, RF, -0.06) for x in Rm] + [(x, ST, 0.06) for x in S]:
        if a in xa and b in xb:
            same = (a, b) in Rm and (a, b) in S
            ax.plot([xa[a] + off, xb[b] + off], [0.88, 0.12], color="#d1d5db" if same else col, lw=0.9 if same else 1.5)
    ax.set_xlim(-2.6, len(A))
    ax.text(-2.5, 1.0, "9J1M B", fontsize=7.5, va="center", color=INK, style="italic")
    ax.text(-2.5, 0.0, "9N5T B", fontsize=7.5, va="center", color=INK, style="italic")
    ax.set_title("a  Helix V: Rfam (orange) and STAR3D (blue) matchings; grey lines agree, grey arcs = FR3D base pairs", fontsize=8)
    ax2 = fig.add_subplot(gs[1, 0])
    g = geo.sort_values("residue", key=lambda s: s.astype(int))
    xx = np.arange(len(g))
    ax2.bar(xx - 0.2, g.c1_dist_rfam.astype(float), 0.4, color=RF, label="Rfam partner")
    ax2.bar(xx + 0.2, g.c1_dist_star3d.astype(float), 0.4, color=ST, label="STAR3D partner")
    ax2.set_xticks(xx, g.residue)
    ax2.set_xlabel("9J1M B residue")
    ax2.set_ylabel("C1'-C1' distance (Å)")
    ax2.set_title("b  Distance to each proposed partner", fontsize=8)
    ax2.legend(frameon=False, fontsize=7)
    ax2.yaxis.grid(True, color=GRID)
    ax2.set_axisbelow(True)
    ax3 = fig.add_subplot(gs[1, 1])
    inc = bpt[bpt.residues_differing.notna() & (bpt.status == "inconsistent")]
    labs, rv, sv = [], [], []
    for ann in ("FR3D", "MC-Annotate"):
        x = inc[inc.annotator == ann]
        labs.append(f"{ann}\n(n={len(x)})")
        rv.append(int((x.rfam_same_class == "yes").sum()))
        sv.append(int((x.star3d_same_class == "yes").sum()))
    yy = np.arange(len(labs))
    ax3.barh(yy + 0.18, rv, 0.36, color=RF, label="kept under Rfam")
    ax3.barh(yy - 0.18, sv, 0.36, color=ST, label="kept under STAR3D")
    for y0, v in zip(yy, rv):
        ax3.text(v + 0.15, y0 + 0.18, str(v), va="center", fontsize=7)
    for y0, v in zip(yy, sv):
        ax3.text(v + 0.15, y0 - 0.18, str(v), va="center", fontsize=7)
    ax3.set_yticks(yy, labs)
    ax3.set_xlabel("Base pairs kept with the same class")
    ax3.set_title("c  Base pairs at the disagreements", fontsize=8)
    ax3.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=2)
    ax3.set_xlim(0, max(sv + rv) + 2)
    ax3.xaxis.grid(True, color=GRID)
    ax3.set_axisbelow(True)
    save(fig, "fig8_case_study_5S")


if __name__ == "__main__":
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    fig1(); fig2(); fig3(); fig4()
    b = bp()
    fig5(b); fig6(b); fig7(); fig8(); fig9(b)
    print("figures:", sorted(os.listdir(OUT)))
