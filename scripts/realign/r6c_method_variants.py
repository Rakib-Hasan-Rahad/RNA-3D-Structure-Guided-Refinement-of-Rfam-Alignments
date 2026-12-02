"""Alternative methodology figures built from real data (alignment text, coordinates, matchings, counts).

  .venv/bin/python scripts/realign/r6c_method_variants.py <output_dir>

V1  evidence figure: data selection, real seed-alignment excerpt, alignment dot plot, 3D superposition, base pairs
V2  pipeline with real thumbnails at every step and the three evaluation read-outs
V3  alignment coverage: complete vs partial STAR3D alignment and coverage across all pairs
Panel letters only; every description belongs in the caption.
"""
import csv
import gzip
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = lambda *a: os.path.join(ROOT, "outputs_realign", *a)  # noqa: E731
OUT = sys.argv[1] if len(sys.argv) > 1 else R("r6", "figures", "variants")
RF, ST, INK, MID, LIGHT, FAINT, BPC = "#D55E00", "#0072B2", "#1a1a1a", "#6e6e6e", "#bdbdbd", "#ececec", "#7a5195"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.edgecolor": "#444444",
                     "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "savefig.dpi": 600,
                     "axes.spines.top": False, "axes.spines.right": False})
MONO = "Menlo"


def V_rd_staged():
    return list(csv.DictReader(open(R("r2", "staged.tsv")), delimiter="\t"))


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


# ------------------------------------------------------------------ data
def seed_rows(ids):
    out = {}
    with gzip.open(os.path.join(ROOT, "outputs", "01_inventory", "seed_rows.jsonl.gz"), "rt") as f:
        for line in f:
            r = json.loads(line)
            if r["seed_row_id"] in ids:
                out[r["seed_row_id"]] = r["original_gapped_sequence"]
    return out


def ss_cons(fam):
    with gzip.open(os.path.join(ROOT, "outputs", "01_inventory", "family_tracks.jsonl.gz"), "rt") as f:
        for line in f:
            r = json.loads(line)
            if r["family"] == fam:
                return r["gc"]["SS_cons"]


def pair_data(match):
    jobs = rd(R("r3", "jobs.tsv"))
    j = [x for x in jobs if all(m in x["pair_id"] for m in match)][0]
    el = {r["candidate_id"]: r for r in rd(R("r2", "eligible_intervals.tsv"))}
    st = {r["candidate_id"]: r for r in rd(R("r2", "staged.tsv"))}
    d = dict(pid=j["pair_id"], fam=j["family"])
    for s, cid in (("A", j["query_candidate"]), ("B", j["target_candidate"])):
        conv = rd(R("r2", "inputs_star3d", st[cid]["stem"] + ".conversion.tsv"))
        e = el[cid]
        d[s] = dict(cid=cid, pdb=e["pdb_id"], chain=e["auth_chain"], species=e["species_name"], row=e["seed_row_id"],
                    lo=int(e["seqres_interval"].split("-")[0]), seq="".join(c["comp_id"][:1] for c in conv),
                    auth=[c["auth_seq_num"] + c["auth_ins_code"] for c in conv])
        d[s]["idx"] = {a: i for i, a in enumerate(d[s]["auth"])}
    rows = seed_rows({d["A"]["row"], d["B"]["row"]})
    d["A"]["gapped"], d["B"]["gapped"] = rows[d["A"]["row"]], rows[d["B"]["row"]]
    d["ss"] = ss_cons(d["fam"])
    Rm, ia, ib, col = {}, 0, 0, {}
    for k, (x, y) in enumerate(zip(d["A"]["gapped"], d["B"]["gapped"])):
        if x.isalpha():
            col[("A", ia)] = k
        if y.isalpha():
            col[("B", ib)] = k
        if x.isalpha() and y.isalpha():
            Rm[ia] = ib
        ia += x.isalpha()
        ib += y.isalpha()
    d["R"], d["col"] = Rm, col
    aln = R("r3", "aln", d["pid"] + ".aln")
    S = {}
    if os.path.exists(aln):
        for l in open(aln):
            if "<->" in l and not l.startswith("#"):
                a, b = [x.split(":", 1)[1] for x in l.strip().split("<->")]
                S[d["A"]["idx"][a]] = d["B"]["idx"][b]
    d["S"] = S
    xyz, m = {}, 0
    if os.path.exists(aln + ".pdb"):
        for l in open(aln + ".pdb"):
            if l.startswith("MODEL"):
                m += 1
            elif l.startswith(("ATOM", "HETATM")) and l[12:16].strip() in ("C4'", "C1'"):
                side = "A" if m == 1 else "B"
                xyz.setdefault((side, l[12:16].strip()), {})[l[22:27].strip()] = np.array([float(l[i:i + 8]) for i in (30, 38, 46)])
    d["xyz"] = xyz
    return d


def letter(fig, ax, s, dx=-0.012, dy=0.004):
    bb = ax.get_position()
    fig.text(bb.x0 + dx, bb.y1 + dy, s, fontsize=10, fontweight="bold", va="bottom", ha="right")


# ------------------------------------------------------------------ panels
def p_selection(ax, compact=False):
    f = json.load(open(R("r2", "funnel_figure.json")))
    ex = f["excluded"]
    stages = [("Chains nominated by Rfam", f["candidates"]["chains"], f"{f['candidates']['families']} families · {f['candidates']['entries']:,} PDB entries", ""),
              ("Seed sequence found exactly", f["with_3d"]["chains"], f"{f['with_3d']['families']} families · {f['with_3d']['sequences']} sequences",
               f"not assignable to one seed sequence: {ex['seed_row_not_assignable']}"),
              ("Wild type", f["wild_type"]["chains"], f"{f['wild_type']['families']} families · {f['wild_type']['sequences']} sequences",
               f"engineered {ex['documented_engineering']} · synthetic seed {ex['seed_row_synthetic']}"),
              ("Complete, unmodified region", f["usable"]["chains"], f"{f['usable']['families']} families · {f['usable']['sequences']} sequences",
               f"modified {ex['modified_nucleotide_in_region']} · unobserved {ex['unobserved_residue_in_region']} · species {ex['species_unknown']}"),
              ("Chains in RNA pairs", len(V_rd_staged()), f"{f['pairs']['pairs']} pairs · {f['pairs']['families']} families", "different species and entries; best resolution"),
              ("Aligned by STAR3D", None, f"{f['aligned']['pairs']} pairs · {f['aligned']['families']} families", f"no similar stacks: {f['pairs']['pairs'] - f['aligned']['pairs']} pairs")]
    y = np.arange(len(stages))[::-1]
    for yy, (lab, n, right, cut) in zip(y, stages):
        if n:
            ax.barh(yy, np.log10(n), height=0.62, color="#4d4d4d" if yy == y[0] else "#8c8c8c", lw=0)
            ax.text(np.log10(n) + 0.05, yy, f"{n:,}", va="center", fontsize=6.8, color=INK, fontweight="bold")
        ax.text(-0.08, yy, lab, ha="right", va="center", fontsize=6.8, color=INK)
        ax.text(5.15 if compact else 4.75, yy, right, va="center", fontsize=6.6, color=INK)
        if cut and not compact:
            ax.text(4.75, yy - 0.36, cut, va="center", fontsize=5.6, color=MID, style="italic")
    ax.set_xlim(0, 8.2 if compact else 7.4)
    ax.set_ylim(-0.6, len(stages) - 0.4)
    ax.set_yticks([])
    ax.set_xticks([0, 1, 2, 3, 4], ["1", "10", "$10^2$", "$10^3$", "$10^4$"])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("PDB RNA chains (log scale)", fontsize=6.5)
    ax.xaxis.set_label_coords(0.29, -0.12)
    ax.spines["bottom"].set_bounds(0, 4.3)


def p_alignment_text(ax, d, a_from, a_to):
    """Real Stockholm excerpt: SS_cons, the two seed rows, and RNA B as placed by STAR3D under RNA A."""
    ax.axis("off")
    cols = sorted({d["col"][("A", i)] for i in range(a_from, a_to + 1)})
    c0, c1 = cols[0], cols[-1]
    span = range(c0, c1 + 1)
    ga, gb, ss = d["A"]["gapped"], d["B"]["gapped"], d["ss"]
    colA = {v: k[1] for k, v in d["col"].items() if k[0] == "A"}
    n = len(span)
    cw = 1.0 / (n + 15)
    x0 = 14 * cw
    labels = ["SS_cons", f"{d['A']['pdb']} {d['A']['chain']}  {d['A']['row']}", f"{d['B']['pdb']} {d['B']['chain']}  {d['B']['row']}",
              f"{d['B']['pdb']} {d['B']['chain']}  STAR3D"]
    ys = [0.86, 0.64, 0.42, 0.18]
    for lab, yy in zip(labels, ys):
        ax.text(x0 - cw, yy, lab, ha="right", va="center", fontsize=6.0, color=INK if "STAR3D" not in lab else ST,
                fontweight="bold" if "STAR3D" in lab else "normal")
    for k, c in enumerate(span):
        x = x0 + k * cw
        ax.text(x, ys[0], ss[c], ha="center", va="center", family=MONO, fontsize=6.2, color=MID)
        ax.text(x, ys[1], ga[c], ha="center", va="center", family=MONO, fontsize=6.6, color=INK)
        ia = colA.get(c)
        diff = ia is not None and d["R"].get(ia) != d["S"].get(ia)
        ax.text(x, ys[2], gb[c], ha="center", va="center", family=MONO, fontsize=6.6, color=RF if diff else INK, fontweight="bold" if diff else "normal")
        if ia is not None:
            sb = d["S"].get(ia)
            ch = d["B"]["seq"][sb] if sb is not None else "-"
            ax.text(x, ys[3], ch, ha="center", va="center", family=MONO, fontsize=6.6, color=ST if diff else INK, fontweight="bold" if diff else "normal")
            if diff:
                ax.add_patch(Rectangle((x - cw / 2, ys[3] - 0.1), cw, ys[1] - ys[3] + 0.2 - 0.0, fc="#fff3e6", ec="none", zorder=-1))
        if ia is not None and (ia + d["A"]["lo"]) % 10 == 0:
            ax.text(x, 1.0, str(ia + d["A"]["lo"]), ha="center", va="center", fontsize=5.4, color=MID)
    ax.set_xlim(0, 1)
    ax.set_ylim(0.05, 1.05)


def p_dotplot(ax, d, zoom=None, legend=True):
    R_, S_ = d["R"], d["S"]
    rx, ry = zip(*R_.items())
    ax.scatter(np.array(rx) + d["A"]["lo"], np.array(ry) + d["B"]["lo"], s=9, marker="s", facecolors="none", edgecolors=RF, lw=0.6, label="Rfam", zorder=2)
    if S_:
        sx, sy = zip(*S_.items())
        ax.scatter(np.array(sx) + d["A"]["lo"], np.array(sy) + d["B"]["lo"], s=3.5, color=ST, lw=0, label="STAR3D", zorder=3)
    ax.set_xlabel(f"{d['A']['pdb']} {d['A']['chain']} residue")
    ax.set_ylabel(f"{d['B']['pdb']} {d['B']['chain']} residue")
    ax.set_aspect("equal")
    lim = max(len(d["A"]["seq"]) + d["A"]["lo"], len(d["B"]["seq"]) + d["B"]["lo"]) + 2
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    if legend:
        ax.legend(frameon=False, loc="upper left", fontsize=6, handletextpad=0.2, markerscale=1.3)
    if zoom:
        (x1, x2), (y1, y2) = zoom
        ins = ax.inset_axes([0.58, 0.07, 0.4, 0.4])
        ins.scatter(np.array(rx) + d["A"]["lo"], np.array(ry) + d["B"]["lo"], s=16, marker="s", facecolors="none", edgecolors=RF, lw=0.7)
        if S_:
            ins.scatter(np.array(sx) + d["A"]["lo"], np.array(sy) + d["B"]["lo"], s=7, color=ST, lw=0)
        ins.set_xlim(x1, x2)
        ins.set_ylim(y1, y2)
        ins.tick_params(labelsize=5, length=1.5)
        ins.set_xticks(range(x1 + 1, x2, 3))
        ins.set_yticks(range(y1 + 1, y2, 3))
        for sp in ins.spines.values():
            sp.set_visible(True)
            sp.set_linewidth(0.5)
        ax.indicate_inset_zoom(ins, edgecolor=MID, lw=0.5)


def p_trace3d(ax, d, hi_a, hi_b):
    ax.axis("off")
    A = d["xyz"][("A", "C4'")]
    B = d["xyz"][("B", "C4'")]
    allp = np.array(list(A.values()) + list(B.values()))
    ctr = allp.mean(0)
    _, _, vt = np.linalg.svd(allp - ctr)
    P = lambda v: (v - ctr) @ vt.T  # noqa: E731
    segs = []
    for side, D, auth, col in (("A", A, d["A"]["auth"], "#2b2b2b"), ("B", B, d["B"]["auth"], "#9a9a9a")):
        pts = [(a, P(D[a])) for a in auth if a in D]
        hi = hi_a if side == "A" else hi_b
        for (a1, p1), (a2, p2) in zip(pts, pts[1:]):
            z = (p1[2] + p2[2]) / 2
            h = d[side]["idx"][a1] + d[side]["lo"] in hi and d[side]["idx"][a2] + d[side]["lo"] in hi
            segs.append((z, p1, p2, col, h, side))
    zs = np.array([s[0] for s in segs])
    zn = (zs - zs.min()) / (np.ptp(zs) or 1)
    for (z, p1, p2, col, h, side), w in sorted(zip(segs, zn), key=lambda t: t[0][0]):
        ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=col, lw=(2.6 if h else 1.1) * (0.55 + 0.6 * w), alpha=0.35 + 0.65 * w,
                solid_capstyle="round", zorder=2 + w)
    C1A, C1B = d["xyz"][("A", "C1'")], d["xyz"][("B", "C1'")]
    for ia in range(len(d["A"]["seq"])):
        if ia + d["A"]["lo"] not in hi_a:
            continue
        a = d["A"]["auth"][ia]
        for M, col, ls in ((d["R"], RF, (0, (2, 1.2))), (d["S"], ST, "-")):
            ib = M.get(ia)
            if ib is None or a not in C1A or d["B"]["auth"][ib] not in C1B:
                continue
            p1, p2 = P(C1A[a]), P(C1B[d["B"]["auth"][ib]])
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=col, lw=0.8, ls=ls, zorder=6)
    ax.set_aspect("equal")
    ax.legend(handles=[plt.Line2D([], [], color="#2b2b2b", lw=1.6, label=f"{d['A']['pdb']} {d['A']['chain']} (C4′ trace)"),
                       plt.Line2D([], [], color="#9a9a9a", lw=1.6, label=f"{d['B']['pdb']} {d['B']['chain']} (C4′ trace)"),
                       plt.Line2D([], [], color="#2b2b2b", lw=3.2, label="helix V (thick)")],
              loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=1, frameon=False, fontsize=5.8, handlelength=1.8)


def p_arcs(ax, d, a_rng, b_rng):
    bp = pd.read_csv(R("r4", "base_pairs.tsv.gz"), sep="\t", dtype=str)
    bp = bp[(bp.pair_id == d["pid"]) & (bp.annotator == "FR3D")]
    A = [d["A"]["auth"][i] for i in range(len(d["A"]["seq"])) if a_rng[0] <= i + d["A"]["lo"] <= a_rng[1]]
    B = [d["B"]["auth"][i] for i in range(len(d["B"]["seq"])) if b_rng[0] <= i + d["B"]["lo"] <= b_rng[1]]
    xa = {r: k for k, r in enumerate(A)}
    xb = {r: k for k, r in enumerate(B)}
    t = np.linspace(0, np.pi, 50)
    for _, r in bp.iterrows():
        x = xa if r.side == "A" else xb
        if r.i in x and r.j in x:
            i, k = sorted((x[r.i], x[r.j]))
            amp = 0.05 * (k - i)
            yy = (1.16 + amp * np.sin(t)) if r.side == "A" else (-0.16 - amp * np.sin(t))
            kept_s, kept_r = r.star3d_same_class == "yes", r.rfam_same_class == "yes"
            ax.plot(i + (k - i) * (1 - np.cos(t)) / 2, yy, color=BPC, lw=0.9 if (kept_s and kept_r) else 1.3, alpha=0.45 if (kept_s and kept_r) else 1)
    for ia in range(len(d["A"]["seq"])):
        a = d["A"]["auth"][ia]
        if a not in xa:
            continue
        for M, col, off in ((d["R"], RF, -0.07), (d["S"], ST, 0.07)):
            ib = M.get(ia)
            if ib is None or d["B"]["auth"][ib] not in xb:
                continue
            same = d["R"].get(ia) == d["S"].get(ia)
            ax.plot([xa[a] + (0 if same else off), xb[d["B"]["auth"][ib]] + (0 if same else off)], [0.87, 0.13],
                    color=LIGHT if same else col, lw=0.8 if same else 1.2, ls="-" if (same or col == ST) else (0, (2, 1.2)))
    for side, lst, x, y in (("A", A, xa, 1.0), ("B", B, xb, 0.0)):
        for r in lst:
            i = d[side]["idx"][r]
            ax.text(x[r], y, d[side]["seq"][i], ha="center", va="center", family=MONO, fontsize=7, fontweight="bold")
            if (i + d[side]["lo"]) % 5 == 0:
                ax.text(x[r], y + (0.13 if side == "A" else -0.13), str(i + d[side]["lo"]), ha="center", va="center", fontsize=5, color=MID)
    ax.text(-0.9, 1.0, f"{d['A']['pdb']} {d['A']['chain']}", ha="right", va="center", fontsize=6.3)
    ax.text(-0.9, 0.0, f"{d['B']['pdb']} {d['B']['chain']}", ha="right", va="center", fontsize=6.3)
    ax.set_xlim(-3.2, max(len(A), len(B)) + 0.5)
    ax.set_ylim(-0.95, 1.95)
    ax.axis("off")


def p_categories(ax):
    s = json.load(open(R("r4", "summary.json")))
    c = s["inconsistent_categories"]
    parts = [("consistent", s["consistent"], "#9e9e9e"), ("A residue differs", c["conflict_A"], "#f4a582"),
             ("B residue differs", c["conflict_B"], "#d6604d"), ("both differ", c["conflict_AB"], "#b2182b"),
             ("one method only", c["unmatched_other"], "#4d4d4d")]
    tot = sum(p[1] for p in parts)
    x = 0
    for lab, v, col in parts:
        ax.barh(0, v / tot, left=x, color=col, height=0.5, lw=0.4, ec="white")
        if v / tot > 0.06:
            ax.text(x + v / tot / 2, 0, f"{v:,}", ha="center", va="center", fontsize=6.2, color="white", fontweight="bold")
        x += v / tot
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.6, 0.9)
    ax.axis("off")
    xs = 0
    for lab, v, col in parts:
        ax.add_patch(Rectangle((xs, 0.47), 0.018, 0.13, fc=col, ec="none", transform=ax.transData))
        ax.text(xs + 0.025, 0.535, lab, va="center", fontsize=5.8)
        xs += 0.205
    ax.text(0, -0.48, f"{s['union']:,} distinct matchings in {s['pairs_aligned']} aligned pairs", fontsize=5.8, color=MID)


def p_bp_outcomes(ax):
    o = json.load(open(R("r4", "bp_outcomes_inconsistent.json")))
    b = pd.read_csv(R("r4", "base_pairs.tsv.gz"), sep="\t", dtype=str)
    b = b[b.status == "inconsistent"]
    rows = []
    for ann in ("FR3D", "MC-Annotate"):
        for t in ("canonical", "noncanonical"):
            x = b[(b.annotator == ann) & (b.type == t)]
            r_ = ((x.rfam_same_class == "yes") & (x.star3d_same_class == "no")).mean() * 100
            s_ = ((x.star3d_same_class == "yes") & (x.rfam_same_class == "no")).mean() * 100
            rows.append((f"{'FR3D' if ann == 'FR3D' else 'MC-Ann.'} {'can.' if t == 'canonical' else 'noncan.'}", r_, s_, len(x)))
    y = np.arange(len(rows))[::-1]
    for yy, (lab, r_, s_, n) in zip(y, rows):
        ax.barh(yy, -r_, color=RF, height=0.55)
        ax.barh(yy, s_, color=ST, height=0.55)
        ax.text(-r_ - 1, yy, f"{r_:.0f}", ha="right", va="center", fontsize=5.8)
        ax.text(s_ + 1, yy, f"{s_:.0f}", ha="left", va="center", fontsize=5.8)
    ax.set_yticks(y, [f"{r[0]}\n(n={r[3]:,})" for r in rows], fontsize=5.6)
    ax.axvline(0, color=INK, lw=0.6)
    ax.set_xlim(-45, 30)
    ax.set_xticks([-40, -20, 0, 20], ["40", "20", "0", "20"])
    ax.set_xlabel("% of base pairs kept only by Rfam | only by STAR3D", fontsize=6)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def p_geometry(ax):
    g = pd.read_csv(R("r4", "geometry.tsv.gz"), sep="\t")
    g = g[g.closer.isin(["Rfam", "STAR3D"])]
    dd = (g.c1_dist_rfam - g.c1_dist_star3d).clip(-12, 12)
    bins = np.arange(-12, 12.5, 0.5)
    ax.hist(dd[dd < 0], bins=bins, color=RF, lw=0)
    ax.hist(dd[dd >= 0], bins=bins, color=ST, lw=0)
    ax.axvline(0, color=INK, lw=0.6)
    ax.set_xlabel("d(Rfam partner) − d(STAR3D partner), Å", fontsize=6)
    ax.set_ylabel("Residues", fontsize=6)
    ax.text(-11.5, ax.get_ylim()[1] * 0.9, f"Rfam closer\n{(dd < 0).sum():,}", color=RF, fontsize=5.8, va="top")
    ax.text(10.5, ax.get_ylim()[1] * 0.9, f"STAR3D closer\n{(dd > 0).sum():,}", color=ST, fontsize=5.8, va="top", ha="right")


# ------------------------------------------------------------------ figures
def legend_strip(fig, y):
    h = [plt.Line2D([], [], color=RF, lw=1.2, ls=(0, (2, 1.2)), label="Rfam matching"), plt.Line2D([], [], color=ST, lw=1.2, label="STAR3D matching"),
         plt.Line2D([], [], color=LIGHT, lw=1.2, label="identical in both"), plt.Line2D([], [], color=BPC, lw=1.2, label="FR3D base pair")]
    fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, y), ncol=4, frameon=False, fontsize=6.3, handlelength=2.2)


def v1(d):
    fig = plt.figure(figsize=(7.2, 9.0))
    gs = fig.add_gridspec(4, 2, height_ratios=[1.05, 0.62, 1.55, 1.05], width_ratios=[1, 1.05], hspace=0.42, wspace=0.18,
                          left=0.07, right=0.985, top=0.975, bottom=0.05)
    a = fig.add_subplot(gs[0, :]); p_selection(a); a.set_position([0.25, a.get_position().y0, 0.73, a.get_position().height])
    b = fig.add_subplot(gs[1, :]); p_alignment_text(b, d, 76, 96)
    c = fig.add_subplot(gs[2, 0]); p_dotplot(c, d, zoom=((79, 96), (81, 98)))
    e = fig.add_subplot(gs[2, 1]); p_trace3d(e, d, set(range(78, 95)), set(range(80, 97)))
    f = fig.add_subplot(gs[3, :]); p_arcs(f, d, (76, 94), (78, 96))
    for ax, s in ((a, "a"), (b, "b"), (c, "c"), (e, "d"), (f, "e")):
        letter(fig, ax, s, dx=(-0.17 if s == "a" else -0.01))
    legend_strip(fig, 0.005)
    return fig


def v2(d):
    fig = plt.figure(figsize=(7.2, 7.4))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.25, 0.32, 1.0], hspace=0.62, wspace=0.62, left=0.07, right=0.985, top=0.965, bottom=0.07)
    a = fig.add_subplot(gs[0, :2]); p_selection(a, compact=True)
    pa = a.get_position(); a.set_position([0.25, pa.y0, 0.40, pa.height])
    b = fig.add_subplot(gs[0, 2]); p_trace3d(b, d, set(range(78, 95)), set(range(80, 97)))
    cat = fig.add_subplot(gs[1, :]); p_categories(cat)
    pc = cat.get_position(); cat.set_position([0.25, pc.y0, 0.72, pc.height])
    c = fig.add_subplot(gs[2, 0]); p_dotplot(c, d, zoom=((79, 96), (81, 98)), legend=True)
    e = fig.add_subplot(gs[2, 1]); p_bp_outcomes(e)
    g = fig.add_subplot(gs[2, 2]); p_geometry(g)
    for ax, s_, dx in ((a, "a", -0.19), (b, "b", 0.0), (cat, "c", -0.19), (c, "d", -0.035), (e, "e", -0.075), (g, "f", -0.04)):
        letter(fig, ax, s_, dx=dx)
    return fig


def v3():
    good = pair_data(("9j1m", "9n5t"))
    p = pd.read_csv(R("r4", "pairs.tsv"), sep="\t")
    p = p[p.status == "ok"].copy()
    p["cov"] = p.star3d_matchings / p.rfam_matchings
    poor_id = p[(p.family == "RF00162")].sort_values("cov").pair_id.iloc[0]
    parts = poor_id.split("__")
    bad = pair_data((parts[1], parts[3]))
    fig = plt.figure(figsize=(7.2, 2.75))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.15], wspace=0.45, left=0.06, right=0.985, top=0.9, bottom=0.2)
    a = fig.add_subplot(gs[0]); p_dotplot(a, good)
    b = fig.add_subplot(gs[1]); p_dotplot(b, bad, legend=False)
    c = fig.add_subplot(gs[2])
    c.hist(np.clip(p["cov"], 0, 1.2), bins=np.arange(0, 1.25, 0.05), color="#8c8c8c", lw=0)
    c.set_xlabel("STAR3D matchings / Rfam matchings", fontsize=6.3)
    c.set_ylabel("RNA pairs", fontsize=6.3)
    c.axvline(1, color=INK, lw=0.5, ls=(0, (2, 2)))
    for ax, s in ((a, "a"), (b, "b"), (c, "c")):
        letter(fig, ax, s, dx=-0.035)
    return fig


def main():
    os.makedirs(OUT, exist_ok=True)
    d = pair_data(("9j1m", "9n5t"))
    for name, fn in (("methods_v1_evidence", lambda: v1(d)), ("methods_v2_pipeline", lambda: v2(d)), ("methods_v3_alignment_coverage", v3)):
        fig = fn()
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(OUT, f"{name}.{ext}"), facecolor="white")
        plt.close(fig)
        print("written", name)


if __name__ == "__main__":
    main()
