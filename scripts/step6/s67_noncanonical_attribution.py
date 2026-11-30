"""Step 6.7: how many Rfam-vs-STAR3D inconsistencies involve noncanonical base pairs.

  python scripts/step6/s67_noncanonical_attribution.py [<repo_root> <out_dir>] [--reps 2000] [--seed 20261125]

Question (from the PI): how many inconsistent alignment positions come from noncanonical base pairs?
Attribution is measured as association at three levels; a nucleotide in a noncanonical pair that is placed
differently is not proof that the pair caused the difference, so every level also gives a baseline.

1. Nucleotide level (RNA A, A->B, the same assessable set as the headline metric):
   pairing status of each nucleotide in its own structure, per annotator, hierarchical:
     noncanonical   in >= 1 noncanonical pair (split: noncanonical_only / noncanonical_and_canonical)
     GU_wobble      in a cWW G-U pair, no noncanonical pair
     canonical_WC   in cWW A-U/G-C pairs only
     unpaired       no annotated Leontis-Westhof pair
   per status: assessable n, inconsistent n (different partner + Rfam only + STAR3D only), rate, share of all
   inconsistencies, rate ratio vs canonical_WC and vs unpaired, and the excess over the canonical_WC rate. The same
   table is stratified by SS_cons context (paired / unpaired in the consensus structure).
2. Base-pair level: source base pairs of RNA A with both endpoints observed; inconsistent = at least one endpoint
   differs (disagreement); and on the common eligible set, pairs kept (same LW class) by exactly one method.
3. Region level: disagreement regions (step 4) with interaction evidence from both annotators (tiers from s63);
   a region is noncanonical-decided when the favoured method's net gain stays in the same direction after removing
   canonical and G-U pairs under both annotators, canonical-decided when it does not.
Uncertainty: 95% percentile intervals, RNA-pair and sequence-vertex bootstrap (as s63).
Outputs (<out_dir>/noncanonical_attribution/): nucleotide_level.tsv, nucleotide_level_by_context.tsv,
basepair_level.tsv, region_level.tsv, summary.json, fig_noncanonical_attribution.{pdf,png}
"""
import argparse
import collections
import csv
import gzip
import json
import os
import sys

import numpy as np

_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ap = argparse.ArgumentParser()
ap.add_argument("paths", nargs="*")
ap.add_argument("--reps", type=int, default=2000)
ap.add_argument("--seed", type=int, default=20261125)
a = ap.parse_args()
SRC = a.paths[0] if len(a.paths) > 0 else _REPO
AUD = a.paths[1] if len(a.paths) > 1 else os.path.join(_REPO, "outputs", "06_audit", "step2_r8")
OUT = os.path.join(AUD, "noncanonical_attribution")
os.makedirs(OUT, exist_ok=True)
C = "step2_r8"
C4 = os.path.join(SRC, "outputs", "04_comparison", C)
DIFF = ("different_partner", "rfam_only", "star3d_only")
STATUS = ("noncanonical", "GU_wobble", "canonical_WC", "unpaired")
ANN = ("FR3D", "MC-Annotate")
GROUPS = (("all", None), ("5S rRNA", {"RF00001"}), ("tRNA", {"RF00005"}), ("other families", "other"))


def tsv(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def in_group(fam, g):
    return g is None or (fam not in ("RF00001", "RF00005") if g == "other" else fam in g)


# ------------------------------------------------------------------ inputs
res = tsv(os.path.join(C4, "residue_comparisons.tsv.gz"))
jobs = {r["pair_id"]: r for r in tsv(os.path.join(SRC, "outputs", "03_star3d", C, "step3_jobs.tsv"))}
ix = [r for r in tsv(os.path.join(AUD, "interactions_long.tsv.gz")) if r["direction"] == "A->B"]
regs = tsv(os.path.join(AUD, "region_support_audit.tsv"))
members = collections.defaultdict(set)
for r in tsv(os.path.join(C4, "region_members.tsv.gz")):
    if r["side"] == "A":
        members[r["region_id"]].add(r["unit_id"])

# assessable RNA A nucleotides, exactly as the headline metric (scripts/verify.py)
bco = {(r["pair_id"], r["unit_id"]): r["coords"] == "yes" for r in res if r["side"] == "B"}
nuc = []
for r in res:
    if r["side"] != "A" or r["category"] == "neither":
        continue
    rp, sp = bco.get((r["pair_id"], r["rfam_partner"]), False), bco.get((r["pair_id"], r["star3d_partner"]), False)
    need = {"same_partner": rp, "different_partner": rp and sp, "rfam_only": rp, "star3d_only": sp}[r["category"]]
    if r["coords"] == "yes" and need:
        nuc.append(dict(pair_id=r["pair_id"], unit=r["unit_id"], family=r["pair_id"].split("__")[0], cat=r["category"],
                        ctx="SS_cons paired" if r["ss_context"] in ("paired", "pseudoknot_paired") else "SS_cons unpaired"))
assert len(nuc) == json.load(open(os.path.join(C4, "overall", "overall_metric.json")))["overall"]["denominator"]

# pairing status of every RNA A nucleotide in its own structure, per annotator
types = {ann: collections.defaultdict(set) for ann in ANN}
for r in ix:
    if r["type"] == "no_LW_class":
        continue
    for u in (r["u1"], r["u2"]):
        types[r["annotator"]][(r["pair_id"], u)].add(r["type"])


def status(ann, pid, u):
    t = types[ann].get((pid, u), set())
    if "noncanonical" in t:
        return "noncanonical"
    return "GU_wobble" if "GU_wobble" in t else "canonical_WC" if "canonical_WC" in t else "unpaired"


def nc_split(ann, pid, u):
    t = types[ann].get((pid, u), set())
    return "noncanonical_and_canonical" if t & {"canonical_WC", "GU_wobble"} else "noncanonical_only"


for n in nuc:
    for ann in ANN:
        n[ann] = status(ann, n["pair_id"], n["unit"])
        n[ann + "_split"] = nc_split(ann, n["pair_id"], n["unit"]) if n[ann] == "noncanonical" else ""

# ------------------------------------------------------------------ bootstrap weights (as s63)
pids = sorted({n["pair_id"] for n in nuc})
pidx = {p: i for i, p in enumerate(pids)}
seqs = sorted({jobs[p][k] for p in pids for k in ("a_seed_row", "b_seed_row")})
sidx = {s: i for i, s in enumerate(seqs)}
rng = np.random.default_rng(a.seed)
PW = np.stack([np.bincount(rng.integers(0, len(pids), len(pids)), minlength=len(pids)) for _ in range(a.reps)])
VM = np.stack([np.bincount(rng.integers(0, len(seqs), len(seqs)), minlength=len(seqs)) for _ in range(a.reps)])
VW = VM[:, [sidx[jobs[p]["a_seed_row"]] for p in pids]] * VM[:, [sidx[jobs[p]["b_seed_row"]] for p in pids]]
pc = lambda v: [round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4)]  # noqa: E731


def per_pair(rows, pred):
    v = np.zeros(len(pids))
    for r in rows:
        if pred(r):
            v[pidx[r["pair_id"]]] += 1
    return v


def ratio_ci(num, den):
    """num/den pooled over pairs; returns {pair_bootstrap: [lo, hi], sequence_bootstrap: [lo, hi]}."""
    out = {}
    for nm, W in (("pair_bootstrap", PW), ("sequence_bootstrap", VW)):
        d = W @ den
        ok = d > 0
        out[nm] = pc((W @ num)[ok] / d[ok])
    return out


def rr_ci(n1, d1, n0, d0):
    out = {}
    for nm, W in (("pair_bootstrap", PW), ("sequence_bootstrap", VW)):
        a1, b1, a0, b0 = W @ n1, W @ d1, W @ n0, W @ d0
        ok = (b1 > 0) & (b0 > 0) & (a0 > 0)
        out[nm] = pc((a1[ok] / b1[ok]) / (a0[ok] / b0[ok]))
    return out


# ------------------------------------------------------------------ 1. nucleotide level
nl, summary = [], dict(cohort=C, direction="A->B", bootstrap=dict(replicates=a.reps, seed=a.seed, level=0.95))
for gname, g in GROUPS:
    sel = [n for n in nuc if in_group(n["family"], g)]
    D = sum(n["cat"] in DIFF for n in sel)
    for ann in ANN:
        rate = {}
        for s in STATUS:
            ss = [n for n in sel if n[ann] == s]
            d = sum(n["cat"] in DIFF for n in ss)
            rate[s] = (d / len(ss)) if ss else None
        for s in STATUS:
            ss = [n for n in sel if n[ann] == s]
            d = sum(n["cat"] in DIFF for n in ss)
            row = dict(group=gname, annotator=ann, status=s, assessable=len(ss), inconsistent=d,
                       different_partner=sum(n["cat"] == "different_partner" for n in ss),
                       rfam_only=sum(n["cat"] == "rfam_only" for n in ss), star3d_only=sum(n["cat"] == "star3d_only" for n in ss),
                       rate=round(rate[s], 4) if rate[s] is not None else "",
                       share_of_inconsistencies=round(d / D, 4) if D else "",
                       share_of_assessable=round(len(ss) / len(sel), 4) if sel else "",
                       rate_ratio_vs_canonical=round(rate[s] / rate["canonical_WC"], 3) if rate[s] and rate["canonical_WC"] else "",
                       rate_ratio_vs_unpaired=round(rate[s] / rate["unpaired"], 3) if rate[s] and rate["unpaired"] else "",
                       excess_over_canonical_rate=round(d - len(ss) * rate["canonical_WC"], 1) if rate["canonical_WC"] is not None else "")
            if s == "noncanonical":
                for sp in ("noncanonical_only", "noncanonical_and_canonical"):
                    row[sp] = sum(n[ann + "_split"] == sp for n in ss)
                    row[sp + "_inconsistent"] = sum(n[ann + "_split"] == sp and n["cat"] in DIFF for n in ss)
            nl.append(row)
        if gname == "all":
            isd = lambda n: n["cat"] in DIFF  # noqa: E731
            nc = lambda n, ann=ann: n[ann] == "noncanonical"  # noqa: E731
            num_share = per_pair(sel, lambda n: isd(n) and nc(n)); den_share = per_pair(sel, isd)
            summary[f"{ann}_noncanonical_share_of_inconsistencies_ci95"] = ratio_ci(num_share, den_share)
            summary[f"{ann}_rate_ratio_noncanonical_vs_canonical_ci95"] = rr_ci(
                per_pair(sel, lambda n: isd(n) and nc(n)), per_pair(sel, nc),
                per_pair(sel, lambda n, ann=ann: isd(n) and n[ann] == "canonical_WC"), per_pair(sel, lambda n, ann=ann: n[ann] == "canonical_WC"))
            summary[f"{ann}_rate_ratio_noncanonical_vs_unpaired_ci95"] = rr_ci(
                per_pair(sel, lambda n: isd(n) and nc(n)), per_pair(sel, nc),
                per_pair(sel, lambda n, ann=ann: isd(n) and n[ann] == "unpaired"), per_pair(sel, lambda n, ann=ann: n[ann] == "unpaired"))

# stratified by SS_cons context
nlc = []
for ann in ANN:
    for gname, g in GROUPS:
        for ctx in ("SS_cons paired", "SS_cons unpaired"):
            sel = [n for n in nuc if in_group(n["family"], g) and n["ctx"] == ctx]
            for s in STATUS:
                ss = [n for n in sel if n[ann] == s]
                d = sum(n["cat"] in DIFF for n in ss)
                nlc.append(dict(annotator=ann, group=gname, context=ctx, status=s, assessable=len(ss), inconsistent=d,
                                rate=round(d / len(ss), 4) if ss else ""))

# ------------------------------------------------------------------ 2. base-pair level
bl = []
for ann in ANN:
    for gname, g in GROUPS:
        sel = [r for r in ix if r["annotator"] == ann and r["type"] != "no_LW_class" and in_group(r["family"], g)
               and r["rfam_state"] != "src_no_coords"]
        inc = [r for r in sel if r["disagreement"] == "yes"]
        el = [r for r in inc if r["rfam_state"] == "mapped" and r["star3d_state"] == "mapped"]
        for t in ("all", "canonical_WC", "GU_wobble", "noncanonical"):
            f = (lambda r: True) if t == "all" else (lambda r, t=t: r["type"] == t)
            s_ = [r for r in sel if f(r)]; i_ = [r for r in inc if f(r)]; e_ = [r for r in el if f(r)]
            ks = sum(r["star3d_class"] == "yes" and r["rfam_class"] != "yes" for r in e_)
            kr = sum(r["rfam_class"] == "yes" and r["star3d_class"] != "yes" for r in e_)
            kept_r = sum(r["rfam_class"] == "yes" for r in e_); kept_s = sum(r["star3d_class"] == "yes" for r in e_)
            per = collections.defaultdict(lambda: [0, 0])
            for r in e_:
                if r["star3d_class"] == "yes" and r["rfam_class"] != "yes":
                    per[r["pair_id"]][0] += 1
                elif r["rfam_class"] == "yes" and r["star3d_class"] != "yes":
                    per[r["pair_id"]][1] += 1
            bl.append(dict(annotator=ann, group=gname, type=t, source_pairs=len(s_), inconsistent_pairs=len(i_),
                           inconsistent_rate=round(len(i_) / len(s_), 4) if s_ else "",
                           share_of_inconsistent_pairs=round(len(i_) / len(inc), 4) if inc else "",
                           rna_pairs_aligned=len({r["pair_id"] for r in sel}),
                           rna_pairs_with_inconsistent=len({r["pair_id"] for r in i_}),
                           common_eligible=len(e_), rna_pairs_with_common_eligible=len({r["pair_id"] for r in e_}),
                           kept_rfam=kept_r, kept_star3d=kept_s,
                           kept_rfam_rate=round(kept_r / len(e_), 4) if e_ else "",
                           kept_star3d_rate=round(kept_s / len(e_), 4) if e_ else "",
                           kept_by_both=sum(r["rfam_class"] == "yes" and r["star3d_class"] == "yes" for r in e_),
                           kept_by_neither=sum(r["rfam_class"] != "yes" and r["star3d_class"] != "yes" for r in e_),
                           kept_only_by_star3d=ks, kept_only_by_rfam=kr, kept_by_exactly_one=ks + kr,
                           rna_pairs_with_differential=sum(1 for v in per.values() if v[0] + v[1] > 0),
                           rna_pairs_net_star3d=sum(1 for v in per.values() if v[0] > v[1]),
                           rna_pairs_net_rfam=sum(1 for v in per.values() if v[1] > v[0]),
                           rna_pairs_tied=sum(1 for v in per.values() if v[0] == v[1] and v[0] > 0)))
            if e_:
                Nn = per_pair(e_, lambda r: True)
                Sk = per_pair(e_, lambda r: r["star3d_class"] == "yes"); Rk = per_pair(e_, lambda r: r["rfam_class"] == "yes")
                for nm, W in (("pair_bootstrap", PW), ("sequence_bootstrap", VW)):
                    d_ = W @ Nn; ok = d_ > 0
                    bl[-1][f"ci95_diff_kept_{nm}"] = pc(((W @ Sk) - (W @ Rk))[ok] / d_[ok])
                bl[-1]["diff_kept_star3d_minus_rfam"] = round((kept_s - kept_r) / len(e_), 4)
for ann in ANN:
    rows_all = {r["type"]: r for r in bl if r["annotator"] == ann and r["group"] == "all"}
    tot = rows_all["all"]["kept_by_exactly_one"]
    summary[f"{ann}_pairs_kept_by_exactly_one_method"] = dict(
        total=tot, noncanonical=rows_all["noncanonical"]["kept_by_exactly_one"],
        noncanonical_share=round(rows_all["noncanonical"]["kept_by_exactly_one"] / tot, 4) if tot else None)

# ------------------------------------------------------------------ 3. region level
nc_units = {ann: {(r["pair_id"], u) for r in ix if r["annotator"] == ann and r["type"] == "noncanonical" for u in (r["u1"], r["u2"])}
            for ann in ANN}
rl = []
for gname, g in GROUPS:
    sel = [r for r in regs if in_group(r["family"], g)]
    cnt = collections.Counter()
    for r in sel:
        units = members[r["region_id"]]
        has_nc = {ann: any((r["pair_id"], u) in nc_units[ann] for u in units) for ann in ANN}
        cnt["regions"] += 1
        cnt["contain_nucleotide_in_noncanonical_pair_FR3D"] += has_nc["FR3D"]
        cnt["contain_nucleotide_in_noncanonical_pair_both_annotators"] += has_nc["FR3D"] and has_nc["MC-Annotate"]
        tier = r["interaction_tier"]
        if tier.endswith(("_strong", "_moderate")):
            side = "STAR3D" if tier.startswith("STAR3D") else "Rfam"
            cnt[f"favour_{side}"] += 1
            sgn = 1 if side == "STAR3D" else -1
            nc_net = [sgn * (int(r[f"{t}_gain_star3d_noncanonical"]) - int(r[f"{t}_gain_rfam_noncanonical"])) for t in ("mca", "fr3d")]
            dec = "noncanonical_decided" if all(x > 0 for x in nc_net) else "canonical_decided" if all(x <= 0 for x in nc_net) else "mixed"
            cnt[f"favour_{side}_{dec}"] += 1
            if tier.endswith("_strong"):
                cnt[f"strong_{side}"] += 1; cnt[f"strong_{side}_{dec}"] += 1
    rl.append(dict(group=gname, **cnt))


def wtsv(name, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(OUT, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", restval=""); w.writeheader(); w.writerows(rows)


wtsv("nucleotide_level.tsv", nl); wtsv("nucleotide_level_by_context.tsv", nlc)
wtsv("basepair_level.tsv", bl); wtsv("region_level.tsv", rl)
summary["headline"] = {f"{r['annotator']}|{r['status']}": {k: r[k] for k in ("assessable", "inconsistent", "rate",
                       "share_of_inconsistencies", "rate_ratio_vs_canonical", "rate_ratio_vs_unpaired", "excess_over_canonical_rate")}
                       for r in nl if r["group"] == "all"}
summary["regions"] = rl
json.dump(summary, open(os.path.join(OUT, "summary.json"), "w"), indent=1)

# ------------------------------------------------------------------ figure
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": .6, "pdf.fonttype": 42})
COL = {"noncanonical": "#CC79A7", "GU_wobble": "#E69F00", "canonical_WC": "#56B4E9", "unpaired": "#BBBBBB"}
LAB = {"noncanonical": "noncanonical pair", "GU_wobble": "G\u00b7U wobble", "canonical_WC": "canonical pair(s) only",
       "unpaired": "no base pair"}
RF, ST = "#0072B2", "#D55E00"
from matplotlib.patches import Patch  # noqa: E402
fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.8), gridspec_kw=dict(wspace=.42, hspace=.7, top=.86))
ax = axs[0, 0]
grp = ["all", "5S rRNA", "tRNA", "other families"]
for gi, gname in enumerate(grp):
    rows = {r["status"]: r for r in nl if r["group"] == gname and r["annotator"] == "FR3D"}
    left = 0
    for s in STATUS:
        v = rows[s]["share_of_inconsistencies"] * 100
        ax.barh(gi, v, left=left, color=COL[s], height=.62)
        if v >= 7:
            ax.text(left + v / 2, gi, f"{v:.0f}%", ha="center", va="center", fontsize=5.8, color="#222")
        left += v
ax.set_yticks(range(len(grp)), [f"{g}\n(n = {sum(r['inconsistent'] for r in nl if r['group'] == g and r['annotator'] == 'FR3D'):,})"
                                for g in grp], fontsize=6.2)
ax.invert_yaxis(); ax.set_xlim(0, 100); ax.set_xlabel("% of inconsistent nucleotides (FR3D)", fontsize=6.5)
ax.set_title("a  What the inconsistent nucleotides are paired to", loc="left", fontsize=7.2, weight="bold")
fig.legend(handles=[Patch(color=COL[s], label=LAB[s]) for s in STATUS], ncol=4, frameon=False, fontsize=6.3,
           loc="upper center", bbox_to_anchor=(.5, 1.0), title="Pairing status of the nucleotide in its own structure (a, b)",
           title_fontsize=6.3)
ax = axs[0, 1]
for ci_, ctx in enumerate(("all", "SS_cons paired", "SS_cons unpaired")):
    if ctx == "all":
        rows = {r["status"]: r for r in nl if r["annotator"] == "FR3D" and r["group"] == "all"}
    else:
        rows = {r["status"]: r for r in nlc if r["annotator"] == "FR3D" and r["group"] == "all" and r["context"] == ctx}
    for si, s in enumerate(STATUS):
        x = ci_ * 5 + si
        if rows[s]["assessable"]:
            ax.bar(x, rows[s]["rate"] * 100, .82, color=COL[s])
ax.set_xticks([1.5, 6.5, 11.5], ["all positions", "paired in\nSS_cons", "unpaired in\nSS_cons"], fontsize=6.2)
ax.set_ylabel("% of nucleotides inconsistent", fontsize=6.5)
ax.set_title("b  Inconsistency rate, by pairing status\n    and consensus-structure context (FR3D)", loc="left", fontsize=7.2, weight="bold")
ax = axs[1, 0]
TY = [("noncanonical", "noncanonical"), ("canonical_WC", "canonical"), ("GU_wobble", "G\u00b7U wobble")]
for ti, (t, lbl) in enumerate(TY):
    for k, ann in enumerate(ANN):
        r = [x for x in bl if x["annotator"] == ann and x["group"] == "all" and x["type"] == t][0]
        x0 = ti + (k - .5) * .38
        ax.bar(x0 - .085, r["kept_only_by_rfam"], .17, color=RF, alpha=1 if ann == "FR3D" else .45)
        ax.bar(x0 + .085, r["kept_only_by_star3d"], .17, color=ST, alpha=1 if ann == "FR3D" else .45)
ax.set_xticks(range(3), [l for _, l in TY], fontsize=6.4)
ax.set_ylabel("source base pairs kept by\nonly one method", fontsize=6.5)
ax.legend(handles=[Patch(color=RF, label="kept only by Rfam"), Patch(color=ST, label="kept only by STAR3D"),
                   Patch(color="#888", label="FR3D dark, MC-Annotate light")], frameon=False, fontsize=5.8, loc="upper center",
          bbox_to_anchor=(.5, -.17), ncol=3, columnspacing=.8, handlelength=1.2)
ax.set_title("c  Base pairs that separate the two methods\n    (pairs touching a disagreement)", loc="left", fontsize=7.2, weight="bold")
ax = axs[1, 1]
reg_all = [r for r in rl if r["group"] == "all"][0]
cats = [("noncanonical_decided", "noncanonical\nevidence alone", COL["noncanonical"]), ("mixed", "annotators\ndiffer", "#DDDDDD"),
        ("canonical_decided", "canonical\nevidence", COL["canonical_WC"])]
for si, side in enumerate(("STAR3D", "Rfam")):
    left = 0
    for key_, lab_, col in cats:
        v = reg_all.get(f"favour_{side}_{key_}", 0)
        ax.barh(si, v, left=left, color=col, height=.55)
        ax.text(left + v / 2, si, str(v), ha="center", va="center", fontsize=6)
        left += v
ax.set_yticks([0, 1], [f"favour STAR3D\n({reg_all['favour_STAR3D']})", f"favour Rfam\n({reg_all['favour_Rfam']})"], fontsize=6.4)
ax.invert_yaxis(); ax.set_xlabel("disagreement regions (both annotators agree)", fontsize=6.5)
ax.legend(handles=[Patch(color=c, label=l.replace("\n", " ")) for _, l, c in cats], frameon=False, fontsize=5.8,
          loc="upper center", bbox_to_anchor=(.5, -.3), ncol=3)
ax.set_title("d  What decides each region", loc="left", fontsize=7.2, weight="bold")
fig.savefig(os.path.join(OUT, "fig_noncanonical_attribution.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "fig_noncanonical_attribution.png"), dpi=300, bbox_inches="tight")
print(json.dumps({k: v for k, v in summary.items() if k != "regions"}, indent=1)[:4000])
print(json.dumps(rl, indent=1))
