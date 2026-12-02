"""Supplementary analysis: STAR3D with minimum stack size 2 (-s 2; other parameters default), requested by the
professor on 1 Dec 2026. The main results of the project use STAR3D default parameters (outputs_realign/r3, r4).
Recomputes the comparison with the current analysis scripts, unchanged, for the same selected pairs:
input  min_stack_2/r3_aln (alignments) + r3_jobs.tsv; STAR3D preprocessing (MC-Annotate) from outputs_realign/r3/returned
output min_stack_2/r4, and min_stack_2/comparison_with_default.txt
    .venv/bin/python outputs_realign/min_stack_2/recompute.py
"""
import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "scripts", "realign"))
import r4_analysis  # noqa: E402
import r4b_metrics  # noqa: E402

R3 = os.path.join(HERE, "r3_view")
os.makedirs(R3, exist_ok=True)
shutil.copy2(os.path.join(HERE, "r3_jobs.tsv"), os.path.join(R3, "jobs.tsv"))
for name, target in (("aln", os.path.join(HERE, "r3_aln")), ("returned", os.path.join(ROOT, "outputs_realign", "r3", "returned"))):
    if not os.path.exists(os.path.join(R3, name)):
        os.symlink(target, os.path.join(R3, name))
r4_analysis.R3, r4_analysis.OUT = R3, os.path.join(HERE, "r4")
r4_analysis.main()
r4b_metrics.R4 = os.path.join(HERE, "r4")
r4b_metrics.main()

# side-by-side summary: default (main) vs minimum stack size 2
d = json.load(open(os.path.join(ROOT, "outputs_realign", "r4", "metrics.json")))
s = json.load(open(os.path.join(HERE, "r4", "metrics.json")))
fam_d = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(os.path.join(ROOT, "outputs_realign", "r4", "family_metrics.tsv"))}
fam_s = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "r4", "family_metrics.tsv"))}
hd = fam_d.pop("family")
fam_s.pop("family")
ix = {k: hd.index(k) for k in ("pairs", "disagreement_pct", "star3d_coverage_median")}
L = ["STAR3D default (minimum stack size 3; main results) vs minimum stack size 2 (supplementary), same selected pairs",
     "Disagreement = differing / (consistent + differing) residue correspondences", ""]
row = lambda lab, a, b: L.append(f"{lab:<58}{a!s:>14}{b!s:>14}")  # noqa: E731
row("", "default", "stack size 2")
for lab, f in (("pairs aligned", lambda m: m["all"]["pairs"]), ("pairs without alignment", lambda m: m["pairs_without_alignment"]),
               ("consistent correspondences", lambda m: m["all"]["consistent"]), ("differing correspondences", lambda m: m["all"]["differing"]),
               ("  of which no shared residue", lambda m: m["all"]["differing_no_shared_residue"]),
               ("disagreement (%)", lambda m: m["all"]["disagreement_pct"]),
               ("disagreement, STAR3D coverage >= 90% (%)", lambda m: m["star3d_coverage_ge_0_9"]["disagreement_pct"]),
               ("pairs with STAR3D coverage >= 90%", lambda m: m["star3d_coverage_ge_0_9"]["pairs"]),
               ("FR3D canonical at a disagreement kept, Rfam (%)", lambda m: m["base_pairs"]["FR3D"]["canonical"]["at_disagreement"]["all"]["kept_rfam_pct"]),
               ("FR3D canonical at a disagreement kept, STAR3D (%)", lambda m: m["base_pairs"]["FR3D"]["canonical"]["at_disagreement"]["all"]["kept_star3d_pct"]),
               ("FR3D noncanonical at a disagreement kept, Rfam (%)", lambda m: m["base_pairs"]["FR3D"]["noncanonical"]["at_disagreement"]["all"]["kept_rfam_pct"]),
               ("FR3D noncanonical at a disagreement kept, STAR3D (%)", lambda m: m["base_pairs"]["FR3D"]["noncanonical"]["at_disagreement"]["all"]["kept_star3d_pct"]),
               ("refinement candidates (STAR3D partner closer in both frames)", lambda m: m["geometry"]["refinement_candidates"])):
    row(lab, f(d), f(s))
L += ["", "By family: pairs aligned, disagreement (%), median STAR3D coverage", f"{'family':<10}{'default':>30}{'stack size 2':>30}"]
for k in sorted(set(fam_d) | set(fam_s)):
    g = lambda F: (f"{F[k][ix['pairs']]} / {F[k][ix['disagreement_pct']]} / {F[k][ix['star3d_coverage_median']]}" if k in F else "-")  # noqa: E731
    L.append(f"{k:<10}{g(fam_d):>30}{g(fam_s):>30}")
open(os.path.join(HERE, "comparison_with_default.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
