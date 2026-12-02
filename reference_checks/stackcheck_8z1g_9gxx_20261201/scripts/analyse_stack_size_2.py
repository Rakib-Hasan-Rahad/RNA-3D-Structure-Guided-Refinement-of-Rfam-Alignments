#!/usr/bin/env python3
"""Sensitivity analysis: the whole dataset realigned by STAR3D with minimum stack size 2 (-s 2) instead of the default 3.

Same 450 pairs, same staged structures, same MC-Annotate inputs, same STAR3D v1.2; only -s differs.
The project's own analysis scripts (r4_analysis.py, r4b_metrics.py) are run unchanged, with their input and output folders
redirected:
    input  7_dataset_stack_size_2/r3/jobs.tsv, 7_dataset_stack_size_2/r3/aln/*.aln(.pdb)
    output 7_dataset_stack_size_2/r4/  (pairs.tsv, inconsistent_matchings, base_pairs, geometry, summary.json, metrics.json)
Then writes 7_dataset_stack_size_2/comparison_s3_vs_s2.txt and pair_comparison_s3_vs_s2.tsv.

    ../../.venv/bin/python scripts/analyse_stack_size_2.py
"""
import csv
import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROJ = os.path.realpath(os.path.join(HERE, "..", ".."))
D = os.path.join(HERE, "7_dataset_stack_size_2")
sys.path.insert(0, os.path.join(PROJ, "scripts", "realign"))
import r4_analysis  # noqa: E402
import r4b_metrics  # noqa: E402


def main():
    shutil.copy2(os.path.join(PROJ, "outputs_realign", "r3", "jobs.tsv"), os.path.join(D, "r3", "jobs.tsv"))
    # STAR3D preprocessing (MC-Annotate) does not depend on -s: use the same files as the main run
    link = os.path.join(D, "r3", "returned")
    if not os.path.exists(link):
        os.symlink(os.path.join(PROJ, "outputs_realign", "r3", "returned"), link)
    r4_analysis.R3, r4_analysis.OUT = os.path.join(D, "r3"), os.path.join(D, "r4")
    r4_analysis.main()
    r4b_metrics.R4 = os.path.join(D, "r4")
    r4b_metrics.main()

    s3 = json.load(open(os.path.join(PROJ, "outputs_realign", "r4", "metrics.json")))
    s2 = json.load(open(os.path.join(D, "r4", "metrics.json")))
    rd = lambda p: {r["pair_id"]: r for r in csv.DictReader(open(p), delimiter="\t")}  # noqa: E731
    p3 = rd(os.path.join(PROJ, "outputs_realign", "r4", "pairs.tsv"))
    p2 = rd(os.path.join(D, "r4", "pairs.tsv"))
    q = rd(os.path.join(HERE, "5_analysis", "dataset_pair_stack_quality.tsv"))

    def row(lab, k, f=lambda m, k: m["all"][k]):
        return f"{lab:<52}{f(s3, k)!s:>12}{f(s2, k)!s:>12}"

    lines = ["STAR3D minimum stack size: default 3 (main results) vs 2 (sensitivity analysis). Same pairs and inputs.", "",
             f"{'':<52}{'-s 3':>12}{'-s 2':>12}",
             row("pairs aligned", "pairs"),
             row("pairs without alignment", "pairs_without_alignment", lambda m, k: m[k]),
             row("Rfam matchings (aligned pairs)", "rfam_matchings"),
             row("STAR3D matchings", "star3d_matchings"),
             row("consistent matchings", "consistent"),
             row("differing matchings (conflict A, B, AB)", "differing"),
             row("one method only", "one_method_only"),
             row("disagreement % (jointly aligned)", "disagreement_pct"),
             row("median STAR3D coverage", "star3d_coverage_median"),
             row("Rfam matchings not reproduced by STAR3D %", "rfam_not_reproduced_pct"),
             row("refinement candidates (STAR3D closer, both frames)", "refinement_candidates", lambda m, k: m["geometry"][k]), "",
             "Base pairs at a disagreement (both residues matched by both methods), kept with the same class:"]
    for ann in ("FR3D", "MC-Annotate"):
        for ty in ("canonical", "noncanonical"):
            f = lambda m, k, a=ann, t=ty: m["base_pairs"][a][t]["at_disagreement"]["all"][k]  # noqa: E731
            lines.append(row(f"  {ann} {ty}: n", "n", f))
            lines.append(row(f"  {ann} {ty}: kept by Rfam %", "kept_rfam_pct", f))
            lines.append(row(f"  {ann} {ty}: kept by STAR3D %", "kept_star3d_pct", f))
    lines.append("")
    out, grp = [], {}
    for pid in p3:
        a, b = p3[pid], p2.get(pid, {})
        out.append(dict(pair_id=pid, family=a["family"], stack_deficient=q[pid]["stack_deficient"],
                        s3_status=a["status"], s3_star3d_matchings=a["star3d_matchings"], s3_consistent=a["consistent"],
                        s2_status=b.get("status", ""), s2_star3d_matchings=b.get("star3d_matchings", ""), s2_consistent=b.get("consistent", ""),
                        rfam_matchings=a["rfam_matchings"]))
    with open(os.path.join(D, "pair_comparison_s3_vs_s2.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    for r in out:
        g = grp.setdefault((r["family"], r["stack_deficient"]), dict(n=0, a3=0, a2=0, c3=0, c2=0, rf=0))
        g["n"] += 1
        g["a3"] += r["s3_status"] == "ok"
        g["a2"] += r["s2_status"] == "ok"
        g["c3"] += int(r["s3_consistent"] or 0)
        g["c2"] += int(r["s2_consistent"] or 0)
        g["rf"] += int(r["rfam_matchings"])
    lines += ["Consistent matchings as a share of all Rfam matchings, by family and stack quality of the pair",
              f"{'family':<10}{'stack':<11}{'pairs':>6}{'aligned -s3':>13}{'aligned -s2':>13}{'consistent/Rfam -s3':>22}{'-s2':>8}"]
    for (fam, sd), g in sorted(grp.items()):
        lines.append(f"{fam:<10}{'deficient' if sd == 'yes' else 'adequate':<11}{g['n']:>6}{g['a3']:>13}{g['a2']:>13}"
                     f"{100 * g['c3'] / g['rf']:>21.1f}%{100 * g['c2'] / g['rf']:>7.1f}%")
    open(os.path.join(D, "comparison_s3_vs_s2.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
