"""Realign R4b: final comparison metrics, computed from the R4 tables.

Definitions (counting is on matchings = residue correspondences, symmetric in the two RNAs and the two methods)
  consistent               : a matching present in both alignments.
  differing                : a matching present in one alignment only (a correspondence made by one method and not by
                             the other; "no matching is also different from matching", professor, 1 Dec 2026). Kinds:
                             shares its A residue (conflict_A), its B residue (conflict_B) or both (conflict_AB) with a
                             different matching of the other alignment, or shares no residue (unmatched_other).
                             differing = conflict_A + conflict_B + conflict_AB + unmatched_other.
  Disagreement             : differing / (consistent + differing) = 1 - Jaccard similarity of the two sets.
  STAR3D coverage          : STAR3D matchings / Rfam matchings per pair (descriptive).
  Pairs without a STAR3D alignment are reported separately.
Base pairs (FR3D and MC-Annotate; canonical = cWW A-U, G-C, G-U), on the same basis: a residue aligned by one method
only counts as matched differently; only base pairs with a residue aligned by neither method are left out. Each base
pair is assigned to one of three cases by the number of its residues matched differently (0, 1, 2).
  Case 0 (consistent)      : conserved = same Leontis-Westhof class at the matched residues; substitution = conserved
                             with a different base combination (e.g. G-C to A-U).
  Cases 1-2 (at a disagreement): kept with the same class under the Rfam matching only, the STAR3D matching only, both,
                             or neither.
  Rate A                   : base pairs at a disagreement that are noncanonical (% of all base pairs at a disagreement).
  Rate B                   : base pairs of a type (canonical, noncanonical) that are at a disagreement (% of that type).
  Geometric refinement     : residues whose STAR3D partner is closer than the Rfam partner in both the STAR3D
                             superposition and the superposition fitted on consistent matchings.
Output: outputs_realign/r4/metrics.json, family_metrics.tsv
"""
import json
import os

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R4 = os.path.join(ROOT, "outputs_realign", "r4")


def main():
    p = pd.read_csv(os.path.join(R4, "pairs.tsv"), sep="\t")
    ok = p[p.status == "ok"].copy()
    m = pd.read_csv(os.path.join(R4, "inconsistent_matchings.tsv.gz"), sep="\t")
    b = pd.read_csv(os.path.join(R4, "base_pairs.tsv.gz"), sep="\t", dtype=str)
    g = pd.read_csv(os.path.join(R4, "geometry.tsv.gz"), sep="\t")
    cat = m.groupby(["pair_id", "category"]).size().unstack(fill_value=0)
    for c in ("conflict_A", "conflict_B", "conflict_AB", "unmatched_other"):
        if c not in cat:
            cat[c] = 0
    ok = ok.merge(cat, left_on="pair_id", right_index=True, how="left").fillna(0)
    ok["differing"] = ok.conflict_A + ok.conflict_B + ok.conflict_AB + ok.unmatched_other  # made by one method only
    ok["differing_shared"] = ok.conflict_A + ok.conflict_B + ok.conflict_AB
    ok["coverage"] = ok.star3d_matchings / ok.rfam_matchings

    def agg(x):
        return dict(pairs=int(len(x)), rfam_matchings=int(x.rfam_matchings.sum()), star3d_matchings=int(x.star3d_matchings.sum()),
                    consistent=int(x.consistent.sum()), differing=int(x.differing.sum()),
                    differing_shared_residue=int(x.differing_shared.sum()), differing_no_shared_residue=int(x.unmatched_other.sum()),
                    disagreement_pct=round(100 * x.differing.sum() / (x.consistent.sum() + x.differing.sum()), 1) if len(x) else None,
                    rfam_not_reproduced_pct=round(100 * x.rfam_only.sum() / x.rfam_matchings.sum(), 1),
                    star3d_coverage_median=round(float(x.coverage.median()), 3))
    out = dict(all=agg(ok), star3d_coverage_ge_0_9=agg(ok[ok.coverage >= 0.9]), star3d_coverage_lt_0_9=agg(ok[ok.coverage < 0.9]),
               pairs_without_alignment=int((p.status != "ok").sum()),
               categories=dict(consistent=int(ok.consistent.sum()), conflict_A=int(ok.conflict_A.sum()), conflict_B=int(ok.conflict_B.sum()),
                               conflict_AB=int(ok.conflict_AB.sum()), unmatched_other=int(ok.unmatched_other.sum())))
    pct = lambda n, d: round(100 * n / d, 1) if d else None  # noqa: E731

    def kept(it):
        r, s = it.rfam_same_class == "yes", it.star3d_same_class == "yes"
        return dict(n=int(len(it)), kept_rfam_pct=pct(int(r.sum()), len(it)), kept_star3d_pct=pct(int(s.sum()), len(it)),
                    kept_rfam_only=int((r & ~s).sum()), kept_star3d_only=int((s & ~r).sum()),
                    kept_both=int((r & s).sum()), kept_neither=int((~r & ~s).sum()))

    bp = {}
    for ann in ("FR3D", "MC-Annotate"):
        x = b[(b.annotator == ann) & b.residues_differing.notna()].copy()
        x["rd"] = x.residues_differing.astype(int)
        at = x[x.rd > 0]
        d = dict(evaluated_n=int(len(x)), at_disagreement_n=int(len(at)),
                 rate_a_noncanonical_pct=pct(int((at.type == "noncanonical").sum()), len(at)),
                 excluded_unaligned_by_both=int(((b.annotator == ann) & b.residues_differing.isna()).sum()))
        for t in ("canonical", "noncanonical"):
            xt = x[x.type == t]
            c = xt[xt.rd == 0]
            cons = c[c.rfam_same_class == "yes"]
            sub = cons[cons.letters != cons.rfam_target_letters]
            subs = (sub.letters + ">" + sub.rfam_target_letters).value_counts().head(6)
            it = xt[xt.rd > 0]
            d[t] = dict(evaluated_n=int(len(xt)),
                        cases={"0": int(len(c)), "1": int((xt.rd == 1).sum()), "2": int((xt.rd == 2).sum())},
                        rate_b_at_disagreement_pct=pct(len(it), len(xt)),
                        consistent=dict(n=int(len(c)), conserved=int(len(cons)), conserved_pct=pct(len(cons), len(c)),
                                        substituted=int(len(sub)), substituted_pct_of_conserved=pct(len(sub), len(cons)),
                                        top_substitutions={k: int(v) for k, v in subs.items()}),
                        at_disagreement=dict(all=kept(it), one_residue=kept(it[it.rd == 1]), two_residues=kept(it[it.rd == 2])))
        bp[ann] = d
    out["base_pairs"] = bp
    gg = g[g.closer.isin(["Rfam", "STAR3D"])]
    both = g[g.closer.eq("STAR3D") & g.closer_consensus_frame.eq("STAR3D")]
    out["geometry"] = dict(residues=int(len(gg)), star3d_closer=int((gg.closer == "STAR3D").sum()), rfam_closer=int((gg.closer == "Rfam").sum()),
                           consensus_frame_residues=int(g.closer_consensus_frame.isin(["Rfam", "STAR3D"]).sum()),
                           consensus_star3d_closer=int((g.closer_consensus_frame == "STAR3D").sum()),
                           consensus_rfam_closer=int((g.closer_consensus_frame == "Rfam").sum()),
                           refinement_candidates=int(len(both)), refinement_pairs=int(both.pair_id.nunique()))
    json.dump(out, open(os.path.join(R4, "metrics.json"), "w"), indent=1)
    rows = []
    for fam, x in ok.groupby("family"):
        rows.append(dict(family=fam, **agg(x)))
    pd.DataFrame(rows).to_csv(os.path.join(R4, "family_metrics.tsv"), sep="\t", index=False)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
