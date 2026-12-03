#!/usr/bin/env python3
"""Build the data files of the Rfam3DRealign methodology site from the project files (standard library only).

    python3 build_site.py            # then: python3 serve.py   ->  http://127.0.0.1:8793/

1. Computes every count shown on the site from the output files -> data/facts.json (no typed numbers).
   Step 1 and discovery counts (unchanged inputs) are taken from the earlier site's computed facts.
2. Finds every file the site links to (assets/content.js, assets/io.js), checks it exists, and records size, rows and
   columns -> data/files.json. Missing files are printed and make the script exit 1.
"""
import collections
import csv
import gzip
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.realpath(os.path.join(HERE, ".."))
STAGES = os.path.join(HERE, "data", "step2_stages")
csv.field_size_limit(1 << 30)
FAMNAME = {"RF00001": "5S rRNA", "RF00005": "tRNA", "RF00002": "5.8S rRNA", "RF00162": "SAM-I riboswitch",
           "RF00522": "PreQ1 riboswitch", "RF01852": "tRNA-Sec", "RF00029": "Group II intron", "RF00169": "SRP RNA",
           "RF00622": "CPEB3 ribozyme", "RF00023": "tmRNA"}


def rd(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def count_rows(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", errors="replace", newline="") as f:
        r = csv.reader(f, delimiter="," if re.search(r"\.csv(\.gz)?$", path) else "\t")
        header = next(r, [])
        n = sum(1 for _ in r)
    return header, n


def facts():
    P = lambda *a: os.path.join(REPO, *a)  # noqa: E731
    old = json.load(open(P("site_v1_reference", "data", "facts.json")))
    fx = {k: old[k] for k in ("step1", "ambig", "stages") if k in old}
    fn = json.load(open(P("outputs_realign", "r2", "funnel_figure.json")))
    fx["funnel_counts"] = fn
    fx["exclusions"] = {k.replace("_", " "): v for k, v in fn["excluded"].items() if k != "eligible"}
    pr = rd(P("outputs_realign", "r2", "pairs.tsv"))
    fam = collections.Counter(p["family"] for p in pr)
    fx["pairs"] = dict(n=len(pr), families=len(fam), chains=len({p[k] for p in pr for k in ("query_candidate", "target_candidate")}),
                       by_family={f"{k} {FAMNAME.get(k, '')}": v for k, v in fam.items()},
                       same_as_earlier=sum(p["same_as_v1_pair"] == "yes" for p in pr))
    sel = {(p["query_candidate"], p["target_candidate"]) for p in pr}
    jobs = [j for j in rd(P("outputs_realign", "r3", "jobs.tsv")) if (j["query_candidate"], j["target_candidate"]) in sel]
    res = rd(P("outputs_realign", "r4", "pairs.tsv"))
    s4 = json.load(open(P("outputs_realign", "r4", "summary.json")))
    fx["step3"] = dict(status=dict(collections.Counter("alignment" if r["status"] == "ok" else "no similar stacks (no alignment)" for r in res)),
                       how=dict(collections.Counter({"reused_v1_alignment": "reused from the earlier run (same STAR3D, same input)", "run_now": "run 1 Dec 2026",
                                                   "run_20261202": "run 2 Dec 2026 (pairs added by the seed-row rules)",
                                                   "run_fresh_20261202": "run 2 Dec 2026, whole pipeline from scratch (all pairs)"}.get(j["alignment"], j["alignment"]) for j in jobs)),
                       aligned=s4["pairs_aligned"], families=s4["families"], no_alignment=s4["pairs"] - s4["pairs_aligned"],
                       reused=sum(j["alignment"] == "reused_v1_alignment" for j in jobs))
    st = rd(P("outputs_realign", "r2", "staged.tsv"))
    fx["staging"] = dict(chains=len(st), reused=sum(r["how"] == "reused_v1_file" for r in st), new=sum(r["how"] == "staged_now" for r in st))
    fr = rd(P("outputs_realign", "r5", "fr3d", "fr3d_manifest.tsv"))
    fx["fr3d"] = dict(entries=len(fr), reused=sum(r["how"] == "reused_v1" for r in fr), new=sum(r["how"] == "annotated_now" for r in fr))
    new = rd(P("outputs_realign", "r2", "review_new.tsv"))
    fx["review_new"] = dict(n=len(new), literal_n=sum(r.get("source") == "literal_N" for r in new))
    fx["step4"] = dict(matchings={"Rfam matchings": s4["rfam_matchings"], "STAR3D matchings": s4["star3d_matchings"],
                                  "consistent (in both)": s4["consistent"], "Rfam only": s4["rfam_only"], "STAR3D only": s4["star3d_only"]},
                       categories={"differing: shared residue in A": s4["inconsistent_categories"].get("conflict_A", 0),
                                   "differing: shared residue in B": s4["inconsistent_categories"].get("conflict_B", 0),
                                   "differing: shared residues in A and B": s4["inconsistent_categories"].get("conflict_AB", 0),
                                   "differing: no shared residue": s4["inconsistent_categories"].get("unmatched_other", 0)},
                       differing=s4["differing"], differing_shared=s4["differing_shared_residue"],
                       differing_no_shared=s4["differing_no_shared_residue"],
                       rate=round(100 * s4["disagreement_rate"], 1), rfam_not=round(100 * s4["rfam_matchings_not_in_star3d"], 1),
                       union=s4["union"], consistent=s4["consistent"], rfam=s4["rfam_matchings"], star3d=s4["star3d_matchings"],
                       geo_star3d=s4["geometry"]["STAR3D"], geo_rfam=s4["geometry"]["Rfam"],
                       geoc_star3d=s4["geometry_consensus_frame"]["STAR3D"], geoc_rfam=s4["geometry_consensus_frame"]["Rfam"])
    # base-pair statistics: base pairs whose two residues are matched by both methods (computed in r4b_metrics.py)
    fx["metrics"] = json.load(open(P("outputs_realign", "r4", "metrics.json")))
    # systematic evaluation of the discrepancies (r4c_evaluation.py), default and minimum stack size 2
    def evfacts(r4):
        ev = json.load(open(P(*r4, "evaluation.json")))
        G, rec = ev["geometry_sensitivity"], ev["recommended"]
        sh = lambda k: G[k]["star3d_share_of_decided"]  # noqa: E731
        V = rec["verdict"]
        cnt = lambda *ks: sum(V.get(k, 0) for k in ks)  # noqa: E731
        return dict(residues=ev["residues"], different=ev["by_outcome"]["different"], rfam_only=ev["by_outcome"]["rfam_only"],
                    star3d_only=ev["by_outcome"]["star3d_only"], frames=ev["unbiased_frame_used"],
                    star3d_frame=sh("c1|star3d|0.0"), global_frame=sh("c1|consensus|0.0"), local_frame=sh("c1|local|0.0"),
                    unbiased=sh("c1|unbiased|0.0"), unbiased_star3d=G["c1|unbiased|0.0"]["STAR3D"], unbiased_rfam=G["c1|unbiased|0.0"]["Rfam"],
                    unbiased_indist=G["c1|unbiased|0.0"]["indistinguishable"], unbiased_none=G["c1|unbiased|0.0"]["no_coordinates"],
                    base_agree=G["base|unbiased|0.0"]["agrees_with_primary"], base_share=sh("base|unbiased|0.0"),
                    margins={k: sh(f"c1|unbiased|{m}") for k, m in (("m0", "0.0"), ("m05", "0.5"), ("m1", "1.0"), ("m2", "2.0"))},
                    judged=rec["residues"], judged_none=rec["geometry"].get("no_coordinates", 0),
                    rec_star3d=rec["geometry"].get("STAR3D", 0), rec_rfam=rec["geometry"].get("Rfam", 0),
                    bp_rec_star3d=rec["base_pairs"].get("STAR3D", 0), bp_rec_rfam=rec["base_pairs"].get("Rfam", 0),
                    one_rfam_med=ev["one_method_described"]["rfam_only"]["partner_distance_quartiles_A"][1],
                    one_star3d_med=ev["one_method_described"]["star3d_only"]["partner_distance_quartiles_A"][1],
                    backbone_share=sh("backbone|star3d|0.0"),
                    both_star3d=V.get("both_STAR3D", 0), both_rfam=V.get("both_Rfam", 0), conflict=V.get("conflict", 0), undecided=V.get("undecided", 0),
                    geo_star3d=V.get("geometry_only_STAR3D", 0), geo_rfam=V.get("geometry_only_Rfam", 0), bp_star3d=V.get("base_pairs_only_STAR3D", 0), bp_rfam=V.get("base_pairs_only_Rfam", 0),
                    any_star3d=cnt("both_STAR3D", "geometry_only_STAR3D", "base_pairs_only_STAR3D"), any_rfam=cnt("both_Rfam", "geometry_only_Rfam", "base_pairs_only_Rfam"),
                    concord_n=rec["concordance"]["both_decided"], concord_agree=rec["concordance"]["agree"],
                    concord_pct=round(100 * rec["concordance"]["agree"] / max(1, rec["concordance"]["both_decided"]), 1),
                    concord_star3dframe_pct=round(100 * ev["concordance"]["agree"] / max(1, ev["concordance"]["both_decided"]), 1),
                    ann_n=ev["base_pair_annotators"]["both_decided"], ann_agree=ev["base_pair_annotators"]["agree"],
                    share={f: {t: sh(f"{t}|{f}|0.0") for t in ("c1", "base", "backbone")} for f in ("star3d", "consensus", "local", "unbiased")})
    fx["eval"] = evfacts(("outputs_realign", "r4"))
    fx["eval_s2"] = evfacts(("outputs_realign", "min_stack_2", "r4"))
    # supplementary analysis for the professor: STAR3D minimum stack size 2 (main results use STAR3D defaults)
    s2 = json.load(open(P("outputs_realign", "min_stack_2", "r4", "metrics.json")))
    fam2 = {r["family"]: r for r in rd(P("outputs_realign", "min_stack_2", "r4", "family_metrics.tsv"))}
    famd = {r["family"]: r for r in rd(P("outputs_realign", "r4", "family_metrics.tsv"))}
    fx["s2"] = dict(aligned=s2["all"]["pairs"], no_alignment=s2["pairs_without_alignment"], disagreement=s2["all"]["disagreement_pct"],
                    disagreement_cov=s2["star3d_coverage_ge_0_9"]["disagreement_pct"], differing_no_shared=s2["all"]["differing_no_shared_residue"],
                    samI=fam2["RF00162"]["disagreement_pct"], samI_cov=fam2["RF00162"]["star3d_coverage_median"],
                    samI_d=famd["RF00162"]["disagreement_pct"], samI_cov_d=famd["RF00162"]["star3d_coverage_median"],
                    trna=fam2["RF00005"]["disagreement_pct"], trna_d=famd["RF00005"]["disagreement_pct"],
                    sec=fam2["RF01852"]["disagreement_pct"], sec_d=famd["RF01852"]["disagreement_pct"],
                    canon_rfam=s2["base_pairs"]["FR3D"]["canonical"]["at_disagreement"]["all"]["kept_rfam_pct"],
                    canon_star3d=s2["base_pairs"]["FR3D"]["canonical"]["at_disagreement"]["all"]["kept_star3d_pct"])
    out = {}
    for ann, d in fx["metrics"]["base_pairs"].items():
        a = ann.replace("-", "").lower()
        out[a] = dict(evaluated=d["evaluated_n"], at=d["at_disagreement_n"], rate_a=d["rate_a_noncanonical_pct"], excluded=d["excluded_unaligned_by_both"])
        for t in ("canonical", "noncanonical"):
            x, c = d[t]["at_disagreement"]["all"], d[t]["consistent"]
            out[f"{a}_{t}"] = dict(n=x["n"], rfam=x["kept_rfam_pct"], star3d=x["kept_star3d_pct"], rfam_only=x["kept_rfam_only"],
                                   star3d_only=x["kept_star3d_only"], both=x["kept_both"], neither=x["kept_neither"],
                                   one=d[t]["cases"]["1"], two=d[t]["cases"]["2"], rate_b=d[t]["rate_b_at_disagreement_pct"],
                                   cons_n=c["n"], cons_kept=c["conserved_pct"], subst=c["substituted_pct_of_conserved"])
    fx["bp"] = out
    crop = rd(P("reference_checks", "cropcheck_20261201", "cropcheck_results.tsv"))
    ok = [r for r in crop if r["status"] == "ok"]
    fx["cropcheck"] = dict(pairs=len(ok), identical=sum(r["identical_inside"] == "True" for r in ok),
                           pct=round(100 * sum(r["identical_inside"] == "True" for r in ok) / len(ok), 1),
                           shared_pct=round(100 * sum(int(r["shared"]) for r in ok) / sum(int(r["crop_n"]) for r in ok), 2))
    fx["funnel"] = dict(
        families=[["Rfam 15.1", fn["rfam"]["families"]], ["named PDB chains", fn["candidates"]["families"]], ["with a 3D structure", fn["with_3d"]["families"]],
                  ["wild type", fn["wild_type"]["families"]], ["complete, unmodified", fn["usable"]["families"]], ["in a pair", fn["pairs"]["families"]], ["aligned", fn["aligned"]["families"]]],
        chains=[["named by Rfam", fn["candidates"]["chains"]], ["matching a seed sequence", fn["with_3d"]["chains"]], ["wild type", fn["wild_type"]["chains"]],
                ["complete, unmodified", fn["usable"]["chains"]], ["in a pair", fx["pairs"]["chains"]]],
        pairs=[["sequence pairs in eligible families", json.load(open(P("outputs_realign", "r2", "funnel.json")))["sequence_pairs_considered"]],
               ["with different species and entries", fn["pairs"]["pairs"]], ["aligned by STAR3D", fn["aligned"]["pairs"]]])
    return fx


def files():
    src = open(os.path.join(HERE, "assets", "content.js"), encoding="utf-8").read()
    src += open(os.path.join(HERE, "assets", "app.js"), encoding="utf-8").read()
    src += open(os.path.join(HERE, "assets", "io.js"), encoding="utf-8").read()
    refs = sorted(set(re.findall(r"\b((?:repo|stages):[A-Za-z0-9_./\-()]+[A-Za-z0-9_/\-])", src)))
    roots = {"repo": REPO, "stages": STAGES}
    meta, missing = {}, []
    for ref in refs:
        if "{" in ref:
            continue
        k, rel = ref.split(":", 1)
        fp = os.path.join(roots[k], rel)
        if not os.path.exists(fp):
            missing.append(ref)
            continue
        m = {"bytes": os.path.getsize(fp) if os.path.isfile(fp) else 0, "dir": os.path.isdir(fp)}
        if m["dir"]:
            m["entries"] = len([n for n in os.listdir(fp) if not n.startswith(".")])
        elif re.search(r"\.(tsv|csv)(\.gz)?$", fp):
            h, n = count_rows(fp)
            m["rows"], m["columns"] = n, h
        elif fp.endswith(".jsonl.gz"):
            with gzip.open(fp, "rt") as f:
                m["rows"] = sum(1 for _ in f)
        meta[ref] = m
    return meta, missing


def main():
    fx = facts()
    json.dump(fx, open(os.path.join(HERE, "data", "facts.json"), "w"), indent=1)
    json.dump([], open(os.path.join(HERE, "data", "pairs.json"), "w"))
    meta, missing = files()
    json.dump(meta, open(os.path.join(HERE, "data", "files.json"), "w"), indent=0)
    print(f"facts written; {len(meta)} linked files/folders found")
    for m in missing:
        print("  MISSING", m)
    sys.exit(1 if missing else 0)


if __name__ == "__main__":
    main()
