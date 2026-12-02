"""Realign R7: static results website (outputs_realign/results_site/), built only from R2-R6 outputs.

  .venv/bin/python scripts/realign/r7_results_site.py
  python3 -m http.server 8791 --bind 127.0.0.1 --directory outputs_realign/results_site     # http://127.0.0.1:8791/
"""
import collections
import csv
import gzip
import json
import os
import shutil

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = lambda *a: os.path.join(ROOT, "outputs_realign", *a)  # noqa: E731
SITE = R("results_site")
V1LIB = os.path.join(os.path.dirname(ROOT), "RfamAlign3D", "outputs", "05_results", "step2_r8", "app", "lib", "3Dmol-min.js")
FAMNAME = {"RF00001": "5S rRNA", "RF00005": "tRNA", "RF00002": "5.8S rRNA", "RF00162": "SAM-I riboswitch",
           "RF00522": "PreQ1 riboswitch", "RF01852": "tRNA-Sec", "RF00029": "Group II intron", "RF00169": "SRP RNA (bacterial, small)",
           "RF00622": "CPEB3 ribozyme", "RF00023": "tmRNA"}
CAPTIONS = [
    ("fig_methods_a4", "Methodology",
     "(a) Dataset construction, in PDB RNA chains: chains named by Rfam are retained when they contain an Rfam seed sequence (identical, or compatible through IUPAC codes, with N matching only N), are wild type, have a complete and unmodified compared region and represent a sequence in a cross-species pair; excluded chains branch off with their counts. (b) Compared regions of the 9J1M B and 9N5T B 5S rRNAs; grey residues are removed before alignment. (c) Rfam seed alignment with the consensus structure and the placement of 9N5T B by STAR3D. (d) Helix V: Rfam and STAR3D matchings and FR3D base pairs. (e) Residue matchings of both alignments around helix V. (f) C1′–C1′ distances from residue 84 of 9J1M B to its Rfam and STAR3D partners in the superposed structures."),
    ("fig1_data_collection", "Data collection",
     "Each grey box is a data set and each white box the action that produced the next one. Rfam sequences are identified in PDB chains by exact sequence identity; wild type means no documented engineering and a seed sequence that is not synthetic; regions with a modified or unobserved nucleotide are not used. Pairs are formed within a family between different species and PDB entries; when one sequence has several structures, the best-resolution structure is used."),
    ("fig2_matched_region", "Matched region",
     "Each structure is compared only over the residues that match its Rfam seed sequence. Coordinates inside the region are copied unchanged; residues outside it are removed before alignment. Example: the case-study pair of Figure 8."),
    ("fig3_matching_cases", "Consistent correspondences and disagreements",
     "A residue correspondence (matching) pairs one residue of RNA A with one residue of RNA B. Consistent: present in both alignments. Differing: made by only one method; it shares the residue in A, the residue in B, both, or no residue with a correspondence of the other alignment (no shared residue = the other method leaves both residues unaligned). Disagreement = differing / (consistent + differing), i.e. 1 − Jaccard similarity of the two alignments. Counts over all aligned pairs; STAR3D default parameters."),
    ("fig4_disagreement_by_family", "Disagreement by family",
     "Disagreement = differing / (consistent + differing) correspondences, per family (differing = made by only one method); dashed line, all pairs. Labels give the number of pairs and the median STAR3D coverage (STAR3D correspondences relative to Rfam correspondences)."),
    ("fig5_basepairs_consistent", "Base pairs at consistent correspondences",
     "Base pairs whose two residues are matched identically by both methods, evaluated from each RNA: the matched residues in the other RNA form a pair of the same Leontis-Westhof class with the same bases, a pair of the same class with substituted bases (e.g. G-C to A-U), or no pair of that class. Canonical = cis Watson-Crick A-U, G-C and G-U; all other classes are noncanonical. FR3D and MC-Annotate annotations are shown separately."),
    ("fig6_basepairs_inconsistent", "Base pairs at a disagreement",
     "Base pairs with one or both residues matched differently by the two methods; as for disagreement, a residue aligned by one method only counts as matched differently (base pairs with a residue aligned by neither method are left out). Left (orange): percentage kept with the same class only under the Rfam alignment; right (blue): only under the STAR3D alignment. Pairs kept by both or by neither are not shown. Both annotators are shown."),
    ("fig9_basepairs_rates", "Base-pair types at disagreements",
     "Base pairs evaluated as in Figure 6. (a) Composition of the base pairs at a disagreement: canonical and noncanonical. (b) Percentage of all canonical and of all noncanonical base pairs that are at a disagreement, divided by whether one or both residues are matched differently."),
    ("fig7_geometric_check", "Geometric check",
     "For every residue that the two methods match to different partners, the C1'-C1' distance to each partner after superposition. (a) Percentage of residues whose STAR3D or Rfam partner is closer, in STAR3D's superposition and in a superposition fitted only on the consistent matchings (pairs with fewer than three consistent matchings are not included there). (b) Distribution of the distance difference in STAR3D's superposition."),
    ("fig8_case_study_5S", "Case study: 5S rRNA",
     "M. tuberculosis (9J1M chain B) and M. smegmatis (9N5T chain B) 5S rRNA, helix V. (a) Rfam (orange) and STAR3D (blue) matchings; grey lines are matchings both agree on; arcs are FR3D base pairs. (b) C1'-C1' distance from each residue of 9J1M to its Rfam and STAR3D partner. (c) Base pairs at the disagreeing correspondences, kept with the same class under each alignment."),
]


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def main():
    if os.path.exists(SITE):
        shutil.rmtree(SITE)
    for d in ("figures", "data/pairs", "structures", "lib", "downloads"):
        os.makedirs(os.path.join(SITE, d), exist_ok=True)
    for f in os.listdir(R("r6", "figures")):
        shutil.copy2(R("r6", "figures", f), os.path.join(SITE, "figures", f))
    shutil.copy2(V1LIB, os.path.join(SITE, "lib", "3Dmol-min.js"))
    for src, name in ((R("r2", "pairs.tsv"), "pairs_selected.tsv"), (R("r2", "eligible_intervals.tsv"), "eligible_regions.tsv"),
                      (R("r2", "candidate_review.tsv"), "candidate_review.tsv"), (R("r4", "pairs.tsv"), "pair_results.tsv"),
                      (R("r4", "inconsistent_matchings.tsv.gz"), "inconsistent_matchings.tsv.gz"),
                      (R("r4", "base_pairs.tsv.gz"), "base_pairs.tsv.gz"), (R("r4", "geometry.tsv.gz"), "geometry.tsv.gz")):
        shutil.copy2(src, os.path.join(SITE, "downloads", name))

    el = {r["candidate_id"]: r for r in rd(R("r2", "eligible_intervals.tsv"))}
    st = {r["candidate_id"]: r for r in rd(R("r2", "staged.tsv"))}
    sel = {(r["query_candidate"], r["target_candidate"]): r for r in rd(R("r2", "pairs.tsv"))}
    jobs = [j for j in rd(R("r3", "jobs.tsv")) if (j["query_candidate"], j["target_candidate"]) in sel]
    res = {r["pair_id"]: r for r in rd(R("r4", "pairs.tsv"))}
    bp = pd.read_csv(R("r4", "base_pairs.tsv.gz"), sep="\t", dtype=str)
    geo = pd.read_csv(R("r4", "geometry.tsv.gz"), sep="\t", dtype=str)
    bpg = dict(tuple(bp.groupby("pair_id")))
    geg = dict(tuple(geo.groupby("pair_id")))
    rows = {}
    with gzip.open(os.path.join(ROOT, "outputs", "01_inventory", "seed_rows.jsonl.gz"), "rt") as f:
        for line in f:
            r = json.loads(line)
            rows[(r["family"], r["seed_row_id"])] = r["original_gapped_sequence"]

    index = []
    for j in jobs:
        pid = j["pair_id"]
        q, t = j["query_candidate"], j["target_candidate"]
        s, r4 = sel[(q, t)], res[pid]
        sides = {}
        for k, cid in (("A", q), ("B", t)):
            conv = rd(R("r2", "inputs_star3d", st[cid]["stem"] + ".conversion.tsv"))
            e = el[cid]
            sides[k] = dict(chain=f"{e['pdb_id']} {e['auth_chain']}", pdb=e["pdb_id"], species=e["species_name"],
                            resolution=e["resolution"], method=e["method"], seed_row=e["seed_row_id"], region=e["seqres_interval"],
                            residues=[[c["auth_seq_num"] + c["auth_ins_code"], c["comp_id"]] for c in conv],
                            lo=int(e["seqres_interval"].split("-")[0]), gapped=rows[(e["family"], e["seed_row_id"])])
        Rm, ua, ub = [], 0, 0
        labA = {i + sides["A"]["lo"]: r[0] for i, r in enumerate(sides["A"]["residues"])}
        labB = {i + sides["B"]["lo"]: r[0] for i, r in enumerate(sides["B"]["residues"])}
        for ca, cb in zip(sides["A"]["gapped"], sides["B"]["gapped"]):
            if ca.isalpha() and cb.isalpha():
                Rm.append([labA[sides["A"]["lo"] + ua], labB[sides["B"]["lo"] + ub]])
            ua += ca.isalpha()
            ub += cb.isalpha()
        S = []
        aln = R("r3", "aln", pid + ".aln")
        if r4["status"] == "ok":
            S = [[x.split(":", 1)[1] for x in l.strip().split("<->")] for l in open(aln) if "<->" in l and not l.startswith("#")]
            shutil.copy2(aln + ".pdb", os.path.join(SITE, "structures", pid + ".pdb"))
        for k in sides:
            sides[k].pop("gapped")
            sides[k].pop("lo")
        b = bpg.get(pid)
        g = geg.get(pid)
        det = dict(pair_id=pid, family=j["family"], family_name=FAMNAME.get(j["family"], j["family"]), A=sides["A"], B=sides["B"],
                   status=r4["status"], rfam=Rm, star3d=S, structure=f"structures/{pid}.pdb" if S else "",
                   base_pairs=b[["annotator", "side", "i", "j", "cls", "letters", "type", "status", "rfam_same_class", "star3d_same_class", "joint", "residues_differing", "rfam_target_letters", "star3d_target_letters"]].fillna("").values.tolist() if b is not None else [],
                   differing=int(float(r4.get("differing") or 0)), differing_no_shared_residue=int(float(r4.get("differing_no_shared_residue") or 0)),
                   geometry=g[["side", "residue", "rfam_partner", "star3d_partner", "c1_dist_rfam", "c1_dist_star3d", "closer"]].values.tolist() if g is not None else [])
        json.dump(det, open(os.path.join(SITE, "data", "pairs", pid + ".json"), "w"), separators=(",", ":"))
        index.append(dict(id=pid, fam=j["family"], fn=FAMNAME.get(j["family"], ""), a=sides["A"]["chain"], b=sides["B"]["chain"],
                          sa=sides["A"]["species"], sb=sides["B"]["species"], st=r4["status"],
                          rf=int(r4["rfam_matchings"]), s3=int(r4["star3d_matchings"]),
                          cons=int(float(r4.get("consistent") or 0)), dif=int(float(r4.get("differing") or 0)), nos=int(float(r4.get("differing_no_shared_residue") or 0)), dis=float(r4.get("disagreement_rate") or 0) if r4["status"] == "ok" else None))
    json.dump(index, open(os.path.join(SITE, "data", "pairs_index.json"), "w"), separators=(",", ":"))

    summ = json.load(open(R("r4", "summary.json")))
    funnel = json.load(open(R("r2", "funnel_figure.json")))
    mt = json.load(open(R("r4", "metrics.json")))
    bps = {}   # base pairs whose two residues are matched by both methods (metrics.json)
    for ann, d in mt["base_pairs"].items():
        for t in ("canonical", "noncanonical"):
            x, c = d[t]["at_disagreement"]["all"], d[t]["consistent"]
            bps[f"{ann}|{t}"] = dict(n=x["n"], rfam=x["kept_rfam_pct"], star3d=x["kept_star3d_pct"], rate_b=d[t]["rate_b_at_disagreement_pct"],
                                     consistent_n=c["n"], consistent_kept=c["conserved_pct"], substituted=c["substituted_pct_of_conserved"])
        bps[f"{ann}|rate_a"] = d["rate_a_noncanonical_pct"]
    fams = collections.defaultdict(lambda: collections.Counter())
    for p in index:
        f = fams[p["fam"]]
        f["pairs"] += 1
        if p["st"] == "ok":
            f["aligned"] += 1
            f["rfam"] += p["rf"]
            f["star3d"] += p["s3"]
            f["cons"] += p["cons"]
            f["dif"] += p["dif"]
            f["nos"] += p["nos"]
            f["union"] += p["rf"] + p["s3"] - p["cons"]
    famrows = [dict(id=k, name=FAMNAME.get(k, k), **v) for k, v in sorted(fams.items(), key=lambda kv: -kv[1]["pairs"])]
    json.dump(dict(summary=summ, metrics=mt, funnel=funnel, basepairs=bps, families=famrows,
                   figures=[dict(file=f, title=t, caption=c) for f, t, c in CAPTIONS]),
              open(os.path.join(SITE, "data", "site.json"), "w"), indent=1)
    shutil.copy2(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_site_index.html"), os.path.join(SITE, "index.html"))
    print("pairs", len(index), "site", SITE)


if __name__ == "__main__":
    main()
