"""Realign R9: why the disagreement rate differs from the earlier project (RfamAlign3D, 18.6%).

Two things changed between the projects, and they are separated here:
  definition  earlier: per nucleotide of RNA A ("assessable nucleotides placed differently": different partner, Rfam
              only, STAR3D only) / assessable nucleotides of RNA A;
              now: differing / (consistent + differing) residue correspondences (= 1 - Jaccard; both RNAs counted).
  dataset     the pairs compared (selection rules of the new methods).
Every rate is computed with both definitions on both datasets from the comparison files of each project
(earlier: outputs/04_comparison/step2_r8; now: outputs_realign/r4). STAR3D default parameters in both projects.

Further breakdowns: path from the earlier to the current dataset (pairs removed, same sequence pairs with other
structures, pairs added), families, kinds of differing correspondence, STAR3D coverage, stack-poor chains (helices of
>= 3 bp in the STAR3D input, fewer than 75% of the family median), chains contributing most, examples.
Output: outputs_realign/r9/{disagreement_change.json, family_change.tsv, chain_contributions.tsv, pair_path.tsv}
"""
import collections
import csv
import gzip
import json
import os
import statistics

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OLD = os.path.join(ROOT, "outputs", "04_comparison", "step2_r8")
SNAP = os.path.join(ROOT, "outputs", "02_structure_preparation", "snapshots", "step2_r8")
OLDPRE = os.path.join(ROOT, "outputs", "03_star3d", "step2_r8", "returned", "preprocess")
NEW = os.path.join(ROOT, "outputs_realign")
OUT = os.path.join(NEW, "r9")


def rd(p):
    op = gzip.open(p, "rt") if p.endswith(".gz") else open(p, newline="")
    with op as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pct(n, d):
    return round(100 * n / d, 1) if d else None


def rate(ps):
    c, d = sum(p["cons"] for p in ps), sum(p["dif"] for p in ps)
    return pct(d, c + d)


def stacks(ct):
    """Helices of >= 3 consecutive base pairs (i,j),(i+1,j-1),... in a STAR3D .npk.ct file."""
    pair = {}
    for line in open(ct).read().splitlines()[1:]:
        x = line.split()
        if len(x) >= 5 and int(x[4]) > int(x[0]):
            pair[int(x[0])] = int(x[4])
    n, seen = 0, set()
    for i in sorted(pair):
        if i in seen:
            continue
        k = 0
        while pair.get(i + k) == pair[i] - k:
            seen.add(i + k)
            k += 1
        n += k >= 3
    return n


def main():
    os.makedirs(OUT, exist_ok=True)
    # ---------------- earlier project
    frozen = {r["pair_id"]: r for r in rd(os.path.join(SNAP, "pairs_frozen.tsv"))}
    review = {r["candidate_id"]: r for r in rd(os.path.join(SNAP, "chain_review.tsv"))}
    old = []
    for r in rd(os.path.join(OLD, "pair_scores.tsv")):
        f = frozen[r["pair_id"]]
        old.append(dict(pair_id=r["pair_id"], family=r["family"], cons=int(r["shared_edges"]),
                        dif=int(r["rfam_only_edges"]) + int(r["star3d_only_edges"]),
                        cov=int(r["star3d_edges"]) / int(r["rfam_edges"]), qa=f["query_candidate"], qb=f["target_candidate"],
                        seq=(r["family"],) + tuple(sorted((f["query_seed_row"], f["target_seed_row"]))),
                        chains=tuple(sorted((f["query_pdb_chain"], f["target_pdb_chain"]))),
                        sid=[(f["query_stem"].lower(), f["query_chain"]), (f["target_stem"].lower(), f["target_chain"])]))
    # per-nucleotide view of RNA A, earlier definition (assessable nucleotides only)
    nuc_old = collections.Counter()
    for r in rd(os.path.join(OLD, "residue_comparisons.tsv.gz")):
        if r["side"] != "A" or r["category"] == "neither":
            continue
        if r["category"] == "same_partner":
            nuc_old["same"] += 1
        elif r["category"] == "different_partner":
            nuc_old["different_partner" if r["scored_different"] == "yes" else "not_assessable"] += 1
        else:  # rfam_only / star3d_only: assessable when every endpoint has coordinates
            nuc_old[r["category"] if r["coords"] == "yes" and r.get("rfam_partner_coords", "yes") in ("yes", "") else "not_assessable"] += 1
    # kinds of differing correspondence, earlier project (assessable correspondences)
    kinds_old = collections.Counter()
    edges = collections.defaultdict(lambda: {"rfam": set(), "star3d": set()})
    for e in rd(os.path.join(OLD, "alignment_edges.tsv.gz")):
        if e["assessable"] == "yes":
            edges[e["pair_id"]][e["method"]].add((e["a_unit"], e["b_unit"]))
    for pid, m in edges.items():
        for meth, other in (("rfam", "star3d"), ("star3d", "rfam")):
            oa = {a for a, _ in m[other]}
            ob = {b for _, b in m[other]}
            for a, b in m[meth] - m[other]:
                kinds_old["conflict_AB" if a in oa and b in ob else "conflict_A" if a in oa else "conflict_B" if b in ob else "unmatched_other"] += 1
        kinds_old["consistent"] += len(m["rfam"] & m["star3d"])

    # ---------------- current project
    jobs = {(j["query_candidate"], j["target_candidate"]): j for j in rd(os.path.join(NEW, "r3", "jobs.tsv"))}
    r4 = {r["pair_id"]: r for r in rd(os.path.join(NEW, "r4", "pairs.tsv"))}
    staged = {r["candidate_id"]: r for r in rd(os.path.join(NEW, "r2", "staged.tsv"))}
    cand = {r["candidate_id"]: r for r in rd(os.path.join(NEW, "r2", "candidate_review.tsv"))}
    new = []
    for p in rd(os.path.join(NEW, "r2", "pairs.tsv")):
        j = jobs[(p["query_candidate"], p["target_candidate"])]
        r = r4[j["pair_id"]]
        if r["status"] != "ok":
            continue
        new.append(dict(pair_id=j["pair_id"], family=p["family"], cons=int(r["consistent"]), dif=int(r["differing"]),
                        cov=int(r["star3d_matchings"]) / int(r["rfam_matchings"]), qa=p["query_candidate"], qb=p["target_candidate"],
                        seq=(p["family"],) + tuple(sorted((p["query_seed_row"], p["target_seed_row"]))),
                        chains=tuple(sorted((p["query_pdb_chain"], p["target_pdb_chain"]))),
                        sid=[(staged[c]["star3d_id"], staged[c]["staged_chain"]) for c in (p["query_candidate"], p["target_candidate"])],
                        nos=int(r["differing_no_shared_residue"]), sh=int(r["differing_shared_residue"])))
    # per-nucleotide view of RNA A on the current data (earlier definition)
    ra, sa = collections.defaultdict(set), collections.defaultdict(set)
    for m in rd(os.path.join(NEW, "r4", "inconsistent_matchings.tsv.gz")):
        (ra if m["method_only"] == "Rfam" else sa)[m["pair_id"]].add(m["a"])
    nuc_new = collections.Counter()
    for p in new:
        x, y = ra[p["pair_id"]], sa[p["pair_id"]]
        nuc_new.update(same=p["cons"], different_partner=len(x & y), rfam_only=len(x - y), star3d_only=len(y - x))
    kinds_new = json.load(open(os.path.join(NEW, "r4", "metrics.json")))["categories"]

    def nucrate(c):
        d = c["different_partner"] + c["rfam_only"] + c["star3d_only"]
        return dict(placed_differently=d, assessable=d + c["same"], pct=pct(d, d + c["same"]),
                    different_partner=c["different_partner"], rfam_only=c["rfam_only"], star3d_only=c["star3d_only"])

    out = dict(two_by_two=dict(
        earlier_data=dict(pairs=len(old), per_nucleotide=nucrate(nuc_old), correspondences=dict(
            consistent=sum(p["cons"] for p in old), differing=sum(p["dif"] for p in old), pct=rate(old))),
        current_data=dict(pairs=len(new), per_nucleotide=nucrate(nuc_new), correspondences=dict(
            consistent=sum(p["cons"] for p in new), differing=sum(p["dif"] for p in new), pct=rate(new)))))
    out["kinds"] = dict(earlier=dict(kinds_old), current=kinds_new)

    # ---------------- path from the earlier to the current dataset
    so, sn = {p["seq"] for p in old}, {p["seq"] for p in new}
    shared = so & sn
    o_sh = [p for p in old if p["seq"] in shared]
    n_sh = [p for p in new if p["seq"] in shared]
    n_by = {p["seq"]: p for p in n_sh}
    same_str = [p for p in o_sh if n_by[p["seq"]]["chains"] == p["chains"]]
    other_o = [p for p in o_sh if n_by[p["seq"]]["chains"] != p["chains"]]
    other_n = [n_by[p["seq"]] for p in other_o]
    removed = [p for p in old if p["seq"] not in sn]
    added = [p for p in new if p["seq"] not in so]

    def why(c):
        e = cand.get(c, {}).get("exclusion", "not a candidate")
        return e or "eligible"
    rem_reason = collections.Counter()
    for p in removed:
        w = sorted({why(p["qa"]), why(p["qb"])} - {"eligible"})
        rem_reason[" + ".join(w) if w else "both chains eligible; sequence pair not formed"] += 1
    oth_reason = collections.Counter()
    for p in other_o:
        w = sorted({why(p["qa"]), why(p["qb"])} - {"eligible"})
        oth_reason[" + ".join(w) if w else "earlier structures still eligible; another combination ranks first now"] += 1
    fam = lambda ps: dict(collections.Counter(p["family"] for p in ps))  # noqa: E731
    out["path"] = dict(
        s0_earlier_per_nucleotide=out["two_by_two"]["earlier_data"]["per_nucleotide"]["pct"],
        s1_earlier_correspondences=rate(old),
        s2_earlier_pairs_kept=dict(pairs=len(o_sh), pct=rate(o_sh)),
        removed=dict(pairs=len(removed), pct=rate(removed), families=fam(removed), reasons=dict(rem_reason)),
        same_structures=dict(pairs=len(same_str), pct_earlier=rate(same_str), pct_current=rate([n_by[p["seq"]] for p in same_str])),
        other_structures=dict(pairs=len(other_o), pct_earlier=rate(other_o), pct_current=rate(other_n), families=fam(other_o),
                              reasons=dict(oth_reason)),
        s3_same_sequence_pairs_current=dict(pairs=len(n_sh), pct=rate(n_sh)),
        added=dict(pairs=len(added), pct=rate(added), families=fam(added),
                   by_family={f: dict(pairs=len(ps), pct=rate(ps), differing=sum(p["dif"] for p in ps))
                              for f, ps in sorted(collections.defaultdict(list, {k: [p for p in added if p["family"] == k] for k in fam(added)}).items())}),
        s4_current=rate(new))
    # tRNA in the earlier dataset: pairs with / without a modified nucleotide in a chain
    def modified(c):
        return review.get(c, {}).get("modified_residues", "") not in ("", "0", "[]")
    t = [p for p in old if p["family"] == "RF00005"]
    tm = [p for p in t if modified(p["qa"]) or modified(p["qb"])]
    out["earlier_trna_modified"] = dict(with_modified=dict(pairs=len(tm), pct=rate(tm)),
                                        without=dict(pairs=len(t) - len(tm), pct=rate([p for p in t if p not in tm])))

    # ---------------- families
    fams = sorted({p["family"] for p in old} | {p["family"] for p in new})
    frows = []
    for f in fams:
        a = [p for p in old if p["family"] == f]
        b = [p for p in new if p["family"] == f]
        frows.append(dict(family=f, earlier_pairs=len(a), earlier_pct=rate(a) if a else "", earlier_differing=sum(p["dif"] for p in a),
                          current_pairs=len(b), current_pct=rate(b) if b else "", current_differing=sum(p["dif"] for p in b)))
    out["families"] = frows

    # ---------------- STAR3D coverage
    def cov(ps):
        hi = [p for p in ps if p["cov"] >= 0.9]
        lo = [p for p in ps if p["cov"] < 0.9]
        return dict(ge_0_9=dict(pairs=len(hi), pct=rate(hi)), lt_0_9=dict(pairs=len(lo), pct=rate(lo),
                    share_of_differing=pct(sum(p["dif"] for p in lo), sum(p["dif"] for p in ps))))
    out["coverage"] = dict(earlier=cov(old), current=cov(new))

    # ---------------- stack-poor chains (STAR3D input: helices of >= 3 bp)
    def ct_old(sid, ch):
        hits = [d for d in os.listdir(OLDPRE) if d.startswith(f"{sid}__{ch}__")]
        return os.path.join(OLDPRE, hits[0], "STAR3D_struct_info", f"{sid}_{ch}.npk.ct") if hits else None

    def ct_new(sid, ch):
        return os.path.join(NEW, "r3", "returned", "pre", sid, "STAR3D_struct_info", f"{sid}_{ch}.npk.ct")

    def stack_view(ps, ctf):
        n = {}
        for p in ps:
            for s in p["sid"]:
                if s not in n:
                    f = ctf(*s)
                    n[s] = stacks(f) if f and os.path.exists(f) else None
        med = {}
        for f in {p["family"] for p in ps}:
            v = [n[s] for p in ps if p["family"] == f for s in p["sid"] if n[s] is not None]
            med[f] = statistics.median(v) if v else 0
        poor = lambda p: any(n[s] is not None and n[s] < 0.75 * med[p["family"]] for s in p["sid"])  # noqa: E731
        a = [p for p in ps if not poor(p)]
        b = [p for p in ps if poor(p)]
        chains = sorted({s for p in b for s in p["sid"] if n[s] is not None and n[s] < 0.75 * med[p["family"]]})
        return dict(adequate=dict(pairs=len(a), pct=rate(a)), with_stack_poor_chain=dict(pairs=len(b), pct=rate(b)),
                    stack_poor_chains=len(chains), family_median_stacks=med)
    out["stacks"] = dict(earlier=stack_view(old, ct_old), current=stack_view(new, ct_new))

    # ---------------- chains contributing most (current), and their earlier counterparts
    def contrib(ps):
        c = collections.defaultdict(lambda: dict(pairs=0, cons=0, dif=0))
        for p in ps:
            for ch in p["chains"]:
                c[(p["family"], ch)]["pairs"] += 1
                c[(p["family"], ch)]["cons"] += p["cons"]
                c[(p["family"], ch)]["dif"] += p["dif"]
        return c
    cn, co = contrib(new), contrib(old)
    crow = []
    for (f, ch), v in sorted(cn.items(), key=lambda kv: -kv[1]["dif"]):
        o = co.get((f, ch), dict(pairs=0, cons=0, dif=0))
        crow.append(dict(family=f, chain=ch, current_pairs=v["pairs"], current_pct=pct(v["dif"], v["cons"] + v["dif"]),
                         earlier_pairs=o["pairs"], earlier_pct=pct(o["dif"], o["cons"] + o["dif"]) if o["pairs"] else ""))
    # earlier genome check of the chains in the current pairs (wild-type evidence; informational)
    gnf = collections.Counter()
    gcands = set()
    for p in new:
        for c in (p["qa"], p["qb"]):
            if c not in gcands:
                gcands.add(c)
                rv = review.get(c)
                gnf[(rv["decision"] + " / " + rv["reason"]) if rv else "not reviewed in the earlier project"] += 1
    flag = {c for c in gcands if review.get(c, {}).get("reason") == "GENOME_NOT_FOUND"}
    fl = [p for p in new if p["qa"] in flag or p["qb"] in flag]
    out["earlier_genome_check"] = dict(chains=dict(gnf), pairs_with_genome_not_found_chain=dict(pairs=len(fl), pct=rate(fl)),
                                       pairs_without=dict(pairs=len(new) - len(fl), pct=rate([p for p in new if p not in fl])))
    sam = [p for p in new if p["family"] == "RF00162"]
    out["without_family"] = {f: rate([p for p in new if p["family"] != f]) for f in ("RF00162", "RF00023")}
    out["without_sam_i_and_tmrna"] = rate([p for p in new if p["family"] not in ("RF00162", "RF00023")])
    out["sam_i"] = dict(pairs=len(sam), consistent=sum(p["cons"] for p in sam), differing=sum(p["dif"] for p in sam),
                        coverage_median=round(statistics.median(p["cov"] for p in sam), 3))
    # mitochondrial tRNAs in the tRNA family (entity description of the PDB entry), both projects
    def mito(c, tab):
        return "mitochond" in tab.get(c, {}).get("doc_description", "").lower()
    mt = {}
    for lab, ps, tab in (("earlier", old, review), ("current", new, cand)):
        t = [p for p in ps if p["family"] == "RF00005"]
        m = [p for p in t if mito(p["qa"], tab) or mito(p["qb"], tab)]
        mt[lab] = dict(with_mitochondrial=dict(pairs=len(m), pct=rate(m)), other_trna=dict(pairs=len(t) - len(m), pct=rate([p for p in t if p not in m])),
                       chains=sorted({tab[c]["pdb_id"] + " " + tab[c]["auth_chain"] for p in m for c in (p["qa"], p["qb"]) if mito(c, tab)}))
    out["mitochondrial_trna"] = mt
    # sensitivity of the overall rate (current data) to the groups discussed in the report
    is_mito = lambda p: p["family"] == "RF00005" and (mito(p["qa"], cand) or mito(p["qb"], cand))  # noqa: E731
    out["sensitivity"] = {lab: dict(pairs=len(ps), pct=rate(ps)) for lab, ps in (
        ("all", new),
        ("without SAM-I", [p for p in new if p["family"] != "RF00162"]),
        ("without mitochondrial tRNA pairs", [p for p in new if not is_mito(p)]),
        ("without SAM-I and mitochondrial tRNA pairs", [p for p in new if p["family"] != "RF00162" and not is_mito(p)]),
        ("without SAM-I, mitochondrial tRNA pairs; STAR3D coverage >= 90%", [p for p in new if p["family"] != "RF00162" and not is_mito(p) and p["cov"] >= 0.9]))}
    out["sensitivity_earlier"] = {lab: dict(pairs=len(ps), pct=rate(ps)) for lab, ps in (
        ("all", old),
        ("without mitochondrial tRNA pairs", [p for p in old if not (p["family"] == "RF00005" and (mito(p["qa"], review) or mito(p["qb"], review)))]))}

    # ---------------- write
    json.dump(out, open(os.path.join(OUT, "disagreement_change.json"), "w"), indent=1)
    for name, rows in (("family_change.tsv", frows), ("chain_contributions.tsv", crow)):
        with open(os.path.join(OUT, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    path_rows = ([dict(group="removed", pair_id=p["pair_id"], family=p["family"], earlier_pct=pct(p["dif"], p["cons"] + p["dif"]), current_pair="", current_pct="",
                       reason=" + ".join(sorted({why(p["qa"]), why(p["qb"])} - {"eligible"})) or "both chains eligible") for p in removed] +
                 [dict(group="same_structures", pair_id=p["pair_id"], family=p["family"], earlier_pct=pct(p["dif"], p["cons"] + p["dif"]),
                       current_pair=n_by[p["seq"]]["pair_id"], current_pct=pct(n_by[p["seq"]]["dif"], n_by[p["seq"]]["cons"] + n_by[p["seq"]]["dif"]), reason="") for p in same_str] +
                 [dict(group="other_structures", pair_id=p["pair_id"], family=p["family"], earlier_pct=pct(p["dif"], p["cons"] + p["dif"]),
                       current_pair=n_by[p["seq"]]["pair_id"], current_pct=pct(n_by[p["seq"]]["dif"], n_by[p["seq"]]["cons"] + n_by[p["seq"]]["dif"]),
                       reason=" + ".join(sorted({why(p["qa"]), why(p["qb"])} - {"eligible"})) or "earlier structures still eligible") for p in other_o] +
                 [dict(group="added", pair_id="", family=p["family"], earlier_pct="", current_pair=p["pair_id"], current_pct=pct(p["dif"], p["cons"] + p["dif"]), reason="") for p in added])
    with open(os.path.join(OUT, "pair_path.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(path_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(path_rows)
    print(json.dumps({k: out[k] for k in ("two_by_two", "path", "coverage", "stacks", "earlier_trna_modified", "without_family", "without_sam_i_and_tmrna", "sam_i")}, indent=1))


if __name__ == "__main__":
    main()
