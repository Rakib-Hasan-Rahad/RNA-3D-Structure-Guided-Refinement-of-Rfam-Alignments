"""Realign R10: results browser (layout of the earlier project's results explorer) for both STAR3D parameter sets:
default (minimum stack size 3; main results) and minimum stack size 2 (supplementary). The methodology site is bundled
in methodology/ and linked from every methods step.

Every number shown is read from, or recomputed and checked against, the project outputs of each parameter set:
  default  alignments outputs_realign/r3/aln, comparison outputs_realign/r4, figures outputs_realign/r6/figures,
           run record outputs_realign/r3/returned/align_results.json
  s2       alignments outputs_realign/min_stack_2/r3_aln, comparison outputs_realign/min_stack_2/r4, figures
           outputs_realign/min_stack_2/figures, run record outputs_realign/min_stack_2/run_records/fresh_20261202
Checks (written to data/<set>/verification.json; the build stops if one fails):
  - the alignment header states the minimum stack size of its set; every pair's status agrees with the run record;
  - consistent / differing / differing with and without a shared residue, recomputed from the exported Rfam and STAR3D
    correspondences, equal outputs_realign/<set>/r4/pairs.tsv for every pair;
  - the RMSD recomputed from the superposed coordinates (.aln.pdb) with STAR3D's own residue representation (centroid of
    C3', C4', C5', O3', O5', P) equals the RMSD STAR3D reports (to its 0.01 A rounding): the 3D view is STAR3D's superposition;
  - C1'-C1' distances recomputed here equal r4 geometry.tsv (STAR3D frame) for every differently matched residue.
Per pair (data/<set>/pairs/<pair>.json): residues, both alignments, per-residue outcome for RNA A and B, disagreement
regions, RMSD and distances, all base pairs (FR3D, MC-Annotate) with whether each alignment keeps them, C1' coordinates
for the 3D view. Correction example: a candidate realignment of one seed row derived from the STAR3D alignment.
Output: outputs_realign/results_browser/ (serve: python3 -m http.server --directory outputs_realign/results_browser)
"""
import collections
import csv
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import statistics
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import r7_results_site as R7  # noqa: E402  (figure captions, family names)
import r4c_evaluation as EV  # noqa: E402  (verdict rules of the systematic evaluation)

P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
R = lambda *a: P("outputs_realign", *a)  # noqa: E731
OUT = R("results_browser")
MAXCOPY = 25 * 1024 * 1024
AT6 = {"C3'", "C4'", "C5'", "O3'", "O5'", "P"}
SETS = {
    "default": dict(label="STAR3D default parameters (minimum stack size 3)", short="Default", stack=3,
                    aln=R("r3", "aln"), r4=R("r4"), fig=R("r6", "figures"), run=R("r3", "returned", "align_results.json")),
    "s2": dict(label="STAR3D minimum stack size 2 (other parameters default)", short="Stack size 2", stack=2,
               aln=R("min_stack_2", "r3_aln"), r4=R("min_stack_2", "r4"), fig=R("min_stack_2", "figures"),
               run=R("min_stack_2", "run_records", "fresh_20261202", "align_results.json")),
}
CASE = "RF00001__rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t_Bu_3_116"

STEPS = [
    ("s0", "0", "Data sources and software",
     "Rfam 15.1 seed alignments; PDB entries (mmCIF) and the wwPDB sequence snapshot of 7 Nov 2026; NCBI taxonomy; STAR3D v1.2 "
     "(with its MC-Annotate preprocessing); FR3D (fr3d-python, pinned commit). Every input has a recorded checksum."),
    ("s1", "1", "Rfam seed alignment inventory",
     "Every seed sequence of every Rfam family, gapped and ungapped, with the consensus secondary structure and the PDB chains "
     "Rfam itself names for the family."),
    ("s2", "2", "Identification of Rfam sequences with 3D structures",
     "A PDB RNA chain region must be identical to an Rfam seed sequence, letter for letter or through IUPAC ambiguity codes "
     "(used only where no row matches letter for letter, and only if unique). The region is assigned to the seed row identical "
     "to its whole length; several such rows are accepted only when Rfam aligns them identically. The match must be confirmed "
     "in the mmCIF entry and the region must have coordinates."),
    ("s3", "3", "Selection of wild-type RNAs",
     "Engineered RNAs are removed: entities documenting a mutation or construct change, synthetic or placeholder seed "
     "sequences, and residues without a defined base (abasic sites). Natural flanks outside the identical region are removed, "
     "not excluded."),
    ("s4", "4", "Selection of complete, unmodified regions",
     "No modified nucleotide and no residue without coordinates inside the region; the species must be known. No resolution "
     "or length cutoff."),
    ("s5", "5", "Pair formation",
     "Pairs within a family: different sequences, different species, different PDB entries. One structure pair per sequence "
     "pair: the combination with the best (lowest) worse resolution, then the best summed resolution."),
    ("s6", "6", "Structure preparation",
     "First model and first alternate conformation; only the residues of the region are written, coordinates and author "
     "numbering unchanged."),
    ("s7", "7", "Pairwise structural alignment",
     "One STAR3D v1.2 run per pair with default parameters (minimum stack size 3, RMSD cutoff 4.0 Å); the same pairs were also "
     "run with minimum stack size 2 (supplementary; switch at the top of the page). STAR3D superposes the two structures on the "
     "residues it aligns; a pair it cannot align (no similar stacks) is reported, not counted as disagreement."),
    ("s8", "8", "Comparison of Rfam and STAR3D alignments",
     "Correspondences: Rfam, residues in the same seed column; STAR3D, its residue mapping. Consistent = made by both; "
     "differing = made by one only (Rfam only or STAR3D only). <b>Disagreement = differing / (consistent + differing)</b>. Every discrepancy "
     "is then evaluated by two complementary criteria: spatial proximity of the aligned nucleotides (C1′ distance to each "
     "proposed partner in a superposition fitted on the correspondences both methods share; the closer partner is supported) and "
     "conservation of their base pairs (FR3D; same Leontis–Westhof class), combined into one verdict per residue with two different "
     "partners; residues aligned by one method only have no alternative partner and are described, not judged."),
]
LIMITATIONS = [
    "Neither alignment is ground truth: a difference is a candidate for investigation, not an error of either method.",
    "RNAs are reused across pairs, and tRNA and 5S rRNA dominate the dataset; pooled counts are not independent samples.",
    "Where STAR3D aligns only part of the molecule (coverage below 90%), every Rfam correspondence it does not make counts as "
    "differing; the disagreement of these pairs mainly reflects STAR3D's coverage.",
    "SAM-I riboswitch: the 15 pairs pair one <i>B. subtilis</i> structure with 15 <i>Caldanaerobacter</i> sequences that differ "
    "from each other at 1–7 positions, very probably engineered variants that Rfam imported as seed sequences. They pass the "
    "wild-type rules (identical to a seed sequence, no documented engineering) but are under review.",
    "Mitochondrial tRNAs (6ZM6 B, 8Z1G T) belong to the tRNA family but have shortened or missing D and T arms; their pairs "
    "with other tRNAs show real structural divergence.",
    "There is no resolution cutoff: one tmRNA structure is a 13 Å cryo-EM model.",
    "The structures used for a sequence are chosen by resolution, which does not guarantee a typical or complete fold.",
    "STAR3D's own superposition is fitted on STAR3D's correspondences and favours them (STAR3D partner closer for 77.9% of "
    "decided residues, against 61.8% in a superposition fitted on the shared correspondences); verdicts therefore use the "
    "shared superposition, which does not exist for pairs with fewer than 3 shared correspondences (e.g. SAM-I).",
    "The two criteria often disagree (they agree for 61% of residues where both decide); a correction should rest on both.",
]


def rd(p):
    op = gzip.open(p, "rt") if p.endswith(".gz") else open(p, newline="")
    with op as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def parse_aln(p):
    L = open(p).read().splitlines()
    g = lambda k: next((l.split(":", 1)[1].strip() for l in L if l.startswith(k)), "")  # noqa: E731
    pairs = [[x.split(":", 1)[1] for x in l.strip().split("<->")] for l in L if "<->" in l and not l.startswith("#")]
    return dict(stack=int(g("#Minimum stack size")), rmsd=float(g("#Alignment RMSD").rstrip("A")),
                n=int(g("#Aligned nucleotide")), pairs=pairs)


def parse_sup(p):
    """STAR3D superposition: model 1 = RNA A (rotated), model 2 = RNA B; residue id = number + insertion code."""
    m, c1, six = 0, ({}, {}), ({}, {})
    for l in open(p):
        if l.startswith("MODEL"):
            m = int(l.split()[1]) - 1
        elif l.startswith(("ATOM", "HETATM")):
            rid, at = l[22:26].strip() + l[26].strip(), l[12:16].strip()
            xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
            if at == "C1'":
                c1[m][rid] = xyz
            if at in AT6:
                six[m].setdefault(rid, []).append(xyz)
    cen = tuple({k: tuple(sum(v[i] for v in L) / len(L) for i in range(3)) for k, L in six[m].items()} for m in (0, 1))
    return c1, cen


def dist(p, q):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(p, q))) if p and q else None


def rmsd(pairs, X):
    d = [dist(X[0].get(a), X[1].get(b)) for a, b in pairs]
    d = [x for x in d if x is not None]
    return round(math.sqrt(sum(x * x for x in d) / len(d)), 2) if d else None


def kinds(rf, s3):
    """Classify each correspondence made by one method only (as r4_analysis.py)."""
    RA, RB, SA, SB = (dict(rf), {b: a for a, b in rf}, dict(s3), {b: a for a, b in s3})
    rs, ss = set(map(tuple, rf)), set(map(tuple, s3))
    c = collections.Counter(consistent=len(rs & ss))
    out = []
    for meth, mine, oA, oB in (("Rfam", rs - ss, SA, SB), ("STAR3D", ss - rs, RA, RB)):
        for a, b in sorted(mine):
            k = "conflict_AB" if a in oA and b in oB else "conflict_A" if a in oA else "conflict_B" if b in oB else "unmatched_other"
            c[k] += 1
            out.append([meth, a, b, k])
    return c, out


def ss_pairs(ss):
    st, pc = collections.defaultdict(list), {}
    op, cl = "<([{", ">)]}"
    for i, ch in enumerate(ss):
        if ch in op:
            st[op.index(ch)].append(i)
        elif ch in cl and st[cl.index(ch)]:
            j = st[cl.index(ch)].pop()
            pc[i], pc[j] = j, i
    return pc


def main():
    for s in SETS.values():
        for k in ("aln", "r4", "fig", "run"):
            assert os.path.exists(s[k]), f"missing {s[k]}"
    if os.path.exists(OUT):
        shutil.rmtree(OUT)
    os.makedirs(OUT)
    shutil.copy2(os.path.join(HERE, "results_browser_index.html"), os.path.join(OUT, "index.html"))
    os.makedirs(os.path.join(OUT, "lib"))
    shutil.copy2(R7.V1LIB, os.path.join(OUT, "lib", "3Dmol-min.js"))

    # ---------------- shared inputs (selection, residues, seed rows, consensus structures)
    el = {r["candidate_id"]: r for r in rd(R("r2", "eligible_intervals.tsv"))}
    cand = {r["candidate_id"]: r for r in rd(R("r2", "candidate_review.tsv"))}
    st = {r["candidate_id"]: r for r in rd(R("r2", "staged.tsv"))}
    sel = {(r["query_candidate"], r["target_candidate"]): r for r in rd(R("r2", "pairs.tsv"))}
    jobs = [j for j in rd(R("r3", "jobs.tsv")) if (j["query_candidate"], j["target_candidate"]) in sel]
    rows, sscons, cur = {}, {}, None
    with gzip.open(P("outputs", "01_inventory", "seed_rows.jsonl.gz"), "rt") as f:
        for line in f:
            r = json.loads(line)
            rows[(r["family"], r["seed_row_id"])] = r["original_gapped_sequence"]
    with gzip.open(P("inputs", "rfam", "15.1", "Rfam.seed.gz"), "rt", encoding="latin-1") as f:
        fams = {j["family"] for j in jobs}
        for line in f:
            if line.startswith("#=GF AC"):
                cur = line.split()[2]
            elif line.startswith("#=GC SS_cons") and cur in fams:
                sscons[cur] = line.split()[2]
    funnel = json.load(open(R("r2", "funnel_figure.json")))
    sides0 = {}
    for j in jobs:
        for k, cid in (("A", j["query_candidate"]), ("B", j["target_candidate"])):
            if cid in sides0:
                continue
            e = el[cid]
            conv = rd(R("r2", "inputs_star3d", st[cid]["stem"] + ".conversion.tsv"))
            sides0[cid] = dict(chain=f"{e['pdb_id']} {e['auth_chain']}", pdb=e["pdb_id"], species=e["species_name"],
                               resolution=e["resolution"], method=e["method"], seed_row=e["seed_row_id"], region=e["seqres_interval"],
                               description=cand[cid]["doc_description"], residues=[[c["auth_seq_num"] + c["auth_ins_code"], c["comp_id"]] for c in conv])
    mito = lambda c: "mitochond" in cand[c]["doc_description"].lower()  # noqa: E731

    meta = dict(sets={k: dict(label=v["label"], short=v["short"], stack=v["stack"]) for k, v in SETS.items()}, default="default")
    for key, S in SETS.items():
        D = os.path.join(OUT, "data", key)
        for d in ("pairs", "structures", "alignments", "figures"):
            os.makedirs(os.path.join(D, d))
        res = {r["pair_id"]: r for r in rd(os.path.join(S["r4"], "pairs.tsv"))}
        run = {r["pair_id"]: r for r in json.load(open(S["run"]))}
        bp = pd.read_csv(os.path.join(S["r4"], "base_pairs.tsv.gz"), sep="\t", dtype=str).fillna("")
        geo = pd.read_csv(os.path.join(S["r4"], "geometry.tsv.gz"), sep="\t", dtype=str).fillna("")
        bpg, geg = dict(tuple(bp.groupby("pair_id"))), dict(tuple(geo.groupby("pair_id")))
        # systematic evaluation (r4c_evaluation.py): per residue, frame, C1' distances and the two verdicts
        evr = collections.defaultdict(dict)
        for r in rd(os.path.join(S["r4"], "evaluation_residues.tsv.gz")):
            for k, v in list(r.items()):
                if k.startswith("d_"):
                    r[k] = float(v) if v not in ("", "None") else None
                elif k.startswith("bp_") or k == "local_fit_n":
                    r[k] = int(v)
            if r["outcome"] == "different":           # verdicts only for residues with two different partners (r4c recommended)
                g, b = EV.rec_geo(r), EV.bp_verdict(r)
                c = EV.combine(g, b)
            else:                                     # aligned by one method only: described, not judged
                g, b, c = "one_method", "one_method", "not_judged"
            evr[(r["pair_id"], r["side"])][r["residue"]] = [r["unbiased_frame"], r["d_rfam_c1_unbiased"], r["d_star3d_c1_unbiased"], g, b,
                                                           c, r["bp_n_fr3d"], r["bp_rfam_fr3d"], r["bp_star3d_fr3d"]]
        ver = collections.Counter()
        problems, index = [], []
        for j in jobs:
            pid, q, t = j["pair_id"], j["query_candidate"], j["target_candidate"]
            r4, rr = res[pid], run[pid]
            A, B = sides0[q], sides0[t]
            labA, labB = [r[0] for r in A["residues"]], [r[0] for r in B["residues"]]
            ga, gb = rows[(j["family"], A["seed_row"])], rows[(j["family"], B["seed_row"])]
            rf, ua, ub = [], 0, 0
            for ca, cb in zip(ga, gb):
                if ca.isalpha() and cb.isalpha():
                    rf.append([labA[ua], labB[ub]])
                ua += ca.isalpha()
                ub += cb.isalpha()
            assert ua == len(labA) and ub == len(labB), f"seed row length differs from region: {pid}"
            det = dict(pair_id=pid, family=j["family"], family_name=R7.FAMNAME.get(j["family"], j["family"]),
                       A={k: v for k, v in A.items()}, B={k: v for k, v in B.items()}, status=r4["status"], rfam=rf, star3d=[],
                       seed=dict(A=ga, B=gb, ss_cons=sscons.get(j["family"], "")))
            # run record agrees with the comparison status
            if r4["status"] == "ok":
                ok_run = rr.get("has_aln") is True and rr.get("rc") == 0
            else:
                ok_run = rr.get("no_similar_stacks") is True and not rr.get("has_aln")
            ver["run_record_agrees"] += ok_run
            if not ok_run:
                problems.append(f"{pid}: run record {rr} vs status {r4['status']}")
            if r4["status"] == "ok":
                alnf = os.path.join(S["aln"], pid + ".aln")
                a = parse_aln(alnf)
                if a["stack"] != S["stack"]:
                    problems.append(f"{pid}: header stack size {a['stack']}")
                ver["header_stack_size_ok"] += a["stack"] == S["stack"]
                s3 = a["pairs"]
                c1, cen = parse_sup(alnf + ".pdb")
                rm6 = rmsd(s3, cen)
                ok_rmsd = abs(rm6 - a["rmsd"]) <= 0.0051 + 1e-9
                ver["rmsd_reproduced"] += ok_rmsd
                if not ok_rmsd:
                    problems.append(f"{pid}: RMSD {rm6} vs STAR3D {a['rmsd']}")
                c, kl = kinds(rf, s3)
                dif = sum(v for k, v in c.items() if k != "consistent")
                nos = c["unmatched_other"]
                ok_cnt = (c["consistent"] == int(r4["consistent"]) and dif == int(r4["differing"]) and nos == int(r4["differing_no_shared_residue"])
                          and len(rf) == int(r4["rfam_matchings"]) and len(s3) == int(r4["star3d_matchings"]))
                ver["counts_reproduced"] += ok_cnt
                if not ok_cnt:
                    problems.append(f"{pid}: counts {dict(c)} vs r4 {r4}")
                RA, SA = dict(rf), dict(s3)
                RB, SB = {b: x for x, b in rf}, {b: x for x, b in s3}
                rs = set(map(tuple, rf)) & set(map(tuple, s3))

                def outcome(x, M1, M2):
                    p1, p2 = M1.get(x), M2.get(x)
                    return "neither" if p1 is None and p2 is None else "same" if p1 == p2 else "rfam_only" if p2 is None else "star3d_only" if p1 is None else "different"
                resA = []
                for x, base in A["residues"]:
                    o = outcome(x, RA, SA)
                    resA.append([x, base, RA.get(x, ""), SA.get(x, ""), o,
                                 round(dist(c1[0].get(x), c1[1].get(RA.get(x))), 2) if RA.get(x) and c1[0].get(x) and c1[1].get(RA.get(x)) else None,
                                 round(dist(c1[0].get(x), c1[1].get(SA.get(x))), 2) if SA.get(x) and c1[0].get(x) and c1[1].get(SA.get(x)) else None])
                resB = [[x, base, RB.get(x, ""), SB.get(x, ""), outcome(x, RB, SB)] for x, base in B["residues"]]
                # check distances against r4 geometry (STAR3D frame)
                g = geg.get(pid)
                if g is not None:
                    dd = {row.residue: row for row in g.itertuples() if row.side == "A"}
                    for x, _, rp, sp, o, d1, d2 in resA:
                        if x in dd and dd[x].c1_dist_rfam and d1 is not None:
                            okg = abs(float(dd[x].c1_dist_rfam) - d1) < 0.011 and abs(float(dd[x].c1_dist_star3d) - d2) < 0.011
                            ver["distances_checked"] += 1
                            ver["distances_reproduced"] += okg
                            if not okg:
                                problems.append(f"{pid} A{x}: distance {d1}/{d2} vs r4 {dd[x].c1_dist_rfam}/{dd[x].c1_dist_star3d}")
                # disagreement regions: maximal runs of RNA A residues whose two partners differ
                regs, curr = [], []
                for row in resA + [[None, "", "", "", "same", None, None]]:
                    if row[4] in ("different", "rfam_only", "star3d_only"):
                        curr.append(row)
                    elif curr:
                        off = sorted({labB.index(rw[3]) - labB.index(rw[2]) for rw in curr if rw[2] and rw[3]})
                        regs.append(dict(a=[curr[0][0], curr[-1][0]], n=len(curr), rfam=[rw[2] or "–" for rw in curr], star3d=[rw[3] or "–" for rw in curr],
                                         offsets=off, closer=collections.Counter("STAR3D" if (rw[6] or 99) < (rw[5] or 99) else "Rfam" if (rw[5] or 99) < (rw[6] or 99) else "–"
                                                                                  for rw in curr if rw[5] is not None and rw[6] is not None)))
                        curr = []
                # 3D data: C1' per residue of both models
                det.update(star3d=s3, kinds=kl, counts=dict(consistent=c["consistent"], differing=dif, differing_no_shared_residue=nos,
                                                            conflict_A=c["conflict_A"], conflict_B=c["conflict_B"], conflict_AB=c["conflict_AB"], unmatched_other=nos),
                           resA=resA, resB=resB, regions=regs,
                           rmsd=dict(star3d_reported=a["rmsd"], star3d_recomputed=rm6, c1_star3d=rmsd(s3, c1), c1_rfam=rmsd(rf, c1),
                                     c1_consistent=rmsd(sorted(rs), c1), aligned=a["n"]),
                           c1=dict(A=c1[0], B=c1[1]), structure=f"data/{key}/structures/{pid}.pdb", aln=f"data/{key}/alignments/{pid}.aln")
                shutil.copy2(alnf + ".pdb", os.path.join(D, "structures", pid + ".pdb"))
                shutil.copy2(alnf, os.path.join(D, "alignments", pid + ".aln"))
            det["evaluation"] = dict(A=evr.get((pid, "A"), {}), B=evr.get((pid, "B"), {}))
            b = bpg.get(pid)
            det["base_pairs"] = b[["annotator", "side", "i", "j", "cls", "letters", "type", "status", "rfam_same_class", "star3d_same_class",
                                   "joint", "residues_differing"]].values.tolist() if b is not None else []
            det["geometry"] = geg[pid][["side", "residue", "rfam_partner", "star3d_partner", "c1_dist_rfam", "c1_dist_star3d", "closer",
                                        "c1_dist_rfam_consensus_frame", "c1_dist_star3d_consensus_frame", "closer_consensus_frame"]].values.tolist() if pid in geg else []
            json.dump(det, open(os.path.join(D, "pairs", pid + ".json"), "w"), separators=(",", ":"))
            ok = r4["status"] == "ok"
            index.append(dict(id=pid, fam=j["family"], fn=R7.FAMNAME.get(j["family"], ""), a=A["chain"], b=B["chain"], sa=A["species"], sb=B["species"],
                              st=r4["status"], rf=int(r4["rfam_matchings"]), s3=int(r4["star3d_matchings"]) if ok else 0,
                              cons=int(r4["consistent"] or 0) if ok else 0, dif=int(r4["differing"] or 0) if ok else 0,
                              nos=int(r4["differing_no_shared_residue"] or 0) if ok else 0,
                              dis=float(r4["disagreement_rate"]) if ok else None, cov=round(int(r4["star3d_matchings"]) / int(r4["rfam_matchings"]), 3) if ok else None,
                              mito=j["family"] == "RF00005" and (mito(q) or mito(t))))
        assert not problems, "verification failed:\n" + "\n".join(problems[:20])
        json.dump(index, open(os.path.join(D, "pairs_index.json"), "w"), separators=(",", ":"))
        # ---------------- set-level data
        mt = json.load(open(os.path.join(S["r4"], "metrics.json")))
        summ = json.load(open(os.path.join(S["r4"], "summary.json")))
        bps = {}
        for ann, dd in mt["base_pairs"].items():
            for t in ("canonical", "noncanonical"):
                x, c = dd[t]["at_disagreement"]["all"], dd[t]["consistent"]
                bps[f"{ann}|{t}"] = dict(n=x["n"], rfam=x["kept_rfam_pct"], star3d=x["kept_star3d_pct"], rate_b=dd[t]["rate_b_at_disagreement_pct"],
                                         consistent_n=c["n"], consistent_kept=c["conserved_pct"], substituted=c["substituted_pct_of_conserved"],
                                         one=dd[t]["at_disagreement"]["one_residue"], two=dd[t]["at_disagreement"]["two_residues"], all=x)
            bps[f"{ann}|rate_a"] = dd["rate_a_noncanonical_pct"]
        fam = collections.defaultdict(collections.Counter)
        for p in index:
            f = fam[p["fam"]]
            f["pairs"] += 1
            if p["st"] == "ok":
                for k2, k1 in (("aligned", None), ("rfam", "rf"), ("star3d", "s3"), ("cons", "cons"), ("dif", "dif"), ("nos", "nos")):
                    f[k2] += 1 if k1 is None else p[k1]
        famrows = [dict(id=k, name=R7.FAMNAME.get(k, k), **v) for k, v in sorted(fam.items(), key=lambda kv: -kv[1]["pairs"])]
        okp = [p for p in index if p["st"] == "ok"]
        rate = lambda ps: round(100 * sum(p["dif"] for p in ps) / max(1, sum(p["dif"] + p["cons"] for p in ps)), 1)  # noqa: E731
        groups = [("all aligned pairs", okp), ("without SAM-I", [p for p in okp if p["fam"] != "RF00162"]),
                  ("without mitochondrial tRNA pairs", [p for p in okp if not p["mito"]]),
                  ("without SAM-I and mitochondrial tRNA pairs", [p for p in okp if p["fam"] != "RF00162" and not p["mito"]]),
                  ("… and STAR3D coverage ≥ 90%", [p for p in okp if p["fam"] != "RF00162" and not p["mito"] and p["cov"] >= 0.9])]
        sens = [dict(label=l, pairs=len(ps), pct=rate(ps)) for l, ps in groups]
        assert sens[0]["pct"] == mt["all"]["disagreement_pct"], "overall rate differs from metrics.json"
        sam = [p for p in okp if p["fam"] == "RF00162"]
        mt_ = [p for p in okp if p["mito"]]
        notes = dict(sam_i=dict(pairs=len(sam), pct=rate(sam), cov=round(statistics.median(p["cov"] for p in sam), 2) if sam else None),
                     mito=dict(pairs=len(mt_), pct=rate(mt_), other_trna=rate([p for p in okp if p["fam"] == "RF00005" and not p["mito"]])))
        figs = []
        caps = list(R7.CAPTIONS) + [("fig10_evaluation", "Systematic evaluation of the discrepancies",
            "(a) Spatial proximity: residue A84 of 9J1M B lies 0.4 Å from its STAR3D partner and 8.8 Å from its Rfam partner (C1′, superposition fitted on the correspondences both methods share). "
            "(b) Base-pair conservation: the C83–G88 base pair of 9J1M B is kept by the STAR3D alignment and not by the Rfam alignment. (c) Share of decided proximity verdicts won by STAR3D, by superposition and residue representative: "
            "STAR3D's own superposition favours its own partners. (d) Verdict of every residue whose alignments differ (both RNAs): matched to different partners, aligned by Rfam only, or by STAR3D only. (e) Agreement of the two criteria where both decide. STAR3D default parameters.")]
        for f, t, c in caps:
            src = os.path.join(S["fig"], f + ".png")
            if not os.path.exists(src):
                continue
            for ext in (".png", ".pdf"):
                if os.path.exists(os.path.join(S["fig"], f + ext)):
                    shutil.copy2(os.path.join(S["fig"], f + ext), os.path.join(D, "figures", f + ext))
            figs.append(dict(file=f, title=t, caption=c.replace("STAR3D default parameters", S["label"])))
        for f in ("fig_methods_a4", "fig1_data_collection", "fig2_matched_region"):   # dataset-level figures (selection; default run)
            if not any(x["file"] == f for x in figs):
                for ext in (".png", ".pdf"):
                    shutil.copy2(R("r6", "figures", f + ext), os.path.join(D, "figures", f + ext))
                t, c = next((t, c) for ff, t, c in R7.CAPTIONS if ff == f)
                figs.append(dict(file=f, title=t, caption=c + " (Dataset construction is the same for both parameter sets; counts of aligned pairs refer to the default run.)"))
        ver.update(pairs=len(index), aligned=len(okp))
        verification = dict(set=key, label=S["label"], checks=dict(ver), problems=problems,
                            sources=dict(alignments=os.path.relpath(S["aln"], ROOT), comparison=os.path.relpath(S["r4"], ROOT),
                                         run_record=os.path.relpath(S["run"], ROOT), run_record_sha256=sha(S["run"])))
        json.dump(verification, open(os.path.join(D, "verification.json"), "w"), indent=1)
        ev = json.load(open(os.path.join(S["r4"], "evaluation.json")))
        evaluation = dict(residues=ev["residues"], judged=ev["recommended"]["residues"], judged_untestable=ev["recommended"]["geometry"].get("no_coordinates", 0),
                          one_method=ev["one_method_described"], by_outcome=ev["by_outcome"], frames=ev["unbiased_frame_used"], verdict=ev["recommended"]["verdict"],
                          verdict_by_outcome=ev["recommended"]["verdict_by_outcome"], concordance=ev["recommended"]["concordance"],
                          concordance_star3d_frame=ev["concordance"], annotators=ev["base_pair_annotators"],
                          share={f: {t: ev["geometry_sensitivity"][f"{t}|{f}|0.0"]["star3d_share_of_decided"] for t in ("c1", "base", "backbone")} for f in ("star3d", "consensus", "local", "unbiased")})
        json.dump(dict(summary=summ, metrics=mt, funnel=funnel, basepairs=bps, families=famrows, sensitivity=sens, notes=notes, evaluation=evaluation,
                       figures=figs, verification=verification), open(os.path.join(D, "site.json"), "w"), indent=1)
        print(key, dict(ver))

    # ---------------- what differs between the two parameter sets, per pair
    i0 = {p["id"]: p for p in json.load(open(os.path.join(OUT, "data", "default", "pairs_index.json")))}
    i2 = {p["id"]: p for p in json.load(open(os.path.join(OUT, "data", "s2", "pairs_index.json")))}
    same = sum(1 for k in i0 if i0[k]["st"] == "ok" and i2[k]["st"] == "ok" and
               open(R("r3", "aln", k + ".aln")).read().split("#Nucleotide mapping:")[1] == open(R("min_stack_2", "r3_aln", k + ".aln")).read().split("#Nucleotide mapping:")[1])
    meta["between_sets"] = dict(both_aligned=sum(1 for k in i0 if i0[k]["st"] == "ok" and i2[k]["st"] == "ok"), identical_mapping=same,
                                only_default=sum(1 for k in i0 if i0[k]["st"] == "ok" and i2[k]["st"] != "ok"),
                                only_s2=sum(1 for k in i0 if i0[k]["st"] != "ok" and i2[k]["st"] == "ok"))
    print("between sets", meta["between_sets"])

    # ---------------- correction example (case pair), per set
    for key in SETS:
        d = json.load(open(os.path.join(OUT, "data", key, "pairs", CASE + ".json")))
        json.dump(correction(d, [g for (f, _), g in rows.items() if f == d["family"]]), open(os.path.join(OUT, "data", key, "correction.json"), "w"), indent=1)

    # ---------------- shared files
    os.makedirs(os.path.join(OUT, "downloads"))
    for src, name in ((R("r2", "pairs.tsv"), "pairs_selected.tsv"), (R("r2", "eligible_intervals.tsv"), "eligible_regions.tsv"),
                      (R("r2", "candidate_review.tsv"), "candidate_review.tsv"), (R("r4", "pairs.tsv"), "pair_results_default.tsv"),
                      (R("min_stack_2", "r4", "pairs.tsv"), "pair_results_stack2.tsv"),
                      (R("r4", "inconsistent_matchings.tsv.gz"), "inconsistent_matchings_default.tsv.gz"),
                      (R("min_stack_2", "r4", "inconsistent_matchings.tsv.gz"), "inconsistent_matchings_stack2.tsv.gz"),
                      (R("r4", "base_pairs.tsv.gz"), "base_pairs_default.tsv.gz"), (R("min_stack_2", "r4", "base_pairs.tsv.gz"), "base_pairs_stack2.tsv.gz"),
                      (R("r4", "geometry.tsv.gz"), "geometry_default.tsv.gz"), (R("min_stack_2", "r4", "geometry.tsv.gz"), "geometry_stack2.tsv.gz"),
                      (R("min_stack_2", "comparison_with_default.txt"), "comparison_default_vs_stack2.txt"),
                      (P("reports", "why_disagreement_increased.md"), "why_disagreement_increased.md"),
                      (R("r9", "disagreement_change.json"), "disagreement_change.json"), (R("FRESH_RUN_20261202.md"), "FRESH_RUN_20261202.md")):
        shutil.copy2(src, os.path.join(OUT, "downloads", name))
    meta.update(change=json.load(open(R("r9", "disagreement_change.json"))),
                methods=dict(steps=[dict(id=i, num=n, title=t, text=x) for i, n, t, x in STEPS], limitations=LIMITATIONS))
    json.dump(meta, open(os.path.join(OUT, "data", "meta.json"), "w"), indent=1)
    bundle_methodology()
    # guard: every data folder holds exactly the files written here (no stray copies, e.g. "<name> 2.json" made by file sync)
    for key in SETS:
        for sub, n in (("pairs", 458), ("structures", None), ("alignments", None)):
            names = os.listdir(os.path.join(OUT, "data", key, sub))
            stray = [x for x in names if " " in x]
            assert not stray, f"stray files in data/{key}/{sub}: {stray[:3]}"
            assert n is None or len(names) == n, f"data/{key}/{sub}: {len(names)} files"
    print("results browser:", OUT)


def correction(d, family_rows):
    """Candidate realignment of seed row B in the disagreement region of the case pair: B residues are moved into the
    columns of their STAR3D partners in A; residues outside the region keep their columns. Evaluated by agreement with
    STAR3D, base pairs kept (FR3D, both RNAs), C1' distances and Rfam's consensus structure."""
    if d["status"] != "ok":
        return dict(available=False)
    A, B = [r[0] for r in d["A"]["residues"]], [r[0] for r in d["B"]["residues"]]
    ga, gb, ss = d["seed"]["A"], d["seed"]["B"], d["seed"]["ss_cons"]
    colA = dict(zip(A, [i for i, c in enumerate(ga) if c.isalpha()]))
    RA, SA = dict(d["rfam"]), dict(d["star3d"])
    reg = max(d["regions"], key=lambda r: r["n"])
    i0, i1 = A.index(reg["a"][0]), A.index(reg["a"][1])
    la, ra = A[i0 - 1], A[i1 + 1]
    assert RA.get(la) == SA.get(la) and RA.get(ra) == SA.get(ra), "region not bounded by consistent correspondences"
    c0, c1 = colA[la], colA[ra]
    inner = B[B.index(RA[la]) + 1:B.index(RA[ra])]
    letters = dict(zip(B, [c for c in gb if c.isalpha()]))
    new = [("-" if c.isalpha() else c) if c0 < i < c1 else c for i, c in enumerate(gb)]
    place = {SA[a]: colA[a] for a in A[i0:i1 + 1] if SA.get(a) in inner}
    last, feasible = c0, True
    for b in inner:
        c = place.get(b) or next((x for x in range(last + 1, c1) if x not in place.values() and new[x] in "-."), None)
        if c is None or c <= last:
            feasible = False
            break
        new[c], last = letters[b], c
    new = "".join(new)
    assert not feasible or new.replace("-", "").replace(".", "") == gb.replace("-", "").replace(".", ""), "sequence changed"
    pc = ss_pairs(ss)

    def implied(g):
        cb = dict(zip([i for i, c in enumerate(g) if c.isalpha()], B))
        return {a: cb.get(colA[a]) for a in A}
    bpA = [x for x in d["base_pairs"] if x[0] == "FR3D" and x[1] == "A"]
    bpB = {(x[2], x[3]): x[4] for x in d["base_pairs"] if x[0] == "FR3D" and x[1] == "B"}
    bpB.update({(j, i): c[0] + c[2] + c[1] for (i, j), c in list(bpB.items())})

    def kept(M, pairs):
        out = []
        for x in pairs:
            p, q = M.get(x[2]), M.get(x[3])
            out.append(bool(p and q and bpB.get((p, q)) == x[4]))
        return out
    regA = set(A[i0:i1 + 1])
    local = [x for x in bpA if x[2] in regA or x[3] in regA]
    Mr, Mp = implied(gb), implied(new) if feasible else {}
    c1A, c1B = d["c1"]["A"], d["c1"]["B"]
    rowsd = []
    for a in A[i0 - 1:i1 + 2]:
        rp, sp = RA.get(a), SA.get(a)
        rowsd.append(dict(a=a, base=dict(d["A"]["residues"])[a], rfam=rp or "–", star3d=sp or "–", proposed=Mp.get(a) or "–",
                          d_rfam=round(dist(c1A.get(a), c1B.get(rp)), 1) if rp and c1A.get(a) and c1B.get(rp) else None,
                          d_star3d=round(dist(c1A.get(a), c1B.get(sp)), 1) if sp and c1A.get(a) and c1B.get(sp) else None))

    def on_cons(g):
        cb = dict(zip(B, [i for i, c in enumerate(g) if c.isalpha()]))
        bb = [(x[2], x[3]) for x in d["base_pairs"] if x[0] == "FR3D" and x[1] == "B" and x[4] == "cWW"]
        return sum(1 for i, j in bb if pc.get(cb[i]) == cb[j]), len(bb)
    w0, w1 = max(0, c0 - 6), min(len(ga), c1 + 7)
    # how all seed rows of the family fill the window columns (residue present per column), and how many rows share
    # the residue/gap pattern of row A or of row B in the region columns
    occ = [sum(1 for g in family_rows if g[i].isalpha()) for i in range(w0, w1)]
    pat = lambda g: "".join("x" if g[i].isalpha() else "-" for i in range(c0 + 1, c1))  # noqa: E731
    pats = collections.Counter(pat(g) for g in family_rows)
    return dict(available=True, feasible=feasible, pair=d["pair_id"], A=d["A"], B=d["B"], region=reg, columns=[c0 + 1, c1 + 1],
                window=dict(start=w0 + 1, ss=ss[w0:w1], A=ga[w0:w1], B=gb[w0:w1], proposed=new[w0:w1]),
                agreement=dict(rfam=sum(Mr.get(a) == SA.get(a) for a in A[i0:i1 + 1]), proposed=sum(Mp.get(a) == SA.get(a) for a in A[i0:i1 + 1]), n=i1 - i0 + 1),
                base_pairs=[dict(i=x[2], j=x[3], cls=x[4], letters=x[5], rfam=k1, star3d=x[9] == "yes", proposed=k2)
                            for x, k1, k2 in zip(local, kept(Mr, local), kept(Mp, local) if feasible else [False] * len(local))],
                residues=rowsd, consensus=dict(rfam=on_cons(gb), proposed=on_cons(new) if feasible else None),
                full_row=dict(id=d["B"]["seed_row"], rfam=gb, proposed=new),
                seed_rows=dict(n=len(family_rows), occupancy=occ, same_pattern_as_A=pats[pat(ga)], same_pattern_as_B=pats[pat(gb)],
                               same_pattern_as_proposed=pats[pat(new)] if feasible else None, distinct_patterns=len(pats)))


def bundle_methodology():
    MS = P("methodology_site")
    md = os.path.join(OUT, "methodology")
    os.makedirs(md)
    shutil.copy2(os.path.join(MS, "index.html"), md)
    for d in ("assets", "data"):
        shutil.copytree(os.path.join(MS, d), os.path.join(md, d))
    files = json.load(open(os.path.join(MS, "data", "files.json")))
    extra = ["repo:outputs_realign/r6/figures/" + f for f in os.listdir(R("r6", "figures")) if f.endswith(".png")]
    extra += ["repo:outputs_realign/results_site/data/pairs_index.json"] + \
             ["repo:outputs_realign/results_site/data/pairs/" + f for f in os.listdir(R("results_site", "data", "pairs"))]
    copied, skipped = 0, []
    for k in list(files) + extra:
        if not k.startswith("repo:") or k.endswith("/"):
            continue
        src = P(*k[5:].split("/"))
        if not os.path.isfile(src):
            continue
        if os.path.getsize(src) > MAXCOPY:
            skipped.append(k[5:])
            continue
        dst = os.path.join(md, "f", "repo", *k[5:].split("/"))
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copy2(src, dst)
        copied += 1
    print(f"methodology copy: {copied} files; not copied (> 25 MB): {', '.join(skipped) or 'none'}")


if __name__ == "__main__":
    main()
