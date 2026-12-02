"""Realign R4: comparison of Rfam and STAR3D matchings for every pair (definitions in PLAN.md, section 3).

Matching = a residue of RNA A paired with a residue of RNA B.
  Rfam matching   : the two seed rows have residues in the same alignment column.
  STAR3D matching : a line of STAR3D's residue mapping.
Definitions (professor's instruction, 1 Dec 2026: "no matching is also different from matching"):
  consistent : a matching present in both alignments.
  differing  : a matching present in one alignment only (made by one method and not by the other), of four kinds:
    conflict_A       its A residue is matched to a different B residue by the other method,
    conflict_B       its B residue is matched to a different A residue by the other method,
    conflict_AB      both,
    unmatched_other  neither residue is matched by the other method (no shared residue; the other method leaves it
                     unaligned).
  differing = conflict_A + conflict_B + conflict_AB + unmatched_other
            = differing_shared_residue (first three) + differing_no_shared_residue (last).
Disagreement = differing / (consistent + differing)   (= 1 - Jaccard similarity of the two sets of matchings).

Base pairs (FR3D and MC-Annotate, Leontis-Westhof classes; canonical = cWW A-U, G-C, G-U; all others noncanonical):
every base pair inside the compared region of A and of B is carried to the other RNA by each matching. It is preserved
if the two matched residues form a base pair there (any class) and class-preserved if the class is the same.
A base pair is 'consistent' when both methods give both of its residues the same partner, otherwise 'inconsistent'.
joint = both methods match both residues; residues_differing = number of its residues (0, 1, 2) whose Rfam and STAR3D
partners differ, a residue aligned by one method only counting as different (blank when a residue is aligned by neither
method); <method>_target_letters = bases of the matched residues.

Geometry: in STAR3D's superposition, for every residue matched to different partners by the two methods, the
C1'-C1' distance to each partner; the closer partner is recorded (all cases, no cutoff).
Outputs: outputs_realign/r4/*.tsv(.gz), summary.json
"""
import collections
import csv
import gzip
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "scripts", "step5"))
sys.path.insert(0, os.path.join(ROOT, "scripts", "step6"))
from rules import flip, key  # noqa: E402

R2, R3, R5, OUT = (os.path.join(ROOT, "outputs_realign", x) for x in ("r2", "r3", "r5", "r4"))
V1PRE = os.path.join(ROOT, "outputs", "03_star3d", "step2_r8", "returned", "preprocess")
CANON = {"AU", "UA", "GC", "CG", "GU", "UG"}
MCA_RES = re.compile(r"^'?([A-Za-z0-9])'?(-?\d+)(?:\.([A-Za-z]))?$")


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def parse_mca(path):
    out = {}
    on = False
    for l in open(path):
        if l.startswith("Base-pairs"):
            on = True
            continue
        if on:
            if not l.strip() or l.endswith("-----\n"):
                break
            left, _, right = l.partition(" : ")
            a, b = left.strip().split("-", 1)
            ma, mb = MCA_RES.match(a), MCA_RES.match(b)
            edges = next((t for t in right.split() if "/" in t), "")
            cis = "c" if " cis" in right else ("t" if " trans" in right else "")
            if not (ma and mb and edges and cis):
                continue
            e1, e2 = edges.split("/")
            if e1[:1] in "WHS" and e2[:1] in "WHS":
                out[(ma.group(2) + (ma.group(3) or ""), mb.group(2) + (mb.group(3) or ""))] = cis + e1[0] + e2[0]
    return out


def parse_c1(path):
    out, m = {}, 0
    for l in open(path):
        if l.startswith("MODEL"):
            m += 1
        elif l.startswith(("ATOM", "HETATM")) and l[12:16].strip() == "C1'":
            out[("A" if m == 1 else "B", l[22:26].strip() + l[26:27].strip())] = tuple(float(l[i:i + 8]) for i in (30, 38, 46))
    return out


def dist(p, q):
    return round(sum((x - y) ** 2 for x, y in zip(p, q)) ** 0.5, 3) if p and q else None


def main():
    os.makedirs(OUT, exist_ok=True)
    el = {r["candidate_id"]: r for r in rd(os.path.join(R2, "eligible_intervals.tsv"))}
    st = {r["candidate_id"]: r for r in rd(os.path.join(R2, "staged.tsv"))}
    # the STAR3D job list is a record of what was run; only pairs of the current selection (r2/pairs.tsv) are compared
    sel = {(p["query_candidate"], p["target_candidate"]) for p in rd(os.path.join(R2, "pairs.tsv"))}
    jobs = [j for j in rd(os.path.join(R3, "jobs.tsv")) if (j["query_candidate"], j["target_candidate"]) in sel]
    rows = {}
    with gzip.open(os.path.join(ROOT, "outputs", "01_inventory", "seed_rows.jsonl.gz"), "rt") as f:
        for line in f:
            r = json.loads(line)
            rows[(r["family"], r["seed_row_id"])] = r["original_gapped_sequence"]
    # FR3D, keyed by (pdb, chain) -> {(resid_i, resid_j): class oriented i->j}
    fr3d = collections.defaultdict(dict)
    for fn in os.listdir(os.path.join(R5, "fr3d")):
        if not fn.endswith("_basepair.txt"):
            continue
        for line in open(os.path.join(R5, "fr3d", fn)):
            x = line.rstrip("\n").split("\t")
            if len(x) < 3 or x[1].startswith("n"):
                continue
            k1, k2 = key(x[0]), key(x[2])
            if k1[1] != "1" or k2[1] != "1" or k1[2] != k2[2]:
                continue
            c = x[1][0] + x[1][1:3].upper()
            fr3d[(k1[0], k1[2])][(k1[3] + k1[4], k2[3] + k2[4])] = c

    def mca_for(sid, chain):
        p = os.path.join(R3, "returned", "pre", sid, "STAR3D_struct_info", f"{sid}.mca")
        if not os.path.exists(p) and os.environ.get("REALIGN_FRESH") != "1":
            hits = [d for d in os.listdir(V1PRE) if d.startswith(f"{sid}__{chain}__")]
            p = os.path.join(V1PRE, hits[0], "STAR3D_struct_info", f"{sid}.mca") if hits else ""
        return parse_mca(p) if p and os.path.exists(p) else None

    def side_info(cid):
        e, s = el[cid], st[cid]
        conv = rd(os.path.join(R2, "inputs_star3d", s["stem"] + ".conversion.tsv"))
        lab = {int(c["label_seq_id"]): c["auth_seq_num"] + c["auth_ins_code"] for c in conv}
        comp = {c["auth_seq_num"] + c["auth_ins_code"]: c["comp_id"] for c in conv}
        return dict(e=e, s=s, lab=lab, comp=comp, lo=int(e["seqres_interval"].split("-")[0]),
                    gapped=rows[(e["family"], e["seed_row_id"])])

    match_rows, bp_rows, geo_rows, pair_rows = [], [], [], []
    for j in jobs:
        pid, fam = j["pair_id"], j["family"]
        aln = os.path.join(R3, "aln", f"{pid}.aln")
        A, B = side_info(j["query_candidate"]), side_info(j["target_candidate"])
        status = "ok"
        if not os.path.exists(aln) or os.path.getsize(aln) == 0:
            status = "no_star3d_alignment"
        S = set()
        if status == "ok":
            for l in open(aln):
                if "<->" in l and not l.startswith("#"):
                    a, b = l.strip().split("<->")
                    S.add((a.split(":", 1)[1], b.split(":", 1)[1]))
            if not S:
                status = "no_star3d_alignment"
        # Rfam matching from the gapped seed rows
        Rm = set()
        ua = ub = 0
        for ca, cb in zip(A["gapped"], B["gapped"]):
            ra, rb = ca.isalpha(), cb.isalpha()
            if ra and rb:
                Rm.add((A["lab"][A["lo"] + ua], B["lab"][B["lo"] + ub]))
            ua += ra
            ub += rb
        pr = dict(pair_id=pid, family=fam, status=status, rfam_matchings=len(Rm), star3d_matchings=len(S))
        if status != "ok":
            pair_rows.append(pr)
            continue
        Ra, Rb = dict(Rm), {b: a for a, b in Rm}
        Sa, Sb = dict(S), {b: a for a, b in S}
        cons = Rm & S
        pcat = collections.Counter()
        for meth, mine, oa, ob in (("Rfam", Rm - S, Sa, Sb), ("STAR3D", S - Rm, Ra, Rb)):
            for a, b in mine:
                ca, cb = a in oa, b in ob
                cat = "conflict_AB" if ca and cb else "conflict_A" if ca else "conflict_B" if cb else "unmatched_other"
                pcat[cat] += 1
                match_rows.append(dict(pair_id=pid, family=fam, method_only=meth, a=a, b=b, category=cat))
        n_union = len(Rm | S)
        shared = pcat["conflict_A"] + pcat["conflict_B"] + pcat["conflict_AB"]
        differing = shared + pcat["unmatched_other"]  # every matching made by one method only
        pr.update(consistent=len(cons), rfam_only=len(Rm - S), star3d_only=len(S - Rm), union=n_union,
                  differing=differing, differing_shared_residue=shared, differing_no_shared_residue=pcat["unmatched_other"],
                  disagreement_rate=round(differing / (len(cons) + differing), 4) if n_union else 0)
        # geometry (STAR3D superposition)
        c1 = parse_c1(aln + ".pdb") if os.path.exists(aln + ".pdb") else {}
        # second frame: superposition on the consistent matchings only (agreed by both methods), Kabsch on C1'
        import numpy as np
        pts = [(c1[("A", a)], c1[("B", b)]) for a, b in cons if ("A", a) in c1 and ("B", b) in c1]
        c1c = {}
        if len(pts) >= 3:
            P, Q = np.array([x for x, _ in pts]), np.array([y for _, y in pts])
            pc, qc = P.mean(0), Q.mean(0)
            U, _, Vt = np.linalg.svd((Q - qc).T @ (P - pc))
            d = np.sign(np.linalg.det(U @ Vt))
            Rot = U @ np.diag([1, 1, d]) @ Vt
            c1c = {k: (tuple(v) if k[0] == "A" else tuple((np.array(v) - qc) @ Rot + pc)) for k, v in c1.items()}
        for side, Rx, Sx in (("A", Ra, Sa), ("B", Rb, Sb)):
            other = "B" if side == "A" else "A"
            for r in sorted(set(Rx) & set(Sx)):
                if Rx[r] != Sx[r]:
                    dR, dS = dist(c1.get((side, r)), c1.get((other, Rx[r]))), dist(c1.get((side, r)), c1.get((other, Sx[r])))
                    closer = "" if dR is None or dS is None else ("STAR3D" if dS < dR else "Rfam" if dR < dS else "tie")
                    cR, cS = dist(c1c.get((side, r)), c1c.get((other, Rx[r]))), dist(c1c.get((side, r)), c1c.get((other, Sx[r])))
                    closer_c = "" if cR is None or cS is None else ("STAR3D" if cS < cR else "Rfam" if cR < cS else "tie")
                    geo_rows.append(dict(pair_id=pid, family=fam, side=side, residue=r, rfam_partner=Rx[r],
                                         star3d_partner=Sx[r], c1_dist_rfam=dR, c1_dist_star3d=dS, closer=closer,
                                         c1_dist_rfam_consensus_frame=cR, c1_dist_star3d_consensus_frame=cS,
                                         closer_consensus_frame=closer_c))
        # base pairs
        pdbA, chA = A["e"]["pdb_id"], A["e"]["auth_chain"]
        pdbB, chB = B["e"]["pdb_id"], B["e"]["auth_chain"]
        resA, resB = set(A["comp"]), set(B["comp"])
        ann = {"FR3D": ({k: v for k, v in fr3d.get((pdbA, chA), {}).items() if k[0] in resA and k[1] in resA},
                        {k: v for k, v in fr3d.get((pdbB, chB), {}).items() if k[0] in resB and k[1] in resB}),
               "MC-Annotate": (mca_for(A["s"]["star3d_id"], A["s"]["staged_chain"]),
                               mca_for(B["s"]["star3d_id"], B["s"]["staged_chain"]))}
        for name, (pa, pb) in ann.items():
            if pa is None or pb is None:
                continue
            for side, src, tgt, Mr, Ms, comp, tcomp in (("A", pa, pb, Ra, Sa, A["comp"], B["comp"]),
                                                         ("B", pb, pa, Rb, Sb, B["comp"], A["comp"])):
                full = dict(tgt)
                full.update({(y, x): flip(c) for (x, y), c in tgt.items()})
                seen = set()
                for (i, k), c in src.items():
                    if (k, i) in seen:
                        continue
                    seen.add((i, k))
                    letters = comp.get(i, "?")[:1] + comp.get(k, "?")[:1]
                    typ = "canonical" if c == "cWW" and letters in CANON else "noncanonical"
                    consistent = Mr.get(i) is not None and Mr.get(i) == Ms.get(i) and Mr.get(k) is not None and Mr.get(k) == Ms.get(k)
                    joint = all(M.get(x) is not None for M in (Mr, Ms) for x in (i, k))
                    out = dict(pair_id=pid, family=fam, annotator=name, side=side, i=i, j=k, cls=c, letters=letters,
                               type=typ, status="consistent" if consistent else "inconsistent",
                               joint="yes" if joint else "no",
                               residues_differing="" if any(Mr.get(x) is None and Ms.get(x) is None for x in (i, k))
                               else sum(Mr.get(x) != Ms.get(x) for x in (i, k)))
                    for meth, M in (("rfam", Mr), ("star3d", Ms)):
                        ti, tk = M.get(i), M.get(k)
                        tc = full.get((ti, tk)) if ti and tk else None
                        out[f"{meth}_mapped"] = "yes" if ti and tk else "no"
                        out[f"{meth}_preserved"] = "yes" if tc else "no"
                        out[f"{meth}_same_class"] = "yes" if tc == c else "no"
                        out[f"{meth}_target_letters"] = tcomp.get(ti, "?")[:1] + tcomp.get(tk, "?")[:1] if ti and tk else ""
                    bp_rows.append(out)
        pair_rows.append(pr)

    def write(name, data, gz=False):
        if not data:
            return
        f = gzip.open(os.path.join(OUT, name), "wt", newline="") if gz else open(os.path.join(OUT, name), "w", newline="")
        w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t")
        w.writeheader()
        w.writerows(data)
        f.close()

    write("pairs.tsv", pair_rows)
    write("inconsistent_matchings.tsv.gz", match_rows, gz=True)
    write("base_pairs.tsv.gz", bp_rows, gz=True)
    write("geometry.tsv.gz", geo_rows, gz=True)
    ok = [p for p in pair_rows if p["status"] == "ok"]
    tot = collections.Counter()
    for p in ok:
        for k in ("rfam_matchings", "star3d_matchings", "consistent", "rfam_only", "star3d_only", "union", "differing", "differing_shared_residue", "differing_no_shared_residue"):
            tot[k] += p[k]
    summary = dict(pairs=len(pair_rows), pairs_aligned=len(ok), families=len({p["family"] for p in ok}), **tot,
                   disagreement_rate=round(tot["differing"] / (tot["consistent"] + tot["differing"]), 4),
                   rfam_matchings_not_in_star3d=round(tot["rfam_only"] / tot["rfam_matchings"], 4),
                   inconsistent_categories=dict(collections.Counter(m["category"] for m in match_rows)),
                   geometry=dict(collections.Counter(g["closer"] or "no_coordinates" for g in geo_rows)),
                   geometry_consensus_frame=dict(collections.Counter(g["closer_consensus_frame"] or "no_coordinates" for g in geo_rows)))
    json.dump(summary, open(os.path.join(OUT, "summary.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
