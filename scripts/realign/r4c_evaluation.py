"""Realign R4c: systematic evaluation of every discrepancy between the Rfam and STAR3D alignments by two
complementary criteria (professor's framework): spatial proximity of the aligned nucleotides and conservation of
their base-pairing interactions.

Unit: a residue of RNA A or RNA B whose Rfam and STAR3D partners differ ("different partners"), or which only one
method aligns ("Rfam only" / "STAR3D only"). Residues matched identically by both methods are not discrepancies.

1. Spatial proximity (geometric check). For residue a with Rfam partner b and STAR3D partner c, the distance a-b and
   a-c is measured; the closer partner is the better-supported match (no constraint on the size of the shift).
   - frame: STAR3D's own superposition (the .aln.pdb coordinates; primary, as STAR3D produces it), and, as a check of
     its bias towards STAR3D's own correspondences, a superposition fitted only on the correspondences both methods
     share (Kabsch on C1', pairs with >= 3 consistent correspondences), and a local superposition fitted on the
     consistent correspondences within +-10 residues of the residue (at least 5), robust to domain movements;
   - residue representative: C1' (primary), base centroid (heavy atoms of the base), backbone centroid (C3', C4', C5',
     O3', O5', P: STAR3D's own residue representation);
   - residue aligned by one method only: its partner is spatially supported when it lies within 4.0 A, STAR3D's own
     distance cutoff (default -r 4.0), and not supported otherwise.
2. Base-pair conservation. Every base pair (FR3D primary; MC-Annotate as a second annotator) in which the residue takes
   part is carried to the other RNA by each alignment; it is kept when the two matched residues form a base pair of the
   same Leontis-Westhof class there (r4_analysis.py). The alignment that keeps more of the residue's base pairs is
   supported; equal non-zero counts = tie; a residue without base pairs, or whose base pairs neither alignment keeps,
   gives no base-pair evidence.
3. Verdict per residue (primary: C1', STAR3D frame; FR3D): both criteria favour the same method ("concordant"), one
   criterion decides and the other gives no evidence, or the two conflict.
Outputs (per parameter set): <r4>/evaluation_residues.tsv.gz, <r4>/evaluation.json
    .venv/bin/python scripts/realign/r4c_evaluation.py            (default and minimum stack size 2)
"""
import collections
import csv
import gzip
import json
import math
import os

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = lambda *a: os.path.join(ROOT, "outputs_realign", *a)  # noqa: E731
SETS = {"default": (R("r3", "aln"), R("r4")), "s2": (R("min_stack_2", "r3_aln"), R("min_stack_2", "r4"))}
BACKBONE = {"P", "OP1", "OP2", "OP3", "O1P", "O2P", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'"}
STAR3D_ATOMS = {"C3'", "C4'", "C5'", "O3'", "O5'", "P"}
CUTOFF = 4.0          # STAR3D default RMSD/distance cutoff (Angstrom)
WINDOW, MINFIT = 10, 5  # local frame: consistent correspondences within +-10 residues, at least 5
MARGINS = (0.0, 0.5, 1.0, 2.0)


def rd(p):
    op = gzip.open(p, "rt") if p.endswith(".gz") else open(p, newline="")
    with op as f:
        return list(csv.DictReader(f, delimiter="\t"))


def residues(pdb):
    """STAR3D superposition: model 1 = RNA A, model 2 = RNA B; returns per model {residue id: {atom: xyz}}."""
    m, out = 0, ({}, {})
    for l in open(pdb):
        if l.startswith("MODEL"):
            m = int(l.split()[1]) - 1
        elif l.startswith(("ATOM", "HETATM")) and l[76:78].strip() != "H" and not l[12:16].strip().startswith("H"):
            out[m].setdefault(l[22:26].strip() + l[26].strip(), {})[l[12:16].strip()] = np.array(
                [float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return out


def reps(atoms):
    base = [v for k, v in atoms.items() if k not in BACKBONE]
    bb = [v for k, v in atoms.items() if k in STAR3D_ATOMS]
    return dict(c1=atoms.get("C1'"), base=np.mean(base, 0) if base else None, backbone=np.mean(bb, 0) if bb else None)


def dist(p, q):
    return round(float(np.linalg.norm(p - q)), 3) if p is not None and q is not None else None


def kabsch(P, Q):
    """Rotation/translation that moves Q onto P (least squares)."""
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((Q - qc).T @ (P - pc))
    d = np.sign(np.linalg.det(U @ Vt))
    return U @ np.diag([1, 1, d]) @ Vt, pc, qc


def closer(dR, dS, margin=0.0):
    if dR is None or dS is None:
        return "no_coordinates"
    if abs(dR - dS) <= margin and margin > 0:
        return "indistinguishable"
    return "STAR3D" if dS < dR else "Rfam" if dR < dS else "tie"


def main():
    jobs = {(j["query_candidate"], j["target_candidate"]): j for j in rd(R("r3", "jobs.tsv"))}
    staged = {r["candidate_id"]: r for r in rd(R("r2", "staged.tsv"))}
    el = {r["candidate_id"]: r for r in rd(R("r2", "eligible_intervals.tsv"))}
    rows = {}
    with gzip.open(os.path.join(ROOT, "outputs", "01_inventory", "seed_rows.jsonl.gz"), "rt") as f:
        for line in f:
            r = json.loads(line)
            rows[(r["family"], r["seed_row_id"])] = r["original_gapped_sequence"]
    labels = {}
    for cid, s in staged.items():
        labels[cid] = [c["auth_seq_num"] + c["auth_ins_code"] for c in rd(R("r2", "inputs_star3d", s["stem"] + ".conversion.tsv"))]
    pairs = rd(R("r2", "pairs.tsv"))
    for key, (alndir, r4dir) in SETS.items():
        res4 = {r["pair_id"]: r for r in rd(os.path.join(r4dir, "pairs.tsv"))}
        bp = collections.defaultdict(list)
        for b in rd(os.path.join(r4dir, "base_pairs.tsv.gz")):
            bp[(b["pair_id"], b["side"])].append(b)
        geo = {(g["pair_id"], g["side"], g["residue"]): g for g in rd(os.path.join(r4dir, "geometry.tsv.gz"))}
        out, checks = [], collections.Counter()
        for p in pairs:
            j = jobs[(p["query_candidate"], p["target_candidate"])]
            pid = j["pair_id"]
            if res4[pid]["status"] != "ok":
                continue
            labA, labB = labels[p["query_candidate"]], labels[p["target_candidate"]]
            ga = rows[(p["family"], el[p["query_candidate"]]["seed_row_id"])]
            gb = rows[(p["family"], el[p["target_candidate"]]["seed_row_id"])]
            Rm, ua, ub = [], 0, 0
            for ca, cb in zip(ga, gb):
                if ca.isalpha() and cb.isalpha():
                    Rm.append((labA[ua], labB[ub]))
                ua += ca.isalpha()
                ub += cb.isalpha()
            aln = os.path.join(alndir, pid + ".aln")
            S = [tuple(x.split(":", 1)[1] for x in l.strip().split("<->")) for l in open(aln) if "<->" in l and not l.startswith("#")]
            X = residues(aln + ".pdb")
            rep = ({k: reps(v) for k, v in X[0].items()}, {k: reps(v) for k, v in X[1].items()})
            cons = set(Rm) & set(S)
            # consensus frame: B moved onto A by a fit on C1' of the consistent correspondences
            pts = [(rep[0][a]["c1"], rep[1][b]["c1"]) for a, b in cons if a in rep[0] and b in rep[1]
                   and rep[0][a]["c1"] is not None and rep[1][b]["c1"] is not None]
            repc = None
            if len(pts) >= 3:
                Rot, pc, qc = kabsch(np.array([x for x, _ in pts]), np.array([y for _, y in pts]))
                repc = (rep[0], {k: {t: ((v - qc) @ Rot + pc) if v is not None else None for t, v in d.items()} for k, d in rep[1].items()})
            maps = {"A": (dict(Rm), dict(S)), "B": ({b: a for a, b in Rm}, {b: a for a, b in S})}
            for side, other in (("A", 1), ("B", 0)):
                Rx, Sx = maps[side]
                me = 0 if side == "A" else 1
                kept = collections.defaultdict(lambda: collections.Counter())
                for b in bp[(pid, side)]:
                    for r in (b["i"], b["j"]):
                        k = kept[(b["annotator"], r)]
                        k["n"] += 1
                        k["rfam"] += b["rfam_same_class"] == "yes"
                        k["star3d"] += b["star3d_same_class"] == "yes"
                        k["canonical"] += b["type"] == "canonical"
                for r in labA if side == "A" else labB:
                    pR, pS = Rx.get(r), Sx.get(r)
                    if pR == pS:
                        continue
                    kind = "different" if pR and pS else "rfam_only" if pR else "star3d_only"
                    row = dict(set=key, pair_id=pid, family=p["family"], side=side, residue=r, outcome=kind, rfam_partner=pR or "", star3d_partner=pS or "")
                    # local frame: fit the other RNA onto this one on nearby consistent correspondences (C1')
                    idx = {x: i for i, x in enumerate(labA if side == "A" else labB)}
                    near = [(m_, o_) for m_, o_ in ((a, b) if side == "A" else (b, a) for a, b in cons)
                            if abs(idx.get(m_, -999) - idx[r]) <= WINDOW and rep[me].get(m_, {}).get("c1") is not None
                            and rep[other].get(o_, {}).get("c1") is not None]
                    repl = None
                    if len(near) >= MINFIT:
                        Rl, pl, ql = kabsch(np.array([rep[me][m_]["c1"] for m_, _ in near]), np.array([rep[other][o_]["c1"] for _, o_ in near]))
                        moved = {k: {t: ((v - ql) @ Rl + pl) if v is not None else None for t, v in d.items()}
                                 for k, d in rep[other].items() if k in (pR, pS)}
                        repl = (rep[0], moved) if side == "A" else (moved, rep[1])
                    row["local_fit_n"] = len(near)
                    for frame, RP in (("star3d", rep), ("consensus", repc), ("local", repl)):
                        for t in ("c1", "base", "backbone"):
                            g = (lambda q: RP[me].get(r, {}).get(t) if RP else None)
                            h = (lambda q: RP[other].get(q, {}).get(t) if RP and q else None)
                            row[f"d_rfam_{t}_{frame}"] = dist(g(r), h(pR)) if pR else None
                            row[f"d_star3d_{t}_{frame}"] = dist(g(r), h(pS)) if pS else None
                    fb = "local" if repl is not None else "consensus" if repc is not None else ""
                    row["unbiased_frame"] = fb or "none"
                    for t in ("c1", "base", "backbone"):
                        for m_ in ("rfam", "star3d"):
                            row[f"d_{m_}_{t}_unbiased"] = row[f"d_{m_}_{t}_{fb}"] if fb else None
                    # check against the C1' distances of r4_analysis.py (both frames)
                    gk = geo.get((pid, side, r))
                    if gk and kind == "different":
                        for frame, a1, a2 in (("star3d", "c1_dist_rfam", "c1_dist_star3d"), ("consensus", "c1_dist_rfam_consensus_frame", "c1_dist_star3d_consensus_frame")):
                            if gk[a1] and row[f"d_rfam_c1_{frame}"] is not None:
                                ok = abs(float(gk[a1]) - row[f"d_rfam_c1_{frame}"]) < 0.011 and abs(float(gk[a2]) - row[f"d_star3d_c1_{frame}"]) < 0.011
                                checks[f"c1_{frame}_checked"] += 1
                                checks[f"c1_{frame}_reproduced"] += ok
                    for ann, tag in (("FR3D", "fr3d"), ("MC-Annotate", "mca")):
                        k = kept[(ann, r)]
                        row[f"bp_n_{tag}"], row[f"bp_rfam_{tag}"], row[f"bp_star3d_{tag}"], row[f"bp_canonical_{tag}"] = k["n"], k["rfam"], k["star3d"], k["canonical"]
                    out.append(row)
        assert checks["c1_star3d_checked"] == checks["c1_star3d_reproduced"] and checks["c1_consensus_checked"] == checks["c1_consensus_reproduced"], checks
        summary = summarise(out)
        summary["checks"] = dict(checks)
        cols = list(out[0])
        with gzip.open(os.path.join(r4dir, "evaluation_residues.tsv.gz"), "wt", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(out)
        json.dump(summary, open(os.path.join(r4dir, "evaluation.json"), "w"), indent=1)
        print(key, len(out), "residues;", json.dumps(summary["primary"]["verdict"]), dict(checks))


def geo_verdict(r, t="c1", frame="star3d", margin=0.0):
    dR, dS = r[f"d_rfam_{t}_{frame}"], r[f"d_star3d_{t}_{frame}"]
    if r["outcome"] == "different":
        return closer(dR, dS, margin)
    d, meth = (dR, "Rfam") if r["outcome"] == "rfam_only" else (dS, "STAR3D")
    if d is None:
        return "no_coordinates"
    other = "STAR3D" if meth == "Rfam" else "Rfam"
    return meth if d <= CUTOFF else other     # partner within STAR3D's 4 A cutoff supports the method that made it


def bp_verdict(r, tag="fr3d"):
    kR, kS = r[f"bp_rfam_{tag}"], r[f"bp_star3d_{tag}"]
    if r[f"bp_n_{tag}"] == 0:
        return "no_base_pair"
    if kR == kS:
        return "tie" if kR else "kept_by_neither"
    return "STAR3D" if kS > kR else "Rfam"


def combine(g, b):
    gd, bd = g in ("Rfam", "STAR3D"), b in ("Rfam", "STAR3D")
    if gd and bd:
        return f"both_{g}" if g == b else "conflict"
    if gd:
        return f"geometry_only_{g}"
    if bd:
        return f"base_pairs_only_{b}"
    return "undecided"


def summarise(rows):
    C = collections.Counter
    s = dict(residues=len(rows), by_outcome=dict(C(r["outcome"] for r in rows)))
    prim = [dict(r, g=geo_verdict(r), b=bp_verdict(r)) for r in rows]
    s["primary"] = dict(definition="geometry: C1', STAR3D superposition, closer partner (one-method residues: partner within 4.0 A); base pairs: FR3D, same Leontis-Westhof class",
                        geometry=dict(C(r["g"] for r in prim)), base_pairs=dict(C(r["b"] for r in prim)),
                        verdict=dict(C(combine(r["g"], r["b"]) for r in prim)),
                        verdict_by_outcome={o: dict(C(combine(r["g"], r["b"]) for r in prim if r["outcome"] == o)) for o in ("different", "rfam_only", "star3d_only")},
                        verdict_by_family={f: dict(C(combine(r["g"], r["b"]) for r in prim if r["family"] == f)) for f in sorted({r["family"] for r in prim})})
    # sensitivity of the geometric verdict (residues with different partners)
    dif = [r for r in rows if r["outcome"] == "different"]
    sens = {}
    base_v = [geo_verdict(r) for r in dif]
    for t in ("c1", "base", "backbone"):
        for frame in ("star3d", "consensus", "local", "unbiased"):
            for m in MARGINS:
                v = [geo_verdict(r, t, frame, m) for r in dif]
                c = C(v)
                dec = c["Rfam"] + c["STAR3D"]
                sens[f"{t}|{frame}|{m}"] = dict(n=len(v), STAR3D=c["STAR3D"], Rfam=c["Rfam"], indistinguishable=c["indistinguishable"] + c["tie"],
                                                no_coordinates=c["no_coordinates"], star3d_share_of_decided=round(100 * c["STAR3D"] / dec, 1) if dec else None,
                                                agrees_with_primary=round(100 * sum(a == b for a, b in zip(v, base_v) if a in ("Rfam", "STAR3D")) / max(1, sum(a in ("Rfam", "STAR3D") for a in v)), 1))
    s["geometry_sensitivity"] = sens
    # annotator agreement for the base-pair verdict
    bf = [(bp_verdict(r, "fr3d"), bp_verdict(r, "mca")) for r in rows]
    dec = [(a, b) for a, b in bf if a in ("Rfam", "STAR3D") and b in ("Rfam", "STAR3D")]
    s["base_pair_annotators"] = dict(fr3d=dict(C(a for a, _ in bf)), mca=dict(C(b for _, b in bf)),
                                     both_decided=len(dec), agree=sum(a == b for a, b in dec))
    # proximity vs base pairs: concordance where both decide (primary definitions)
    both = [(r["g"], r["b"]) for r in prim if r["g"] in ("Rfam", "STAR3D") and r["b"] in ("Rfam", "STAR3D")]
    s["concordance"] = dict(both_decided=len(both), agree=sum(a == b for a, b in both))
    # consensus frame as the bias-free check of the primary geometric verdict
    gc = [(geo_verdict(r), geo_verdict(r, "c1", "consensus")) for r in dif]
    s["frame_check"] = dict(C(f"{a}->{b}" for a, b in gc))
    s["frame_check_local"] = dict(C(f"{geo_verdict(r)}->{geo_verdict(r, 'c1', 'local')}" for r in dif))
    s["one_method_only"] = {o: {fr: dict(C(geo_verdict(r, "c1", fr) for r in rows if r["outcome"] == o)) for fr in ("star3d", "consensus", "local", "unbiased")}
                            for o in ("rfam_only", "star3d_only")}
    s["unbiased_frame_used"] = dict(C(r["unbiased_frame"] for r in rows))
    # recommended definition (decision of 3 Dec 2026): verdicts only for residues with two different partners, where
    # both criteria compare two real partners; closer partner without a margin (no chosen threshold); residues aligned
    # by one method only have no alternative partner and are described separately (one_method_described), not judged
    rec = [dict(r, g=rec_geo(r), b=bp_verdict(r)) for r in dif]
    s["recommended"] = dict(definition="residues with two different partners only; geometry: C1' in a superposition fitted only on correspondences both methods share (local, within +-10 residues, where >= 5 exist; otherwise global), closer partner, no margin; base pairs: FR3D, same Leontis-Westhof class, alignment keeping more of the residue's base pairs; residues aligned by one method only are described, not judged",
                            residues=len(rec),
                            geometry=dict(C(r["g"] for r in rec)), base_pairs=dict(C(r["b"] for r in rec)),
                            verdict=dict(C(combine(r["g"], r["b"]) for r in rec)),
                            verdict_by_outcome={"different": dict(C(combine(r["g"], r["b"]) for r in rec))},
                            verdict_by_family={f: dict(C(combine(r["g"], r["b"]) for r in rec if r["family"] == f)) for f in sorted({r["family"] for r in rec})})
    both = [(r["g"], r["b"]) for r in rec if r["g"] in ("Rfam", "STAR3D") and r["b"] in ("Rfam", "STAR3D")]
    s["recommended"]["concordance"] = dict(both_decided=len(both), agree=sum(a == b for a, b in both))
    s["one_method_described"] = {o: describe_one_method([r for r in rows if r["outcome"] == o], o) for o in ("rfam_only", "star3d_only")}
    return s


def rec_geo(r):
    """Recommended proximity verdict of a residue with two different partners (shared-correspondence frame, no margin)."""
    return closer(r["d_rfam_c1_unbiased"], r["d_star3d_c1_unbiased"], 0.0)


def describe_one_method(rs, outcome):
    """Residues aligned by one method only: distance of the single partner (shared-correspondence frame) and the
    residue's base pairs kept by the aligning method (FR3D). Descriptive only; no verdict."""
    meth = "rfam" if outcome == "rfam_only" else "star3d"
    d = sorted(r[f"d_{meth}_c1_unbiased"] for r in rs if r[f"d_{meth}_c1_unbiased"] is not None)
    q = lambda p: round(d[min(len(d) - 1, int(p * len(d)))], 2) if d else None  # noqa: E731
    return dict(residues=len(rs), partner_distance_measured=len(d), partner_distance_quartiles_A=[q(0.25), q(0.5), q(0.75)],
                with_base_pairs=sum(1 for r in rs if r["bp_n_fr3d"] > 0),
                keeping_at_least_one_base_pair=sum(1 for r in rs if r[f"bp_{meth}_fr3d"] > 0))


if __name__ == "__main__":
    main()
