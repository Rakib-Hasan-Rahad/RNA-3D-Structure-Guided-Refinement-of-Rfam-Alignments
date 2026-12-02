"""Realign R4d: independent check of the systematic evaluation (r4c_evaluation.py), sharing no code with it.

For every evaluated residue of both parameter sets:
  - correspondences from the results-browser pair files (built by r10_results_browser.py from the seed rows and the
    STAR3D alignments), coordinates read with gemmi from STAR3D's superposition (.aln.pdb);
  - the shared superposition is refitted with scipy (Rotation.align_vectors): local (shared correspondences within
    +-10 residues, at least 5) else global (all shared correspondences, at least 3), C1';
  - C1' distances to the Rfam and STAR3D partner in that frame, and in STAR3D's own superposition, are compared with
    the values of r4c_evaluation.py (tolerance 0.01 A), as is the frame chosen;
  - the base pairs each residue forms, and how many each alignment keeps, are recounted from base_pairs.tsv.gz (FR3D).
Output: outputs_realign/<set>/r4/evaluation_check.json; exits with an error if any value differs.
"""
import collections
import csv
import gzip
import json
import os
import sys

import gemmi
import numpy as np
from scipy.spatial.transform import Rotation

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = lambda *a: os.path.join(ROOT, "outputs_realign", *a)  # noqa: E731
SETS = {"default": (R("r3", "aln"), R("r4")), "s2": (R("min_stack_2", "r3_aln"), R("min_stack_2", "r4"))}
TOL = 0.011


def c1_atoms(pdb):
    st = gemmi.read_pdb(pdb)
    out = []
    for model in st:
        d = {}
        for ch in model:
            for res in ch:
                a = res.find_atom("C1'", "*")
                if a:
                    d[f"{res.seqid.num}{res.seqid.icode.strip()}"] = np.array(a.pos.tolist())
        out.append(d)
    return out


def fit_and_distances(me, other, pairs, r, partners):
    """Move `other` onto `me` with scipy on the given (me, other) residue pairs; distances from r to partners."""
    P = np.array([me[a] for a, _ in pairs])
    Q = np.array([other[b] for _, b in pairs])
    pc, qc = P.mean(0), Q.mean(0)
    rot, _ = Rotation.align_vectors(P - pc, Q - qc)
    out = []
    for p in partners:
        if p and p in other and r in me:
            out.append(round(float(np.linalg.norm(me[r] - (rot.apply(other[p] - qc) + pc))), 3))
        else:
            out.append(None)
    return out


def main():
    problems, summary = [], {}
    for key, (alndir, r4dir) in SETS.items():
        ev = {(x["pair_id"], x["side"], x["residue"]): x for x in csv.DictReader(gzip.open(os.path.join(r4dir, "evaluation_residues.tsv.gz"), "rt"), delimiter="\t")}
        bpk = collections.defaultdict(lambda: [0, 0, 0])
        for b in csv.DictReader(gzip.open(os.path.join(r4dir, "base_pairs.tsv.gz"), "rt"), delimiter="\t"):
            if b["annotator"] != "FR3D":
                continue
            for r in (b["i"], b["j"]):
                k = bpk[(b["pair_id"], b["side"], r)]
                k[0] += 1
                k[1] += b["rfam_same_class"] == "yes"
                k[2] += b["star3d_same_class"] == "yes"
        pdir = R("results_browser", "data", key, "pairs")
        n = collections.Counter()
        for fn in sorted(os.listdir(pdir)):
            d = json.load(open(os.path.join(pdir, fn)))
            if d["status"] != "ok":
                continue
            pid = d["pair_id"]
            X = c1_atoms(os.path.join(alndir, pid + ".aln.pdb"))
            if len(X) != 2:
                problems.append(f"{key} {pid}: {len(X)} models")
                continue
            rf, s3 = [tuple(x) for x in d["rfam"]], [tuple(x) for x in d["star3d"]]
            shared = sorted(set(rf) & set(s3))
            for side, mi, oi, labels in (("A", 0, 1, [x[0] for x in d["A"]["residues"]]), ("B", 1, 0, [x[0] for x in d["B"]["residues"]])):
                M1 = {a: b for a, b in rf} if side == "A" else {b: a for a, b in rf}
                M2 = {a: b for a, b in s3} if side == "A" else {b: a for a, b in s3}
                sh = [(a, b) if side == "A" else (b, a) for a, b in shared]
                sh = [(m, o) for m, o in sh if m in X[mi] and o in X[oi]]
                idx = {x: i for i, x in enumerate(labels)}
                for r in labels:
                    pR, pS = M1.get(r), M2.get(r)
                    if pR == pS:
                        continue
                    row = ev.get((pid, side, r))
                    n["residues"] += 1
                    if row is None:
                        problems.append(f"{key} {pid} {side}{r}: not evaluated")
                        continue
                    near = [(m, o) for m, o in sh if abs(idx[m] - idx[r]) <= 10]
                    frame, pairs = ("local", near) if len(near) >= 5 else ("consensus", sh) if len(sh) >= 3 else ("none", None)
                    if frame != row["unbiased_frame"]:
                        problems.append(f"{key} {pid} {side}{r}: frame {frame} vs {row['unbiased_frame']}")
                        continue
                    n["frame_agrees"] += 1
                    if pairs:
                        dR, dS = fit_and_distances(X[mi], X[oi], pairs, r, (pR, pS))
                        for v, col in ((dR, "d_rfam_c1_unbiased"), (dS, "d_star3d_c1_unbiased")):
                            w = row[col]
                            ok = (v is None and w in ("", "None")) or (v is not None and w not in ("", "None") and abs(v - float(w)) < TOL)
                            n["distance_checked"] += 1
                            n["distance_agrees"] += ok
                            if not ok:
                                problems.append(f"{key} {pid} {side}{r} {col}: {v} vs {w}")
                    # STAR3D's own superposition: plain distance, no fit
                    for p, col in ((pR, "d_rfam_c1_star3d"), (pS, "d_star3d_c1_star3d")):
                        v = round(float(np.linalg.norm(X[mi][r] - X[oi][p])), 3) if p and r in X[mi] and p in X[oi] else None
                        w = row[col]
                        ok = (v is None and w in ("", "None")) or (v is not None and w not in ("", "None") and abs(v - float(w)) < TOL)
                        n["star3d_frame_checked"] += 1
                        n["star3d_frame_agrees"] += ok
                        if not ok:
                            problems.append(f"{key} {pid} {side}{r} {col}: {v} vs {w}")
                    k = bpk[(pid, side, r)]
                    ok = [int(row["bp_n_fr3d"]), int(row["bp_rfam_fr3d"]), int(row["bp_star3d_fr3d"])] == k
                    n["base_pairs_agree"] += ok
                    if not ok:
                        problems.append(f"{key} {pid} {side}{r}: base pairs {k} vs {row['bp_n_fr3d']},{row['bp_rfam_fr3d']},{row['bp_star3d_fr3d']}")
        n["evaluated_rows"] = len(ev)
        summary[key] = dict(n)
        json.dump(dict(checks=dict(n), problems=[p for p in problems if p.startswith(key)][:50]), open(os.path.join(r4dir, "evaluation_check.json"), "w"), indent=1)
        print(key, dict(n))
    if problems:
        print("\n".join(problems[:20]))
        sys.exit(f"{len(problems)} differences")


if __name__ == "__main__":
    main()
