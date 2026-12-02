"""Realign R2c: STAR3D input files for every chain in the new pairs.

A v1 staged file (and its residue conversion table) is reused when the same interval was staged in v1; otherwise the
chain is staged with the unchanged v1 function s05_select_prepare.stage(): first model, first alternate conformation,
residues of the matched interval only (coordinates copied unchanged), author numbering kept.
With REALIGN_FRESH=1 no earlier file is reused: every chain is staged now.
Outputs: outputs_realign/r2/inputs_star3d/<stem>.pdb + <stem>.conversion.tsv, staged.tsv
"""
import csv
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "step2"))
import common as C  # noqa: E402
import s05_select_prepare as S  # noqa: E402
import s04_coordinates as X  # noqa: E402
import concurrent.futures as cf

ROOT = C.ROOT
SNAP_IN = os.path.join(ROOT, "outputs", "02_structure_preparation", "snapshots", "step2_r8", "inputs_star3d")
OUT = os.path.join(ROOT, "outputs_realign", "r2")
DST = os.path.join(OUT, "inputs_star3d")


def main():
    os.makedirs(DST, exist_ok=True)
    el = {r["candidate_id"]: r for r in csv.DictReader(open(os.path.join(OUT, "eligible_intervals.tsv")), delimiter="\t")}
    pairs = list(csv.DictReader(open(os.path.join(OUT, "pairs.tsv")), delimiter="\t"))
    need = sorted({p[k] for p in pairs for k in ("query_candidate", "target_candidate")})
    # REALIGN_FRESH=1: every chain is staged now from its mmCIF entry; no earlier staged file is copied
    v1 = {} if os.environ.get("REALIGN_FRESH") == "1" else {f.lower(): f for f in os.listdir(SNAP_IN)}
    v1sha = {r["candidate_id"]: r.get("mmcif_sha256", "") for r in csv.DictReader(open(os.path.join(
        ROOT, "outputs", "02_structure_preparation", "snapshots", "step2_r8", "chain_review.tsv")), delimiter="\t")}
    todo = sorted({el[c]["pdb_id"] for c in need if (S.stem_for(dict(family=el[c]["family"], pdb_id=el[c]["pdb_id"],
                   auth_chain=el[c]["auth_chain"], seqres_start=el[c]["seqres_interval"].split("-")[0],
                   seqres_end=el[c]["seqres_interval"].split("-")[1])) + ".pdb").lower() not in v1})
    with cf.ThreadPoolExecutor(8) as ex:
        list(ex.map(X.download, todo))
    print("structures downloaded/checked:", len(todo))
    rows = []
    for cid in need:
        r = el[cid]
        lo, hi = r["seqres_interval"].split("-")
        c = dict(candidate_id=cid, family=r["family"], pdb_id=r["pdb_id"], auth_chain=r["auth_chain"],
                 seqres_start=lo, seqres_end=hi, seed_row_id=r["seed_row_id"])
        stem = S.stem_for(c)
        alias = r["auth_chain"] if len(r["auth_chain"]) == 1 else "A"
        if (stem + ".pdb").lower() in v1 and (stem + ".conversion.tsv").lower() in v1:
            for ext in (".pdb", ".conversion.tsv"):
                shutil.copy2(os.path.join(SNAP_IN, v1[(stem + ext).lower()]), os.path.join(DST, stem + ext))
            how, ok = "reused_v1_file", True
        else:
            rv = dict(label_asym_id=r["label_asym_id"], auth_chain=r["auth_chain"])
            info, _ = S.stage(c, rv, None, DST)
            how, ok, alias = "staged_now", info["reader_ok"], info["staged_chain"]
        src = X.mmcif_path(r["pdb_id"])
        same = (C.sha256(src) == v1sha.get(cid)) if (os.path.exists(src) and v1sha.get(cid)) else ""
        rows.append(dict(candidate_id=cid, mmcif_same_as_reviewed=same, stem=stem, star3d_id=stem.lower(), staged_chain=alias, how=how,
                         reader_ok=ok, sha256=C.sha256(os.path.join(DST, stem + ".pdb"))))
    with open(os.path.join(OUT, "staged.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    import collections
    print(len(rows), "chains", collections.Counter(r["how"] for r in rows), "reader_ok:", sum(r["reader_ok"] in (True, "True") for r in rows))


if __name__ == "__main__":
    main()
