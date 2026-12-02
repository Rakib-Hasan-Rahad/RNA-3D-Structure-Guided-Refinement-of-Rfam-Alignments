"""Realign R3: STAR3D job list for the selected pairs (outputs_realign/r3/jobs.tsv; STAR3D default parameters) and the
runner inputs for pairs that have no alignment yet (outputs_realign/r3/upload/<run>/align.txt, pre.txt, PDB/; runner:
outputs_realign/r3/returned/star3d_runner.py, which passes only -o and -p). The supplementary analysis with
minimum stack size 2 keeps its own job list in outputs_realign/min_stack_2.

One job per selected pair (r2/pairs.tsv): RNA A = query, RNA B = target, STAR3D identifiers and chain labels from
r2/staged.tsv. Jobs of earlier runs whose pair is no longer selected are kept in jobs.tsv as the record of what was
run (the comparison uses only the selected pairs). A pair needs a run when outputs_realign/r3/aln has no
<pair_id>.aln and the job is not recorded as 'no similar stacks' (r4/pairs.tsv status).
usage: python3 r3_jobs.py [run_name]      (run_name: folder under r3/upload for the new jobs)
"""
import csv
import os
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R2, R3 = os.path.join(ROOT, "outputs_realign", "r2"), os.path.join(ROOT, "outputs_realign", "r3")
COLS = ["pair_id", "family", "query_candidate", "target_candidate", "a_star3d_id", "a_chain", "b_star3d_id", "b_chain", "alignment"]


def rd(p):
    return list(csv.DictReader(open(p, newline=""), delimiter="\t"))


def main():
    run = sys.argv[1] if len(sys.argv) > 1 else ""
    st = {r["candidate_id"]: r for r in rd(os.path.join(R2, "staged.tsv"))}
    jp = os.path.join(R3, "jobs.tsv")
    old = {(j["query_candidate"], j["target_candidate"]): j for j in rd(jp)} if os.path.exists(jp) else {}
    r4 = os.path.join(ROOT, "outputs_realign", "r4", "pairs.tsv")
    nostack = {p["pair_id"] for p in rd(r4) if p["status"] != "ok"} if os.path.exists(r4) else set()
    jobs, new = [], []
    for p in rd(os.path.join(R2, "pairs.tsv")):
        a, b = st[p["query_candidate"]], st[p["target_candidate"]]
        j = dict(pair_id=f"{p['family']}__{a['stem']}__vs__{b['stem']}", family=p["family"],
                 query_candidate=p["query_candidate"], target_candidate=p["target_candidate"],
                 a_star3d_id=a["star3d_id"], a_chain=a["staged_chain"], b_star3d_id=b["star3d_id"], b_chain=b["staged_chain"],
                 alignment=os.environ.get("REALIGN_RUN_LABEL", "run_now"))
        k = (p["query_candidate"], p["target_candidate"])
        if k in old:
            assert all(old[k][c] == j[c] for c in COLS[:-1]), f"job differs from the recorded run: {k}"
            j = old[k]
        elif not os.path.exists(os.path.join(R3, "aln", j["pair_id"] + ".aln")) and j["pair_id"] not in nostack:
            new.append(j)
        jobs.append(j)
    sel = {(j["query_candidate"], j["target_candidate"]) for j in jobs}
    jobs += [j for k, j in old.items() if k not in sel]  # earlier runs, pair no longer selected
    with open(os.path.join(R3, "jobs.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(jobs)
    print(f"{len(jobs)} jobs ({len(jobs) - len(sel)} not selected any more); {len(new)} pairs need a STAR3D run")
    if new and run:
        up = os.path.join(R3, "upload", run)
        os.makedirs(os.path.join(up, "PDB"), exist_ok=True)
        ids = {}
        with open(os.path.join(up, "align.txt"), "w") as f:
            for j in new:
                f.write(f"star {j['pair_id']} {j['a_star3d_id']} {j['a_chain']} {j['b_star3d_id']} {j['b_chain']}\n")
                ids[j["a_star3d_id"]], ids[j["b_star3d_id"]] = j["a_chain"], j["b_chain"]
        with open(os.path.join(up, "pre.txt"), "w") as f:
            f.writelines(f"{i} {c}\n" for i, c in sorted(ids.items()))
        stem = {r["star3d_id"]: r["stem"] for r in st.values()}
        for i in ids:
            shutil.copy2(os.path.join(R2, "inputs_star3d", stem[i] + ".pdb"), os.path.join(up, "PDB", i + ".pdb"))
        print("runner inputs:", up)


if __name__ == "__main__":
    main()
