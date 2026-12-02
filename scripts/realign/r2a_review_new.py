"""Realign R2a: structure review (mmCIF) for candidate intervals that v1 never reviewed, for intervals identical to several
seed rows that are aligned identically, and for matches of seed sequences containing IUPAC codes.

Reuses scripts/step2/s04_coordinates.interval_review unchanged. Inputs are v1 tables; nothing from v1 is modified.
IUPAC seed sequences (NC-IUB 1984; Cornish-Bowden 1985): every code matches the standard nucleotides it denotes
(R = A/G, Y = C/U, M = A/C, K = G/U, S = C/G, W = A/U, H = A/C/U, B = C/G/U, V = A/C/G, D = A/G/U, N = A/C/G/U).
A deposited residue must be one of these bases: a residue of unknown or absent base (component N) or a non-standard
residue never matches. Deposited residues are never converted.
Assignment to a seed row (regions the v1 screening could not assign, or assigned to a row shorter than the region):
the region is assigned to the seed row identical to the whole region (rows found only inside the region describe a
shorter molecule and are not alternatives). One such row: full_length_unique. Several such rows with the same gapped
sequence (the Rfam alignment is the same whichever is taken): identical_rows, the first row (sorted) represents them
and all are listed in equivalent_seed_rows. Several aligned differently, or none: not assignable (not reviewed).
Output: outputs_realign/r2/review_new.tsv
"""
import collections
import concurrent.futures as cf
import csv
import gzip
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "step2"))
import common as C  # noqa: E402
import s04_coordinates as X  # noqa: E402

ROOT = C.ROOT
V1S = os.path.join(ROOT, "site_v1_reference", "data", "step2_stages")
SNAP = os.path.join(ROOT, "outputs", "02_structure_preparation", "snapshots", "step2_r8")
OUT = os.path.join(ROOT, "outputs_realign", "r2")


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def seqres(path):
    d, cur = {}, None
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                cur = line[1:].split()[0]
            elif cur:
                d[cur] = line.strip()
                cur = None
    return d


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = X.load_rows()
    tax = C.Taxonomy()
    ph = {str(x) for x in C.policy()["species"]["placeholders_unresolved"]}
    iv = {r["candidate_id"]: r for r in rd(os.path.join(V1S, "interval_screening.tsv"))}
    cr = rd(os.path.join(SNAP, "chain_review.tsv"))
    todo = []
    for r in cr:
        if r["decision"].startswith("not_evaluated"):
            c = dict(iv[r["candidate_id"]])
            c["seed_row_id"] = r["seed_row_id"]
            todo.append(c)
        elif r["candidate_id"] in iv:
            c = dict(iv[r["candidate_id"]])
            fr = rows[c["family"]]
            whole = lambda x: fr[x]["ungapped_sequence"].upper() == c["interval_sequence"]  # noqa: E731
            shorter = c["screening_status"].startswith("resolved_by") and not whole(c["seed_row_id"])
            if r["decision"] != "not_primary_ambiguous_rows" and not shorter:
                continue
            full = sorted(x for x in c["matching_rows"].split(";") if x and whole(x))
            gapped = {fr[x]["original_gapped_sequence"].replace(".", "-").upper() for x in full}
            if len(full) == 1:
                c.update(seed_row_id=full[0], screening_status="full_length_unique", equivalent_seed_rows="")
            elif len(full) > 1 and len(gapped) == 1:
                c.update(seed_row_id=full[0], screening_status="identical_rows", equivalent_seed_rows=";".join(full))
            else:
                continue
            todo.append(c)

    # IUPAC matches: rows containing ambiguity codes, against candidate chains of the same family
    IU = {"A": "A", "C": "C", "G": "G", "U": "U", "N": "[ACGU]", "R": "[AG]", "Y": "[CU]", "M": "[AC]", "K": "[GU]", "S": "[CG]",
          "W": "[AU]", "H": "[ACU]", "B": "[CGU]", "V": "[ACG]", "D": "[AGU]"}
    sq = seqres(os.path.join(ROOT, "inputs", "pdb", "pdb_seqres.txt.gz"))
    chains = collections.defaultdict(list)
    for c in rd(os.path.join(V1S, "candidate_chains.tsv")):
        chains[c["family"]].append(c)
    nrows = []
    for fam, rs in rows.items():
        for rid, row in rs.items():
            u = row["ungapped_sequence"].upper()
            if set(u) <= set("ACGU") or not set(u) <= set(IU):
                continue
            pat = re.compile("(?=" + "".join(IU[ch] for ch in u) + ")")
            for c in chains.get(fam, []):
                s = sq.get(f"{c['pdb_id'].lower()}_{c['auth_chain']}", "")
                for m in pat.finditer(s):
                    lo = m.start() + 1
                    nrows.append(dict(candidate_id=f"{fam}__{c['pdb_id']}_{c['auth_chain']}__{lo}-{lo + len(u) - 1}",
                                      family=fam, pdb_id=c["pdb_id"], auth_chain=c["auth_chain"], seqres_start=lo,
                                      seqres_end=lo + len(u) - 1, seed_row_id=rid, deposited_sequence=s,
                                      screening_status="iupac_match", interval_sequence=s[lo - 1:lo - 1 + len(u)],
                                      seed_symbols="".join(sorted(set(u) - set("ACGU")))))
    print("v1 never-reviewed intervals:", len(todo), "| IUPAC intervals:", len(nrows))

    def literal_parent(d):
        # keep component N as N (deposited residue), never as a wildcard or a parent base
        for ch in d["chains"].values():
            for p in ch["positions"]:
                if p["mon"] == "N":
                    p["parent"] = "N"
            ch["parent_seq"] = "".join(p["parent"] for p in ch["positions"])
        return d

    orig = X.entry_data
    X.entry_data = lambda pdb: literal_parent(json.loads(json.dumps(orig(pdb))))

    def one(c):
        try:
            fam_rows = rows[c["family"]]
            if c.get("screening_status") == "iupac_match":
                fam_rows = dict(fam_rows)
                fam_rows[c["seed_row_id"]] = dict(fam_rows[c["seed_row_id"]], ungapped_sequence=c["interval_sequence"])
            rv = X.interval_review(c, fam_rows, tax, ph)
        except Exception as e:  # recorded, never silently dropped
            rv = dict(candidate_id=c["candidate_id"], mmcif_status="error", note=repr(e)[:300])
        rv.update(family=c["family"], pdb_id=c["pdb_id"], seed_row_id=c["seed_row_id"],
                  seqres_interval=f"{c['seqres_start']}-{c['seqres_end']}",
                  screening_status=c.get("screening_status", ""), interval_sequence=c.get("interval_sequence", ""),
                  seed_symbols=c.get("seed_symbols", ""), equivalent_seed_rows=c.get("equivalent_seed_rows", ""),
                  source=("iupac" if c.get("screening_status") == "iupac_match" else
                          "reassigned" if c.get("screening_status") in ("identical_rows", "full_length_unique") else "v1_not_evaluated"))
        return rv

    with cf.ThreadPoolExecutor(8) as ex:
        res = list(ex.map(one, todo + nrows))
    keys = []
    for r in res:
        keys += [k for k in r if k not in keys]
    with open(os.path.join(OUT, "review_new.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(res)
    print(collections.Counter(r.get("mmcif_status") for r in res))
    print(collections.Counter(r.get("technical_status") for r in res))


if __name__ == "__main__":
    main()
