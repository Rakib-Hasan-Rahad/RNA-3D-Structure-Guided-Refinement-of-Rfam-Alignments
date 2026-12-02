"""Realign R2d: counts of the data-collection funnel (Figure 1, results and methodology websites), computed from files.

Stages follow the steps of the methods; each stage is the set of regions passing every criterion of its step and of the
earlier steps (criteria and their grouping are defined in r2b_select.py), so the counts do not depend on the order in
which criteria are checked.
  rfam        Rfam 15.1 seed alignments: families and seed sequences (inputs/rfam/15.1/Rfam.seed.gz)
  candidates  PDB chains named by Rfam for a family (Step 2, v1 candidate_chains.tsv)
  with_3d     Step 2: region identical to one seed sequence, assigned to it, confirmed in the mmCIF, with coordinates
  wild_type   Step 3: in addition, no documented engineering, no synthetic seed sequence, no unknown/abasic residue
  usable      Step 4: in addition, no modified nucleotide, no unobserved residue, species known (= eligible regions)
  pairs       Step 5: pairs formed (outputs_realign/r2/pairs.tsv)
  aligned     Step 7: pairs aligned by STAR3D (outputs_realign/r4/pairs.tsv)
excluded    regions removed, by the criterion at which they leave the funnel (first failed criterion in method order).
failing     regions failing each criterion of Steps 3-4 among regions that pass Step 2 (a region can fail several).
Sequences = distinct region sequences per family; chains = distinct (PDB entry, chain); entries = distinct PDB entries.
Output: outputs_realign/r2/funnel_figure.json
"""
import collections
import csv
import gzip
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R2 = os.path.join(ROOT, "outputs_realign", "r2")
STEP2 = ("seed_row_not_assignable", "match_not_confirmed_in_structure", "structure_unusable")
STEP3 = ("documented_engineering", "seed_row_synthetic", "unknown_or_abasic_residue")
STEP4 = ("modified_nucleotide_in_region", "unobserved_residue_in_region", "species_unknown")


def rd(p):
    return list(csv.DictReader(open(p, newline=""), delimiter="\t"))


def rfam_counts(path):
    fams, rows, seen = 0, 0, set()
    with gzip.open(path, "rt", encoding="latin-1") as f:
        for line in f:
            if line.startswith("#=GF AC"):
                fams += 1
                seen = set()
            elif line.strip() and not line.startswith(("#", "//")):
                name = line.split()[0]
                if name not in seen:
                    seen.add(name)
                    rows += 1
    return dict(families=fams, seed_rows=rows)


def stage(rs):
    seqs = {(r["family"], r["interval_sequence"]) for r in rs}
    return dict(families=len({r["family"] for r in rs}), sequences=len(seqs),
                chains=len({(r["pdb_id"], r["auth_chain"]) for r in rs}), entries=len({r["pdb_id"] for r in rs}))


def main():
    cand = rd(os.path.join(ROOT, "site_v1_reference", "data", "step2_stages", "candidate_chains.tsv"))
    rev = rd(os.path.join(R2, "candidate_review.tsv"))
    out = dict(rfam=rfam_counts(os.path.join(ROOT, "inputs", "rfam", "15.1", "Rfam.seed.gz")),
               candidates=dict(families=len({c["family"] for c in cand}),
                               chains=len({(c["pdb_id"], c["auth_chain"]) for c in cand}),
                               entries=len({c["pdb_id"] for c in cand})))
    s2 = [r for r in rev if r["exclusion"] not in STEP2]
    s3 = [r for r in s2 if r["exclusion"] not in STEP3]
    s4 = [r for r in s3 if not r["exclusion"]]
    assert all(r["exclusion"] in STEP4 for r in s3 if r["exclusion"])
    out.update(with_3d=stage(s2), wild_type=stage(s3), usable=stage(s4))
    ex = collections.Counter(r["exclusion"] or "eligible" for r in rev)
    out["excluded"] = {k: ex[k] for k in ("eligible",) + STEP2 + STEP3 + STEP4}
    fail = collections.Counter(c for r in s2 for c in r["all_exclusions"].split(";") if c)
    out["failing"] = {k: fail[k] for k in STEP3 + STEP4}
    # regions assigned by the full-length and identical-row rules (r2a/r2b) and how many of them pass every criterion
    re_ = [r for r in rev if r["screening_status"] in ("full_length_unique", "identical_rows")]
    out["reassigned"] = dict(assigned=len(re_), eligible=sum(not r["exclusion"] for r in re_),
                             full_length_unique=sum(r["screening_status"] == "full_length_unique" for r in re_),
                             identical_rows=sum(r["screening_status"] == "identical_rows" for r in re_))
    pairs = rd(os.path.join(R2, "pairs.tsv"))
    out["pairs"] = dict(pairs=len(pairs), families=len({p["family"] for p in pairs}))
    r4 = os.path.join(ROOT, "outputs_realign", "r4", "pairs.tsv")
    if os.path.exists(r4):
        ok = [p for p in rd(r4) if p["status"] == "ok"]
        out["aligned"] = dict(pairs=len(ok), families=len({p["family"] for p in ok}))
    json.dump(out, open(os.path.join(R2, "funnel_figure.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
