"""Realign R2b: eligibility under the new rules and pair formation.

Eligible interval (chain region matched by an Rfam seed row). The criteria are grouped by the step of the methods that
applies them; a region is eligible only if it passes all of them, so the eligible set does not depend on their order.
  Step 2, sequence with a 3D structure:
    seed_row_not_assignable           assigned to the seed row identical to the whole region: the only such row
                                      (exact_unique, full_length_unique), or the one identified by an explicit Rfam
                                      annotation or by the chain's species when several such rows are aligned differently
                                      (v1 statuses), or any of several such rows aligned identically (identical_rows: the
                                      Rfam alignment does not depend on which row is taken); or an IUPAC match (every
                                      code, N included, = the standard bases it denotes). A letter-for-letter match
                                      takes precedence: an IUPAC match is used only for a region that no seed row matches
                                      letter for letter, and only if it is unique;
    match_not_confirmed_in_structure  the mmCIF deposited sequence confirms the interval;
    structure_unusable                the region has deposited coordinates that can be staged (v1 technical review).
  Step 3, wild type:
    documented_engineering            the RNA entity documents no engineering;
    seed_row_synthetic                the seed row is not a synthetic/placeholder-taxon sequence;
    unknown_or_abasic_residue         no residue of unknown or absent base (component N, e.g. an engineered abasic site):
                                      a natural RNA has a defined base at every position (decision 2 Dec 2026).
  Step 4, complete and unmodified:
    modified_nucleotide_in_region     no modified nucleotide (component N is assessed at Step 3);
    unobserved_residue_in_region      no unobserved residue;
    species_unknown                   the source organism resolves to a species (needed for pairing).
exclusion = the first failed criterion in this order (the step at which the region leaves the funnel);
all_exclusions = every failed criterion of that step and the later steps (blank for a region removed at Step 2, whose
structure data are not evaluated).
Pairs: same family, different interval sequences, different species, different PDB entries. One structure pair per
sequence pair: best (lowest) worse resolution, then best summed resolution, then stable IDs.
Outputs: outputs_realign/r2/{eligible_intervals.tsv, pairs.tsv, funnel.json}
"""
import collections
import csv
import itertools
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "step2"))
import common as C  # noqa: E402

ROOT = C.ROOT
V1S = os.path.join(ROOT, "site_v1_reference", "data", "step2_stages")
SNAP = os.path.join(ROOT, "outputs", "02_structure_preparation", "snapshots", "step2_r8")
OUT = os.path.join(ROOT, "outputs_realign", "r2")
OKSCREEN = {"exact_unique", "full_length_unique", "resolved_by_explicit_tag", "resolved_by_row_organism", "identical_rows",
            "iupac_match"}
USABLE = {"ready", "ready_with_coverage_flags"}
STEP2 = ("seed_row_not_assignable", "match_not_confirmed_in_structure", "structure_unusable")
PLACEHOLDER = {str(x) for x in C.policy()["species"]["placeholders_unresolved"]}


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def mon_of(token):
    m = re.match(r"^(.*?)(-?\d+)([A-Za-z]?)$", token.strip())
    return m.group(1) if m else token


def res(x):
    try:
        return float(str(x).split(";")[0])
    except ValueError:
        return 99.0          # no reported resolution (e.g. NMR) ranks last


def main():
    iv = {r["candidate_id"]: r for r in rd(os.path.join(V1S, "interval_screening.tsv"))}
    v1 = rd(os.path.join(SNAP, "chain_review.tsv"))
    new, iupac = {}, collections.defaultdict(list)
    for r in rd(os.path.join(OUT, "review_new.tsv")):
        # IUPAC matches are kept apart so that they never replace a letter-for-letter assignment of the same region
        if r.get("source") == "iupac":
            iupac[r["candidate_id"]].append(r)
        else:
            new[r["candidate_id"]] = r
    recs = []
    for r in v1:
        if r["decision"].startswith("not_evaluated") or r["candidate_id"] in new:
            n = dict(new.get(r["candidate_id"], {}))
            n["screening_status"] = n["screening_status"] if n.get("source") == "reassigned" else r["screening_status"]
            recs.append(n if n.get("candidate_id") else dict(r, mmcif_status="missing_review"))
        else:
            recs.append(dict(r))
    seen = {r.get("candidate_id") for r in recs}
    # an IUPAC-compatible match is used only where no seed sequence matches the region letter for letter, and only when
    # a single seed row matches it (otherwise the region cannot be assigned to one sequence)
    for cid, rs in sorted(iupac.items()):
        if cid in seen:
            continue
        r = dict(rs[0])
        if len({x["seed_row_id"] for x in rs}) > 1:
            r["screening_status"] = "iupac_ambiguous"
            r["seed_row_id"] = ";".join(sorted({x["seed_row_id"] for x in rs}))
        recs.append(r)
    for r in recs:
        r["interval_sequence"] = r.get("interval_sequence") or iv.get(r["candidate_id"], {}).get("interval_sequence", "")

    def failures(r):
        """Every failed criterion, in the order of the methods (Step 2, 3, 4)."""
        f = []
        if r.get("decision", "").startswith("not_primary") or r.get("screening_status") not in OKSCREEN:
            f.append("seed_row_not_assignable")
        if r.get("mmcif_status") != "ok" or str(r.get("mmcif_interval_confirmed")) != "True":
            f.append("match_not_confirmed_in_structure")
        if r.get("technical_status") not in USABLE:
            f.append("structure_unusable")
        if f:
            return f  # no confirmed region with coordinates: later criteria are not evaluated
        if str(r.get("doc_documented_engineering")) == "True":
            f.append("documented_engineering")
        tx = re.match(r"^URS[0-9A-F]+_(\d+)/", r.get("seed_row_id", ""))
        if tx and tx.group(1) in PLACEHOLDER:
            f.append("seed_row_synthetic")
        mods = [mon_of(t) for t in (r.get("modified_residues") or "").split(";") if t]
        if "N" in mods or "N" in r.get("interval_sequence", ""):
            f.append("unknown_or_abasic_residue")
        if any(m != "N" for m in mods):
            f.append("modified_nucleotide_in_region")
        if r.get("unobserved_residues"):
            f.append("unobserved_residue_in_region")
        if not r.get("species_taxid"):
            f.append("species_unknown")
        return f

    for r in recs:
        f = failures(r)
        r["exclusion"] = f[0] if f else ""
        r["all_exclusions"] = ";".join(f) if f and f[0] not in STEP2 else ""
    elig = [r for r in recs if not r["exclusion"]]
    funnel = collections.Counter(r["exclusion"] or "eligible" for r in recs)

    # pairs
    v1p = {}
    for p in rd(os.path.join(SNAP, "pairs_frozen.tsv")):
        v1p[frozenset((p["query_candidate"], p["target_candidate"]))] = (p["query_candidate"], p["target_candidate"])
    by = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in elig:
        by[r["family"]][r["interval_sequence"]].append(r)
    pairs = []
    possible = 0
    for fam, g in sorted(by.items()):
        for sa, sb in itertools.combinations(sorted(g), 2):
            possible += 1
            opts = [(a, b) for a in g[sa] for b in g[sb]
                    if a["pdb_id"] != b["pdb_id"] and a["species_taxid"] != b["species_taxid"]]
            if not opts:
                continue
            a, b = min(opts, key=lambda ab: (max(res(ab[0]["resolution"]), res(ab[1]["resolution"])),
                                             res(ab[0]["resolution"]) + res(ab[1]["resolution"]),
                                             ab[0]["candidate_id"], ab[1]["candidate_id"]))
            k = frozenset((a["candidate_id"], b["candidate_id"]))
            if k in v1p:
                q, t = v1p[k]
                a, b = (a, b) if a["candidate_id"] == q else (b, a)
            pairs.append(dict(family=fam, query_candidate=a["candidate_id"], target_candidate=b["candidate_id"],
                              query_pdb_chain=f"{a['pdb_id']}_{a['auth_chain']}", target_pdb_chain=f"{b['pdb_id']}_{b['auth_chain']}",
                              query_species=f"{a.get('species_name', '')} ({a['species_taxid']})",
                              target_species=f"{b.get('species_name', '')} ({b['species_taxid']})",
                              query_resolution=a["resolution"], target_resolution=b["resolution"],
                              query_seed_row=a["seed_row_id"], target_seed_row=b["seed_row_id"],
                              same_as_v1_pair="yes" if k in v1p else "no"))
    cols = ["candidate_id", "family", "pdb_id", "auth_chain", "label_asym_id", "seed_row_id", "screening_status",
            "equivalent_seed_rows", "seqres_interval", "interval_sequence", "species_taxid", "species_name", "method", "resolution",
            "deposited_length", "interval_length", "cropped_5prime", "cropped_3prime", "modified_residues",
            "unobserved_residues", "technical_status", "doc_description", "exclusion", "all_exclusions"]
    for name, data in (("candidate_review.tsv", recs), ("eligible_intervals.tsv", elig)):
        with open(os.path.join(OUT, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(data)
    with open(os.path.join(OUT, "pairs.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pairs[0]), delimiter="\t")
        w.writeheader()
        w.writerows(pairs)
    fams = collections.Counter(p["family"] for p in pairs)
    summary = dict(intervals_reviewed=len(recs), exclusions=dict(funnel), eligible_intervals=len(elig),
                   eligible_chains=len({(r["pdb_id"], r["auth_chain"]) for r in elig}),
                   eligible_entries=len({r["pdb_id"] for r in elig}),
                   eligible_sequences=sum(len(g) for g in by.values()), sequence_pairs_considered=possible,
                   pairs=len(pairs), families=len(fams), pairs_by_family=dict(sorted(fams.items())),
                   pairs_same_as_v1=sum(p["same_as_v1_pair"] == "yes" for p in pairs))
    json.dump(summary, open(os.path.join(OUT, "funnel.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
