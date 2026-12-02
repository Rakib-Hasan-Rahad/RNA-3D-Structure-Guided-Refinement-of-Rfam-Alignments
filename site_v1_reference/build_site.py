#!/usr/bin/env python3
"""Build the data files of the methodology site from the project files (standard library only).

    python3 build_site.py [--repo ../RfamAlign3D] [--stages-from "<old working folder>/outputs/02_structure_preparation"]

1. Copies the intermediate Step 2 stage files that are not in the repository (s01/s02 tables, checkpoint, ...)
   into data/step2_stages/ once, so the site keeps working without the original working folder.
2. Computes every count shown on the site from the files themselves -> data/facts.json (no typed numbers).
3. Lists the 570 pairs for the pair tracer -> data/pairs.json.
4. Finds every file the site links to (assets/content.js), checks it exists, and records size, rows and columns
   -> data/files.json. Missing files are printed and make the script exit 1.
"""
import argparse
import collections
import csv
import glob
import gzip
import json
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
csv.field_size_limit(1 << 30)
STAGE_FILES = ["discovery_evidence.tsv", "candidate_chains.tsv", "candidate_intervals.tsv", "family_discovery.tsv",
               "entry_metadata.tsv", "interval_screening.tsv", "possible_partner.json", "validation_sample.tsv",
               "wildcard_rescreen.tsv", "origin_queue_extra.tsv", "snapshot_comparison.tsv", "checkpoint.json",
               "pytest_results.txt", "prefetch_status.json", "sources_manifest.tsv"]


def rd(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def count_rows(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", errors="replace", newline="") as f:
        r = csv.reader(f, delimiter="," if re.search(r"\.csv(\.gz)?$", path) else "\t")
        header = next(r, [])
        n = sum(1 for _ in r)
    return header, n


def copy_stages(src, dst):
    os.makedirs(dst, exist_ok=True)
    for n in STAGE_FILES:
        d = os.path.join(dst, n)
        if os.path.exists(d):
            continue
        s = os.path.join(src, n)
        if not os.path.exists(s):
            print(f"  stage file not found in source: {n}")
            continue
        shutil.copy2(s, d)
        print(f"  copied {n}")


def facts(repo, stages):
    R = lambda *a: os.path.join(repo, *a)  # noqa: E731
    S = R("outputs/02_structure_preparation/snapshots/step2_r8")
    F = {}
    # Step 1
    v1 = json.load(open(R("outputs/01_inventory/validation.json")))
    fam = rd(R("outputs/01_inventory/families.tsv"))
    links = rd(R("outputs/01_inventory/row_pdb_links.tsv"))
    leads = rd(R("outputs/01_inventory/pdb_leads.tsv"))
    F["step1"] = {"families": len(fam), "seed_rows": v1["checks"]["seed_rows_total"], "links": len(links),
                  "link_rows": len({r["seed_row_id"] for r in links}),
                  "link_entries": len({r["pdb_id"] for r in links}),
                  "families_with_link": sum(1 for r in fam if int(r["linked_rows"] or 0) > 0),
                  "families_2plus_linked_seqs": sum(1 for r in fam if int(r["distinct_linked_sequences"] or 0) >= 2),
                  "leads": len(leads), "rows_non_acgu": v1["checks"]["rows_with_non_ACGU"],
                  "gates_pass": sum(1 for k, x in v1["checks"].items() if x is True)}
    # Step 2 stages
    st = {}
    if os.path.exists(os.path.join(stages, "discovery_evidence.tsv")):
        ev = rd(os.path.join(stages, "discovery_evidence.tsv"))
        st["evidence_records"] = len(ev)
        st["evidence_by_source"] = dict(collections.Counter(r["source"] for r in ev))
        cc = rd(os.path.join(stages, "candidate_chains.tsv"))
        st["candidate_chains"] = len(cc)
        st["candidate_entries"] = len({r["pdb_id"] for r in cc})
        st["chain_screening"] = dict(collections.Counter(r["screening"] for r in cc))
        ci = rd(os.path.join(stages, "candidate_intervals.tsv"))
        st["candidate_intervals"] = len(ci)
        st["interval_status"] = dict(collections.Counter(r["screening_status"] for r in ci))
        fd = rd(os.path.join(stages, "family_discovery.tsv"))
        st["family_discovery"] = dict(collections.Counter(r["discovery_status"] for r in fd))
        st["entry_metadata"] = len(rd(os.path.join(stages, "entry_metadata.tsv")))
        st["entry_status"] = dict(collections.Counter(r["status"] for r in rd(os.path.join(stages, "entry_metadata.tsv"))))
        st["wildcard_rescreen"] = len(rd(os.path.join(stages, "wildcard_rescreen.tsv")))
    F["stages"] = st
    se = rd(os.path.join(S, "sequence_evidence.tsv"))
    oc = rd(R("outputs/06_audit/step2_r8/origin_check_reconciliation.tsv"))
    F["origin"] = {"keys_current": len(se), "keys_ever": len(oc),
                   "outcomes": dict(collections.Counter(r["outcome"] for r in se)),
                   "routes": dict(collections.Counter(r["route"] for r in oc)),
                   "independence_basis": dict(collections.Counter(r["independence_basis"] or "(none)" for r in oc)),
                   "dispositions": dict(collections.Counter(r["disposition"] for r in oc))}
    hits = collections.Counter()
    for fp in glob.glob(R("cache/origin/*.json")) + glob.glob(R("cache/origin_exact_local/*.json")):
        for h in json.load(open(fp)).get("whole_chain_hits", []):
            hits[f'{h.get("independent")}|{h.get("independence_basis")}'] += 1
    F["origin"]["whole_chain_hits"] = dict(hits)
    cr = rd(os.path.join(S, "chain_review.tsv"))
    F["chain_review"] = {"rows": len(cr),
                         "decisions": dict(collections.Counter(r["decision"] for r in cr)),
                         "reasons": dict(collections.Counter(f'{r["decision"]}:{r["reason"]}' if r["reason"] else r["decision"] for r in cr)),
                         "technical": dict(collections.Counter(r["technical_status"] or "(not reviewed)" for r in cr)),
                         "species_basis": dict(collections.Counter(r["species_basis"] or "(none)" for r in cr))}
    pcs = collections.Counter()
    with open(os.path.join(S, "pair_candidates.tsv"), encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pcs[r["status"]] += 1
    F["pair_candidates"] = dict(pcs)
    fs = rd(os.path.join(S, "family_status.tsv"))
    F["family_outcomes"] = dict(collections.Counter(r["outcome"] for r in fs))
    ptr = rd(os.path.join(S, "pairs_to_run.tsv"))
    F["pairs"] = {"n": len(ptr), "by_family": dict(collections.Counter(f'{r["family"]} {r["family_id"]}' for r in ptr)),
                  "chains": len({r["query_candidate"] for r in ptr} | {r["target_candidate"] for r in ptr}),
                  "entries": len({r["query_pdb_chain"].split("_")[0] for r in ptr} | {r["target_pdb_chain"].split("_")[0] for r in ptr}),
                  "species": len({r["query_species"] for r in ptr} | {r["target_species"] for r in ptr}),
                  "seed_rows": len({r["query_seed_row"] for r in ptr} | {r["target_seed_row"] for r in ptr})}
    F["staged_files"] = len(glob.glob(os.path.join(S, "inputs_star3d", "*.pdb")))
    F["crosswalk_rows"] = count_rows(os.path.join(S, "residue_crosswalk.tsv.gz"))[1]
    F["reference_rows"] = count_rows(os.path.join(S, "rfam_pair_reference.tsv.gz"))[1]
    F["step2_gates"] = json.load(open(os.path.join(S, "validation.json"))).get("gates", {})
    # Step 3
    prov = rd(R("outputs/03_star3d/step2_r8/returned/run_provenance.tsv"))
    F["step3"] = {"runs": len(prov), "status": dict(collections.Counter(r["status"] for r in prov)),
                  "environment": dict(collections.Counter("Docker (star3d-runtime:1)" if "colima" in r["execution_environment"] or "docker" in r["execution_environment"].lower() else "native Linux x86_64 batch host" for r in prov)),
                  "source": dict(collections.Counter(r["source"] for r in prov)),
                  "identity_ok": sum(1 for r in prov if r["identity_matches_final_job"] == "True"),
                  "preprocess_dirs": len(os.listdir(R("outputs/03_star3d/step2_r8/returned/preprocess")))}
    # Step 4
    om = json.load(open(R("outputs/04_comparison/step2_r8/overall/overall_metric.json")))
    ro = rd(R("outputs/04_comparison/step2_r8/run_outcomes.tsv"))
    F["step4"] = {"overall": om["overall"], "sets": om["sets"], "checks": om["checks"],
                  "aligned_pairs": sum(1 for r in ro if r["step4_status"].startswith("scored") or r["step3_status"] == "valid_alignment"),
                  "aligned_families": len({r["family"] for r in ro if r["step3_status"] == "valid_alignment"}),
                  "regions": count_rows(R("outputs/04_comparison/step2_r8/regions.tsv"))[1],
                  "residue_rows": count_rows(R("outputs/04_comparison/step2_r8/residue_comparisons.tsv.gz"))[1],
                  "family_overall": rd(R("outputs/04_comparison/step2_r8/overall/family_overall.tsv"))}
    diag = rd(R("outputs/04_comparison/step2_r8/diagnostics/disagreement_diagnostics.tsv.gz"))
    F["step4"]["patterns"] = dict(collections.Counter(r["pattern"] for r in diag))
    F["step4"]["offsets"] = dict(collections.Counter(r["offset"] for r in diag).most_common(12))
    # Step 6
    F["step6"] = {"claims": rd(R("outputs/06_audit/step2_r8/claim_evidence.tsv")),
                  "region_summary": json.load(open(R("outputs/06_audit/step2_r8/region_summary.json"))),
                  "nc_summary": json.load(open(R("outputs/06_audit/step2_r8/noncanonical_attribution/summary.json")))}
    # funnel
    fo = F["family_outcomes"]
    with_cand = len(fs) - fo.get("no_candidate_in_searched_sources", 0)
    exact = with_cand - fo.get("candidate_found_no_exact_seed_match", 0)
    two = exact - fo.get("exact_match_single_sequence_no_pair_possible", 0)
    diffsp = two - fo.get("no_different_species_pair_possible", 0)
    F["funnel"] = {
        "families": [["Rfam 15.1 families", len(fs)], ["with a candidate PDB chain", with_cand],
                     ["with a chain matching a whole seed row exactly", exact],
                     ["with ≥2 distinct matched sequences", two], ["with a possible different-species pair", diffsp],
                     ["with an eligible pair (cohort)", fo.get("eligible_pairs_selected", 0)],
                     ["with ≥1 STAR3D alignment", F["step4"]["aligned_families"]]],
        "chains": [["candidate chains screened", st.get("candidate_chains", 0)],
                   ["chain intervals reviewed (exact seed-row match)", len(cr)],
                   ["verified natural origin", F["chain_review"]["decisions"].get("verified_natural", 0)],
                   ["staged for STAR3D (in a selected pair)", F["staged_files"]]],
        "pairs": [["chain combinations considered", sum(pcs.values())],
                  ["eligible combinations (both members pass)", pcs.get("selected", 0) + pcs.get("eligible_alternate", 0)],
                  ["selected pairs (one per sequence pair)", len(ptr)],
                  ["valid STAR3D alignments", F["step3"]["status"].get("valid_alignment", 0)]]}
    return F


AMBIG_TSV = os.path.join("derived", "ambiguous_seed_rows.tsv")


def ambiguous_rows(repo, stages):
    """Every Rfam 15.1 seed row with a symbol other than A/C/G/U (IUPAC ambiguity codes such as N, R, Y), with the
    line number of the row in the raw Rfam.seed file, the positions of the codes, any explicit PDB link of the row and
    any PDB chain that matched the row only when unknown letters were allowed to match anything (s01 diagnostic).
    Written to data/step2_stages/derived/ambiguous_seed_rows.tsv; returns the counts shown on the site."""
    R = lambda *a: os.path.join(repo, *a)  # noqa: E731
    rows, total = {}, 0
    with gzip.open(R("outputs/01_inventory/seed_rows.jsonl.gz"), "rt", encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            total += 1
            if r["non_ACGU_symbols"]:
                rows[(r["family"], r["seed_row_id"])] = r
    # line numbers in the raw seed file (identical to the decompressed Rfam.seed)
    lineno, fam = {}, None
    with gzip.open(R("inputs/rfam/15.1/Rfam.seed.gz"), "rt", encoding="latin-1") as f:
        for n, line in enumerate(f, 1):
            if line.startswith("#=GF AC"):
                fam = line.split()[2]
            elif line.strip() and not line.startswith("#") and not line.startswith("//"):
                key = (fam, line.split()[0])
                if key in rows and key not in lineno:
                    lineno[key] = n
    links = collections.defaultdict(list)
    for r in rd(R("outputs/01_inventory/row_pdb_links.tsv")):
        links[(r["family"], r["seed_row_id"])].append(f'{r["pdb_id"]}_{r["chain_id"]}')
    wild = collections.defaultdict(list)
    cc = os.path.join(stages, "candidate_chains.tsv")
    if os.path.exists(cc):
        for r in rd(cc):
            d = r.get("diagnostic") or ""
            if not d.startswith("wildcard_only:"):
                continue
            for part in d[len("wildcard_only:"):].split(";"):
                m = re.match(r"(\S+)@\d+ row_unknown=(\S+) deposited_unknown=(\S+)", part)
                if m and m.group(2) != "-":
                    wild[(r["family"], m.group(1))].append(f'{r["pdb_id"]}_{r["auth_chain"]} (chain has {m.group(3)})')
    out = os.path.join(stages, AMBIG_TSV)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    letters = collections.Counter()
    with open(out, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["family", "seed_row_id", "rfam_seed_line", "ungapped_length", "ambiguity_codes", "n_codes",
                    "positions_in_row", "explicit_pdb_links", "pdb_chains_matching_only_with_wildcards",
                    "ungapped_sequence"])
        for key in sorted(rows, key=lambda k: lineno.get(k, 0)):
            r = rows[key]
            s = r["ungapped_sequence"]
            pos = [str(i + 1) for i, c in enumerate(s) if c not in "ACGU"]
            letters.update(c for c in s if c not in "ACGU")
            w.writerow([key[0], key[1], lineno.get(key, ""), len(s), r["non_ACGU_symbols"], len(pos), ",".join(pos),
                        ";".join(links.get(key, [])), ";".join(wild.get(key, [])), s])
    return {"rows": len(rows), "total_rows": total, "matchable_rows": total - len(rows), "families": len({k[0] for k in rows}),
            "letters": ", ".join(f"{c} {n}" for c, n in letters.most_common()),
            "one_code": sum(1 for r in rows.values() if sum(c not in "ACGU" for c in r["ungapped_sequence"]) == 1),
            "with_link": sum(1 for k in rows if k in links),
            "with_wildcard_chain": sum(1 for k in rows if k in wild),
            "wildcard_chains": len({c for v in wild.values() for c in v}),
            "missing_line": sum(1 for k in rows if k not in lineno)}


def pairs(repo):
    S = os.path.join(repo, "outputs/02_structure_preparation/snapshots/step2_r8")
    ro = {r["pair_id"]: r for r in rd(os.path.join(repo, "outputs/04_comparison/step2_r8/run_outcomes.tsv"))}
    po = {r["pair_id"]: r for r in rd(os.path.join(repo, "outputs/04_comparison/step2_r8/overall/pair_overall.tsv"))}
    out = []
    for r in rd(os.path.join(S, "pairs_to_run.tsv")):
        o, p = ro.get(r["pair_id"], {}), po.get(r["pair_id"])
        rate = ""
        if p:
            d = sum(int(p[k]) for k in ("different_partner", "rfam_only", "star3d_only"))
            den = d + int(p["same_partner"])
            rate = round(100 * d / den, 1) if den else ""
        out.append({"id": r["pair_id"], "family": r["family"], "fid": r["family_id"],
                    "q": r["query_pdb_chain"], "t": r["target_pdb_chain"],
                    "qc": r["query_candidate"], "tc": r["target_candidate"],
                    "qs": r["query_species"], "ts": r["target_species"],
                    "qr": r["query_seed_row"], "tr": r["target_seed_row"],
                    "qstem": r["query_stem"], "tstem": r["target_stem"],
                    "status": o.get("step3_status", ""), "rmsd": o.get("rmsd", ""), "rate": rate})
    return out


def files(repo, stages):
    src = open(os.path.join(HERE, "assets", "content.js"), encoding="utf-8").read()
    src += open(os.path.join(HERE, "assets", "app.js"), encoding="utf-8").read()
    io = open(os.path.join(HERE, "assets", "io.js"), encoding="utf-8").read()
    # resolve the simple string constants of io.js (const X = "a" + Y + "b";) so built paths are checked too
    consts = {}
    for name, expr in re.findall(r'const (\w+) = ((?:"[^"]*"|\w+)(?:\s*\+\s*(?:"[^"]*"|\w+))*);', io):
        parts = re.findall(r'"([^"]*)"|(\w+)', expr)
        consts[name] = "".join(a if a or not b else consts.get(b, "") for a, b in parts)
    for _ in range(3):
        for name, val in consts.items():
            io = re.sub(r'\b%s\s*\+\s*"' % name, '"' + val.replace("\\", "\\\\"), io)
    src += io
    refs = sorted(set(re.findall(r"\b((?:repo|stages):[A-Za-z0-9_./\-()]+[A-Za-z0-9_/\-])", src)))
    roots = {"repo": repo, "stages": stages}
    meta, missing = {}, []
    for ref in refs:
        if "{" in ref:
            continue
        k, rel = ref.split(":", 1)
        fp = os.path.join(roots[k], rel)
        if not os.path.exists(fp):
            missing.append(ref)
            continue
        m = {"bytes": os.path.getsize(fp) if os.path.isfile(fp) else 0, "dir": os.path.isdir(fp)}
        if m["dir"]:
            m["entries"] = len([n for n in os.listdir(fp) if not n.startswith(".")])
        elif re.search(r"\.(tsv|csv)(\.gz)?$", fp):
            h, n = count_rows(fp)
            m["rows"], m["columns"] = n, h
        elif fp.endswith(".jsonl.gz"):
            with gzip.open(fp, "rt") as f:
                m["rows"] = sum(1 for _ in f)
        meta[ref] = m
    return meta, missing


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=os.path.join(HERE, "..", "RfamAlign3D"))
    ap.add_argument("--stages-from", default=os.path.join(HERE, "..", "Phase 1", "Codebase", "SQARMA",
                                                          " RfamVSTAR3D findings", "outputs", "02_structure_preparation"))
    a = ap.parse_args()
    repo = os.path.realpath(a.repo)
    stages = os.path.join(HERE, "data", "step2_stages")
    os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
    print("1. stage files")
    if os.path.isdir(a.stages_from):
        copy_stages(a.stages_from, stages)
    else:
        print("  source folder not found; keeping data/step2_stages as is")
    print("2. facts")
    fx = facts(repo, stages)
    fx["ambig"] = ambiguous_rows(repo, stages)
    print("  ambiguity-code seed rows:", fx["ambig"])
    json.dump(fx, open(os.path.join(HERE, "data", "facts.json"), "w"), indent=1)
    print("3. pairs")
    json.dump(pairs(repo), open(os.path.join(HERE, "data", "pairs.json"), "w"))
    print("4. linked files")
    meta, missing = files(repo, stages)
    json.dump(meta, open(os.path.join(HERE, "data", "files.json"), "w"), indent=0)
    print(f"  {len(meta)} linked files/folders found")
    for m in missing:
        print("  MISSING", m)
    sys.exit(1 if missing else 0)


if __name__ == "__main__":
    main()
