# Compare STAR3D correspondences: cropped vs full (uncropped) input, restricted to the compared interval.
# usage: python3 compare.py <cropcheck dir> <production runs dir>
import json, os, sys, csv, collections

O, PROD = sys.argv[1:]
plan = json.load(open(f"{O}/plan.json"))
staged = {r["star3d_id"]: r for r in json.load(open(f"{O}/staged_full.json"))}


def parse(p):
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        return None
    m = set()
    for l in open(p):
        if "<->" in l and not l.startswith("#"):
            a, b = l.strip().split("<->")
            m.add((a.split(":", 1)[1], b.split(":", 1)[1]))
    return m


rows = []
for q in plan["pairs"]:
    pid = q["pair_id"]
    ia, ib = set(staged[q["a_id"]]["interval_auth"]), set(staged[q["b_id"]]["interval_auth"])
    prod = parse(f"{PROD}/{pid}/out/{pid}__forward.aln")
    crop = parse(f"{O}/remote/aln/crop/{pid}.aln")
    full = parse(f"{O}/remote/aln/full/{pid}.aln")
    r = dict(pair_id=pid, family=q["pair_id"].split("__")[0],
             a_cut=staged[q["a_id"]]["cropped_res"], b_cut=staged[q["b_id"]]["cropped_res"],
             prod_n=len(prod) if prod is not None else "", crop_n=len(crop) if crop is not None else "",
             rerun_equals_production=(crop == prod) if (crop is not None and prod is not None) else "")
    if crop is None or full is None:
        r["status"] = "missing_alignment_" + ("crop" if crop is None else "full")
        rows.append(r); continue
    fin = {x for x in full if x[0] in ia and x[1] in ib}
    cross = {x for x in full if (x[0] in ia) != (x[1] in ib)}
    out = {x for x in full if x[0] not in ia and x[1] not in ib}
    same = crop & fin
    r.update(status="ok", full_n=len(full), full_inside_n=len(fin), full_cross_boundary_n=len(cross), full_outside_n=len(out),
             shared=len(same), only_crop=len(crop - fin), only_full_inside=len(fin - crop),
             identical_inside=(crop == fin),
             jaccard=round(len(same) / len(crop | fin), 4) if (crop | fin) else 1.0)
    rows.append(r)

keys = sorted({k for r in rows for k in r}, key=lambda k: list(rows[0]).index(k) if k in rows[0] else 99)
w = csv.DictWriter(open(f"{O}/cropcheck_results.tsv", "w"), fieldnames=keys, delimiter="\t", extrasaction="ignore")
w.writeheader(); w.writerows(rows)

ok = [r for r in rows if r["status"] == "ok"]
print("pairs:", len(rows), "| compared:", len(ok), "| status:", dict(collections.Counter(r["status"] for r in rows)))
print("rerun crop == production crop:", sum(r["rerun_equals_production"] is True for r in rows), "of",
      sum(r["rerun_equals_production"] != "" for r in rows))
ident = [r for r in ok if r["identical_inside"]]
print("identical correspondences inside the interval (crop vs full):", len(ident), "of", len(ok))
tot_c = sum(r["crop_n"] for r in ok); tot_s = sum(r["shared"] for r in ok)
print("correspondences: cropped total", tot_c, "| shared with full", tot_s, f"({100*tot_s/tot_c:.2f}%)",
      "| only in cropped", sum(r["only_crop"] for r in ok), "| only in full", sum(r["only_full_inside"] for r in ok))
print("full-run correspondences crossing the boundary (interval <-> cut residue):", sum(r["full_cross_boundary_n"] for r in ok),
      "| both outside:", sum(r["full_outside_n"] for r in ok))
diff = sorted([r for r in ok if not r["identical_inside"]], key=lambda r: r["jaccard"])
print("pairs that differ by family:", dict(collections.Counter(r["family"] for r in diff)))
for r in diff[:12]:
    print(f"  {r['pair_id'][:75]:75s} cut a/b={r['a_cut']}/{r['b_cut']} crop={r['crop_n']} fullIn={r['full_inside_n']} shared={r['shared']} J={r['jaccard']}")
big = [r for r in ok if max(r["a_cut"], r["b_cut"]) > 20]
print("pairs with a large crop (>20 nt):", len(big), "| identical:", sum(r["identical_inside"] for r in big))
