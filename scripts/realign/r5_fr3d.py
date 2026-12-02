"""Realign R5: FR3D base-pair annotation (pinned fr3d-python 288f98c, defaults, first model) of every chain in the new
pairs. A v1 annotation file is reused when it already covers the chain; otherwise the entry is annotated now,
restricted to the needed chains. Output: outputs_realign/r5/fr3d/<PDB>_basepair.txt (+ manifest)."""
import collections, csv, gzip, hashlib, os, shutil, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = f"{ROOT}/outputs_realign/r5/fr3d"; V1 = f"{ROOT}/outputs/06_audit/step2_r8/fr3d"; TMP = f"{ROOT}/outputs_realign/r5/_tmp"
el = {r["candidate_id"]: r for r in csv.DictReader(open(f"{ROOT}/outputs_realign/r2/eligible_intervals.tsv"), delimiter="\t")}
st = list(csv.DictReader(open(f"{ROOT}/outputs_realign/r2/staged.tsv"), delimiter="\t"))
need = collections.defaultdict(set)
for s in st:
    need[el[s["candidate_id"]]["pdb_id"]].add(el[s["candidate_id"]]["auth_chain"])
v1chains = {r["pdb"]: set(r["chains"].split(",")) for r in csv.DictReader(open(f"{V1}/fr3d_manifest.tsv"), delimiter="\t")}
os.makedirs(f"{TMP}/in", exist_ok=True)
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
# annotations already made by this script are kept when they cover the needed chains (same pinned FR3D, same input)
prev = {}
FRESH = os.environ.get("REALIGN_FRESH") == "1"  # every entry annotated now; nothing reused
if FRESH:
    v1chains = {}
elif os.path.exists(f"{OUT}/fr3d_manifest.tsv"):
    prev = {r["pdb"]: r for r in csv.DictReader(open(f"{OUT}/fr3d_manifest.tsv"), delimiter="\t") if r["how"] in ("reused_v1", "annotated_now")}
man = []
for pdb in sorted(need):
    dst = f"{OUT}/{pdb}_basepair.txt"
    if pdb in prev and need[pdb] <= set(prev[pdb]["chains"].split(",")) and os.path.exists(dst):
        man.append(dict(pdb=pdb, chains=",".join(sorted(need[pdb])), how=prev[pdb]["how"])); continue
    if pdb in v1chains and need[pdb] <= v1chains[pdb]:
        shutil.copy2(f"{V1}/{pdb}_basepair.txt", dst); man.append(dict(pdb=pdb, chains=",".join(sorted(need[pdb])), how="reused_v1")); continue
    src = f"{ROOT}/cache/mmcif/{pdb}.cif.gz"
    cif = f"{TMP}/in/{pdb}.cif"
    with gzip.open(src, "rb") as fi, open(cif, "wb") as fo:
        shutil.copyfileobj(fi, fo)
    r = subprocess.run([sys.executable, "-m", "fr3d.classifiers.NA_pairwise_interactions", "-i", f"{TMP}/in", "-o", OUT,
                        "-c", "basepair", "--chain", ",".join(sorted(need[pdb])), f"{pdb}.cif"], capture_output=True, text=True)
    os.remove(cif)
    ok = r.returncode == 0 and os.path.exists(dst)
    man.append(dict(pdb=pdb, chains=",".join(sorted(need[pdb])), how="annotated_now" if ok else "FAILED: " + r.stderr[-200:].replace("\n", " ")))
    print(pdb, man[-1]["how"][:60], flush=True)
with open(f"{OUT}/fr3d_manifest.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["pdb", "chains", "how"], delimiter="\t"); w.writeheader(); w.writerows(man)
# annotation files of entries no longer in any pair are removed so that the folder matches the manifest
for fn in os.listdir(OUT):
    if fn.endswith("_basepair.txt") and fn[:-len("_basepair.txt")] not in need:
        os.remove(f"{OUT}/{fn}"); print("removed (entry no longer in a pair):", fn)
print(collections.Counter(m["how"][:14] for m in man))
