"""Fresh FR3D base-pair annotation (fr3d-python 288f98c, defaults, as scripts/realign/r5_fr3d.py): one process per entry,
restricted to the chains in the pairs. usage: python run_fr3d.py <n_workers>"""
import os, sys, gzip, shutil, subprocess, json, time
from concurrent.futures import ThreadPoolExecutor
ROOT = os.path.dirname(os.path.abspath(__file__)); PY = os.path.join(ROOT, "..", "fr3denv", "bin", "python")
os.makedirs(f"{ROOT}/out", exist_ok=True)
def one(job):
    pdb, chains = job
    d = f"{ROOT}/work/{pdb}"; os.makedirs(d, exist_ok=True)
    with gzip.open(f"{ROOT}/cif/{pdb}.cif.gz", "rb") as fi, open(f"{d}/{pdb}.cif", "wb") as fo:
        shutil.copyfileobj(fi, fo)
    t = time.time()
    r = subprocess.run([PY, "-m", "fr3d.classifiers.NA_pairwise_interactions", "-i", d, "-o", f"{ROOT}/out",
                        "-c", "basepair", "--chain", chains, f"{pdb}.cif"], capture_output=True, text=True)
    shutil.rmtree(d)
    ok = r.returncode == 0 and os.path.exists(f"{ROOT}/out/{pdb}_basepair.txt")
    return dict(pdb=pdb, chains=chains, rc=r.returncode, ok=ok, seconds=round(time.time() - t, 1), err=r.stderr[-300:] if not ok else "")
jobs = [tuple(l.split()) for l in open(f"{ROOT}/jobs.txt") if l.strip()]
with ThreadPoolExecutor(int(sys.argv[1])) as ex:
    res = list(ex.map(one, jobs))
json.dump(res, open(f"{ROOT}/fr3d_results.json", "w"), indent=0)
open(f"{ROOT}/DONE", "w").write(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + "\n")
