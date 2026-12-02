#!/usr/bin/env python3
"""Cropping sensitivity check: original STAR3D v1.2, default parameters (only -o and -p), one forward run per pair,
on CROPPED (pipeline-staged) and FULL (uncropped) versions of the same chains. Each preprocess and each alignment
runs in its own fresh STAR3D home, as in step3_runner.py. Standard library only (Python >= 3.9).
usage: python3 cropcheck_runner.py <template STAR3D_source dir> <n_workers>"""
import os, sys, shutil, subprocess, time, json, hashlib
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.abspath(__file__))
TEMPLATE, NW = sys.argv[1], int(sys.argv[2])
JAVA = "/usr/lib/jvm/jre-1.8.0-openjdk/bin/java"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def home(d):
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(d)
    for f in os.listdir(TEMPLATE):
        if f in ("src", "class", "PDB", "STAR3D_struct_info", "out"):
            continue
        s, t = os.path.join(TEMPLATE, f), os.path.join(d, f)
        (shutil.copytree if os.path.isdir(s) else shutil.copy2)(s, t)
    for x in ("PDB", "STAR3D_struct_info", "out"):
        os.makedirs(os.path.join(d, x))


def run(cmd, d, log):
    t = time.time()
    with open(log + ".stdout", "w") as o, open(log + ".stderr", "w") as e:
        rc = subprocess.call(cmd, cwd=d, stdout=o, stderr=e, stdin=subprocess.DEVNULL)
    return rc, round(time.time() - t, 2)


def preprocess(job):
    sid, ch = job
    d = os.path.join(ROOT, "pre", sid)
    files = [f"{sid}.mca", f"{sid}_{ch}.ct", f"{sid}_{ch}.npk.ct"]
    if all(os.path.exists(os.path.join(d, "STAR3D_struct_info", f)) for f in files):
        return dict(id=sid, rc=0, status="cached")
    for attempt in range(3):
        home(d)
        shutil.copy2(os.path.join(ROOT, "PDB", f"{sid}.pdb"), os.path.join(d, "PDB", f"{sid}.pdb"))
        rc, el = run([JAVA, "-cp", "STAR3D.jar", "Preprocess", sid, ch], d, os.path.join(d, "preprocess"))
        ok = all(os.path.exists(os.path.join(d, "STAR3D_struct_info", f)) and
                 os.path.getsize(os.path.join(d, "STAR3D_struct_info", f)) > 0 for f in files)
        if rc == 0 and ok:
            return dict(id=sid, rc=rc, elapsed=el, attempt=attempt + 1, status="ok")
    return dict(id=sid, rc=rc, elapsed=el, attempt=3, status="failed")


def align(job):
    mode, pid, a, ca, b, cb = job
    d = os.path.join(ROOT, "runs", mode, pid)
    aln = os.path.join(ROOT, "aln", mode, f"{pid}.aln")
    if os.path.exists(aln) and os.path.getsize(aln) > 0:
        return dict(mode=mode, pair_id=pid, status="cached")
    home(d)
    for sid, ch in ((a, ca), (b, cb)):
        shutil.copy2(os.path.join(ROOT, "PDB", f"{sid}.pdb"), os.path.join(d, "PDB", f"{sid}.pdb"))
        pd = os.path.join(ROOT, "pre", sid, "STAR3D_struct_info")
        for f in (f"{sid}.mca", f"{sid}_{ch}.ct", f"{sid}_{ch}.npk.ct"):
            shutil.copy2(os.path.join(pd, f), os.path.join(d, "STAR3D_struct_info", f))
    rc, el = run([JAVA, "-jar", "STAR3D.jar", "-o", f"out/{pid}.aln", "-p", a, ca, b, cb], d, os.path.join(d, "align"))
    src = os.path.join(d, "out", f"{pid}.aln")
    if os.path.exists(src):
        shutil.copy2(src, aln)
    out = open(os.path.join(d, "align.stdout")).read() + open(os.path.join(d, "align.stderr")).read()
    shutil.rmtree(d)
    return dict(mode=mode, pair_id=pid, rc=rc, elapsed=el, has_aln=os.path.exists(aln),
                no_similar_stacks="No similar stacks" in out)


def main():
    for x in ("pre", "runs/crop", "runs/full", "aln/crop", "aln/full"):
        os.makedirs(os.path.join(ROOT, x), exist_ok=True)
    pre = [tuple(l.split()) for l in open(os.path.join(ROOT, "pre.txt")) if l.strip()]
    al = [tuple(l.split()) for l in open(os.path.join(ROOT, "align.txt")) if l.strip()]
    tools = dict(jar_sha256=sha(os.path.join(TEMPLATE, "STAR3D.jar")), java=JAVA,
                 java_version=subprocess.run([JAVA, "-version"], capture_output=True, text=True).stderr.strip(),
                 parameters="defaults; only -o and -p passed", start=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    json.dump(tools, open(os.path.join(ROOT, "tools.json"), "w"), indent=1)
    with ThreadPoolExecutor(NW) as ex:
        pres = list(ex.map(preprocess, pre))
    json.dump(pres, open(os.path.join(ROOT, "preprocess_results.json"), "w"), indent=0)
    okids = {r["id"] for r in pres if r["status"] in ("ok", "cached")}
    jobs = [j for j in al if j[2] in okids and j[4] in okids]
    skipped = [dict(mode=j[0], pair_id=j[1], status="preprocess_failed") for j in al if j not in jobs]
    with ThreadPoolExecutor(NW) as ex:
        res = list(ex.map(align, jobs))
    json.dump(res + skipped, open(os.path.join(ROOT, "align_results.json"), "w"), indent=0)
    open(os.path.join(ROOT, "DONE"), "w").write(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + "\n")


if __name__ == "__main__":
    main()
