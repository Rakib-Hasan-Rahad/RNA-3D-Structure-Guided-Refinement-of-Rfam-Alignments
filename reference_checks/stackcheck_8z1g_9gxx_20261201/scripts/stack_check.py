#!/usr/bin/env python3
"""Stack check for STAR3D inputs: 8Z1G chain T vs 9GXX chain Y, and a scan of the current dataset.

    python3 scripts/stack_check.py          (standard library only; run from this folder or anywhere)

Questions addressed
  1. Did STAR3D receive the intended structures?  (checksums of the staged PDB files vs the STAR3D run record)
  2. Are the MC-Annotate base pairs and stacks correct?  (compared with FR3D cWW pairs and with the Rfam consensus
     structure, SS_cons, mapped onto each chain)
  3. Which stacks did STAR3D actually use?  (the pseudoknot-free .npk.ct file; STAR3D minimum stack size = 3 bp)
  4. Where did STAR3D place each residue of 8Z1G T, compared with the Rfam seed alignment?
  5. How common are stack-deficient chains in the current dataset, and how do they affect the comparison?

Residue positions: STAR3D .ct files use sequence index 1..n. STAR3D .aln files, FR3D unit IDs and the staged PDB use
author numbering (9GXX Y contains 20A, 20B and 47A-47P, and has no residue 17). All comparisons are made on the
sequence index; author numbers are shown alongside.
"""
import csv
import glob
import gzip
import hashlib
import json
import os
import re
import statistics

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROJ = os.path.realpath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(HERE, "5_analysis")
CH = {"A": dict(name="8Z1G_T", pdb="rf00005_8z1g_tu_1_66.pdb", chain="T", mca="2_mcannotate/8Z1G_T/rf00005_8z1g_tu_1_66_T",
                fr3d="3_fr3d/8Z1G_basepair.txt", seed="AF347015.1/5892-5827"),
      "B": dict(name="9GXX_Y", pdb="rf00005_9gxx_yu_1_90.pdb", chain="Y", mca="2_mcannotate/9GXX_Y/rf00005_9gxx_yu_1_90_Y",
                fr3d="3_fr3d/9GXX_basepair.txt", seed="X52797.1/114-203")}
ALN = os.path.join(HERE, "4_star3d", "RF00005__rf00005_8z1g_Tu_1_66__vs__rf00005_9gxx_Yu_1_90__forward.aln")
MIN_STACK = 3


def p(*a):
    return os.path.join(HERE, *a)


def residues(pdb):
    """Author residue keys (number + insertion code) and residue names in file order."""
    out, last = [], None
    for line in open(pdb):
        if line.startswith(("ATOM", "HETATM")):
            key = line[22:27].strip()
            if key != last:
                out.append((key, line[17:20].strip()))
                last = key
    return out


def read_ct(path):
    rows = [l.split() for l in open(path).read().split("\n")[1:] if l.strip()]
    return "".join(r[1] for r in rows), {int(r[0]): int(r[4]) for r in rows if int(r[4])}


def dotbracket(n, pairs):
    s = ["."] * n
    for i, j in pairs.items():
        if i < j:
            s[i - 1], s[j - 1] = "(", ")"
    return "".join(s)


def helices(pairs):
    """Maximal runs of stacked pairs (i,j),(i+1,j-1),... -> list of (i, j, length)."""
    out, seen = [], set()
    for i in sorted(pairs):
        j = pairs[i]
        if j > i and i not in seen:
            k = 0
            while pairs.get(i + k) == j - k and j - k > i + k:
                seen.add(i + k)
                k += 1
            out.append((i, j, k))
    return out


def seed_rows():
    want = {CH["A"]["seed"], CH["B"]["seed"]}
    rows, ss, fam = {}, "", False
    with gzip.open(os.path.join(PROJ, "inputs", "rfam", "15.1", "Rfam.seed.gz"), "rt", encoding="latin-1") as f:
        for line in f:
            if line.startswith("#=GF AC"):
                fam = line.split()[2] == "RF00005"
            elif fam and line.startswith("//"):
                break
            elif fam:
                t = line.split()
                if len(t) == 2 and t[0] in want:
                    rows[t[0]] = rows.get(t[0], "") + t[1]
                elif line.startswith("#=GC SS_cons"):
                    ss += t[2]
    return rows, ss


def consensus_pairs(row, ss):
    """Rfam SS_cons base pairs mapped onto the ungapped seed row (1-based index), both residues present."""
    stack, pc = {}, {}
    for c, ch in enumerate(ss):
        if ch in "<([{":
            stack.setdefault(ch, []).append(c)
        elif ch in ">)]}":
            o = {">": "<", ")": "(", "]": "[", "}": "{"}[ch]
            pc[stack[o].pop()] = c
    idx, k = {}, 0
    for c, ch in enumerate(row):
        if ch not in "-.":
            k += 1
            idx[c] = k
    pairs = {}
    for a, b in pc.items():
        if a in idx and b in idx:
            pairs[idx[a]], pairs[idx[b]] = idx[b], idx[a]
    return pairs, idx


def fr3d_cww(path, chain, keyidx):
    pairs = {}
    for line in open(path):
        t = line.split()
        if len(t) < 3 or t[1] != "cWW":
            continue
        u = [x.split("|") for x in (t[0], t[2])]
        if any(len(x) < 5 or x[2] != chain or x[1] != "1" for x in u):
            continue
        k = [x[4] + (x[7] if len(x) > 7 else "") for x in u]
        if k[0] in keyidx and k[1] in keyidx:
            pairs[keyidx[k[0]]] = keyidx[k[1]]
    return pairs


def chain_report():
    rows, ss = seed_rows()
    star = json.load(open(p("4_star3d", "result.json")))["identity"]
    info, lines = {}, []
    for side, c in CH.items():
        pdbf = p("1_inputs", "star3d_input_pdb", c["pdb"])
        sha = hashlib.sha256(open(pdbf, "rb").read()).hexdigest()
        res = residues(pdbf)
        keyidx = {k: i + 1 for i, (k, _) in enumerate(res)}
        seq_ct, mca = read_ct(p(c["mca"] + ".ct"))
        _, npk = read_ct(p(c["mca"] + ".npk.ct"))
        cons, colidx = consensus_pairs(rows[c["seed"]], ss)
        fr = fr3d_cww(p(c["fr3d"]), c["chain"], keyidx)
        n = len(res)
        info[side] = dict(res=res, keyidx=keyidx, cons=cons, colidx=colidx, mca=mca, npk=npk, fr=fr, n=n)
        hc = helices(cons)
        hn = helices(npk)
        st = [h for h in hn if h[2] >= MIN_STACK]
        cons_bp = {(i, j) for i, j in cons.items() if i < j}
        rec = lambda pr: sum((i, j) in cons_bp for i, j in pr.items() if i < j)  # noqa: E731
        lines += [f"=== {c['name']}  ({n} residues; Rfam seed row {c['seed']})",
                  f"STAR3D input checksum: {sha}  matches run record: {sha == star[side.lower() + '_sha256']}",
                  "Author numbering : " + " ".join(k for k, _ in res),
                  "Modified residues: " + (", ".join(f"{k} {r}" for k, r in res if r not in ("A", "C", "G", "U")) or "none"),
                  "", "index        " + "".join(str(i // 10 % 10) if i % 10 == 0 else " " for i in range(1, n + 1)),
                  "sequence     " + seq_ct,
                  "Rfam SS_cons " + dotbracket(n, cons) + f"   {len(cons_bp)} bp",
                  "FR3D cWW     " + dotbracket(n, fr) + f"   {len(fr) // 2} bp, {rec(fr)} of the consensus pairs",
                  "MC-Annotate  " + dotbracket(n, mca) + f"   {len(mca) // 2} bp, {rec(mca)} of the consensus pairs",
                  "STAR3D input " + dotbracket(n, npk) + f"   {len(npk) // 2} bp after pseudoknot removal (.npk.ct)",
                  "",
                  "Rfam consensus helices (i-j, bp): " + ", ".join(f"{i}-{j} ({k})" for i, j, k in hc),
                  "Helices in STAR3D input (i-j, bp): " + ", ".join(f"{i}-{j} ({k})" for i, j, k in hn),
                  f"Stacks usable by STAR3D (>= {MIN_STACK} bp): {len(st)}  -> " + ", ".join(f"{i}-{j} ({k} bp)" for i, j, k in st),
                  f"Consensus helices >= {MIN_STACK} bp: {sum(k >= MIN_STACK for *_, k in hc)}", ""]
    return info, lines


def alignment_report(info):
    A, B = info["A"], info["B"]
    rows, _ = seed_rows()
    ra, rb = rows[CH["A"]["seed"]], rows[CH["B"]["seed"]]
    rfam = {A["colidx"][c]: B["colidx"][c] for c in A["colidx"] if c in B["colidx"]}
    star = {}
    for line in open(ALN):
        m = re.match(r"T:(\S+)<->Y:(\S+)", line.strip())
        if m:
            star[A["keyidx"][m.group(1)]] = B["keyidx"][m.group(2)]
    akeys, bkeys = [k for k, _ in A["res"]], [k for k, _ in B["res"]]
    seqA, _ = read_ct(p(CH["A"]["mca"] + ".ct"))
    seqB, _ = read_ct(p(CH["B"]["mca"] + ".ct"))

    def elem(cons, i, n):
        """Name the tRNA element of index i from the consensus helices of that chain (acceptor, D, anticodon, variable, T)."""
        hs = sorted(h for h in helices(cons) if h[2] >= 2)
        names = ["acceptor", "D", "anticodon", "variable", "T"] if len(hs) == 5 else ["acceptor", "D", "anticodon", "T"]
        for (a, b, k), nm in zip(hs, names):
            if a <= i < a + k or b - k < i <= b:
                return nm + " stem"
        return "loop/junction"

    out = [["A_index", "A_author", "A_base", "A_element", "A_MCA_partner", "A_FR3D_cWW_partner", "Rfam_B_index", "Rfam_B_author",
            "Rfam_B_element", "STAR3D_B_index", "STAR3D_B_author", "STAR3D_B_element", "status", "index_offset"]]
    for i in range(1, A["n"] + 1):
        r, s = rfam.get(i), star.get(i)
        st = ("consistent" if r == s else "different partner") if r and s else ("Rfam only" if r else ("STAR3D only" if s else "neither"))
        out.append([i, akeys[i - 1], seqA[i - 1], elem(A["cons"], i, A["n"]), A["mca"].get(i, ""), A["fr"].get(i, ""),
                    r or "", bkeys[r - 1] if r else "", elem(B["cons"], r, B["n"]) if r else "",
                    s or "", bkeys[s - 1] if s else "", elem(B["cons"], s, B["n"]) if s else "", st, (s - r) if r and s else ""])
    with open(os.path.join(OUT, "residue_mapping_8Z1G_T_to_9GXX_Y.tsv"), "w", newline="") as f:
        csv.writer(f, delimiter="\t").writerows(out)
    lines = ["=== Placement of 8Z1G T residues in 9GXX Y (sequence index; author number in brackets)",
             f"Rfam matchings: {len(rfam)}   STAR3D matchings: {len(star)}   identical: {sum(rfam.get(i) == j for i, j in star.items())}", ""]
    for i, j in sorted(star.items()):
        r = rfam.get(i)
        lines.append(f"  T {i:>2} [{akeys[i-1]:>3}] {seqA[i-1]} {elem(A['cons'], i, A['n']):<14} STAR3D -> Y {j:>2} [{bkeys[j-1]:>3}] {seqB[j-1]} "
                     f"{elem(B['cons'], j, B['n']):<14} | Rfam -> Y {r if r else '-':>2} [{bkeys[r-1] if r else '-':>3}] "
                     f"{elem(B['cons'], r, B['n']) if r else '':<14} offset {j - r if r else ''}")
    return lines


def dataset_scan():
    root = os.path.join(PROJ, "outputs_realign")
    pre_new = os.path.join(root, "r3", "returned", "pre")
    pre_old = os.path.join(PROJ, "..", "RfamAlign3D", "outputs", "03_star3d", "step2_r8", "returned", "preprocess")

    def stacks(stem, ch):
        g = glob.glob(os.path.join(pre_new, stem, "STAR3D_struct_info", f"*_{ch}.npk.ct")) + \
            glob.glob(os.path.join(pre_old, f"{stem}__{ch}__*", "STAR3D_struct_info", "*.npk.ct"))
        if not g:
            return None
        seq, pr = read_ct(g[0])
        h = helices(pr)
        return dict(length=len(seq), base_pairs=len(pr) // 2, stacks_ge3=sum(k >= MIN_STACK for *_, k in h),
                    bp_in_stacks=sum(k for *_, k in h if k >= MIN_STACK), source=os.path.relpath(g[0], PROJ))

    rd = lambda f: list(csv.DictReader(open(f), delimiter="\t"))  # noqa: E731
    jobs = rd(os.path.join(root, "r3", "jobs.tsv"))
    res = {r["pair_id"]: r for r in rd(os.path.join(root, "r4", "pairs.tsv"))}
    cat = {}
    with gzip.open(os.path.join(root, "r4", "inconsistent_matchings.tsv.gz"), "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cat.setdefault(r["pair_id"], {}).setdefault(r["category"], 0)
            cat[r["pair_id"]][r["category"]] += 1
    chains = {}
    for j in jobs:
        for s, c in ((j["a_star3d_id"], j["a_chain"]), (j["b_star3d_id"], j["b_chain"])):
            chains[s] = dict(family=j["family"], chain=c, **(stacks(s, c) or {}))
    fam_med = {}
    for v in chains.values():
        fam_med.setdefault(v["family"], []).append(v["stacks_ge3"])
    fam_med = {k: statistics.median(v) for k, v in fam_med.items()}
    for s, v in chains.items():
        v["family_median_stacks"] = fam_med[v["family"]]
        v["stack_ratio"] = round(v["stacks_ge3"] / fam_med[v["family"]], 2) if fam_med[v["family"]] else 1.0
        v["stack_deficient"] = "yes" if v["stack_ratio"] < 0.75 else "no"
    cols = ["star3d_id", "family", "chain", "length", "base_pairs", "stacks_ge3", "bp_in_stacks", "family_median_stacks", "stack_ratio", "stack_deficient", "source"]
    with open(os.path.join(OUT, "dataset_chain_stacks.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cols)
        for s in sorted(chains):
            w.writerow([s] + [chains[s][k] for k in cols[1:]])
    prow = []
    for j in jobs:
        r, a, b = res[j["pair_id"]], chains[j["a_star3d_id"]], chains[j["b_star3d_id"]]
        c = cat.get(j["pair_id"], {})
        diff = sum(c.get(k, 0) for k in ("conflict_A", "conflict_B", "conflict_AB"))
        prow.append(dict(pair_id=j["pair_id"], family=j["family"], status=r["status"], a_stacks=a["stacks_ge3"], b_stacks=b["stacks_ge3"],
                         family_median_stacks=a["family_median_stacks"], stack_deficient="yes" if "yes" in (a["stack_deficient"], b["stack_deficient"]) else "no",
                         rfam_matchings=r["rfam_matchings"], star3d_matchings=r["star3d_matchings"], consistent=r["consistent"], differing=diff,
                         one_method_only=c.get("unmatched_other", 0),
                         disagreement_pct=round(100 * diff / (diff + int(r["consistent"])), 1) if r["status"] == "ok" and diff + int(r["consistent"]) else ""))
    with open(os.path.join(OUT, "dataset_pair_stack_quality.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(prow[0]), delimiter="\t")
        w.writeheader()
        w.writerows(prow)

    def summ(x, label):
        ok = [r for r in x if r["status"] == "ok"]
        d = sum(r["differing"] for r in ok)
        c = sum(int(r["consistent"]) for r in ok)
        cov = [int(r["star3d_matchings"]) / int(r["rfam_matchings"]) for r in ok]
        return (f"{label:<46}{len(x):>6}{len(ok):>9}{len(x) - len(ok):>13}{(100 * d / (d + c) if d + c else 0):>15.1f}"
                f"{(statistics.median(cov) if cov else 0):>11.2f}")

    lines = ["=== Current dataset: stacks in the STAR3D input of every chain",
             "A chain is stack-deficient when its STAR3D input has fewer than 75% of the family median number of stacks of >= 3 bp.",
             "A pair is stack-deficient when either chain is.", "",
             f"{'':<46}{'pairs':>6}{'aligned':>9}{'not aligned':>13}{'disagreement %':>15}{'coverage':>11}",
             summ(prow, "all pairs"),
             summ([r for r in prow if r["stack_deficient"] == "no"], "both chains adequate"),
             summ([r for r in prow if r["stack_deficient"] == "yes"], "at least one chain stack-deficient")]
    for fam in sorted({r["family"] for r in prow}):
        for flag, lab in (("no", "adequate"), ("yes", "deficient")):
            x = [r for r in prow if r["family"] == fam and r["stack_deficient"] == flag]
            if x:
                lines.append(summ(x, f"  {fam} {lab}"))
    lines += ["", "Stack-deficient chains:"]
    for s, v in sorted(chains.items()):
        if v["stack_deficient"] == "yes":
            lines.append(f"  {s:<32} chain {v['chain']:<3} {v['length']:>4} nt  {v['base_pairs']:>3} bp  {v['stacks_ge3']} stacks"
                         f"  (family median {v['family_median_stacks']})")
    z = [r for r in prow if "8z1g" in r["pair_id"]]
    zo = [r for r in z if r["status"] == "ok"]
    d, c = sum(r["differing"] for r in zo), sum(int(r["consistent"]) for r in zo)
    lines += ["", f"Pairs containing 8Z1G T in the current dataset: {len(z)} (aligned {len(zo)}), disagreement {100 * d / (d + c):.1f}%"]
    return lines


def main():
    os.makedirs(OUT, exist_ok=True)
    info, l1 = chain_report()
    l2 = alignment_report(info)
    open(os.path.join(OUT, "structure_comparison.txt"), "w").write("\n".join(l1 + l2) + "\n")
    l3 = dataset_scan()
    open(os.path.join(OUT, "dataset_stack_summary.txt"), "w").write("\n".join(l3) + "\n")
    print("\n".join(l1 + l2 + [""] + l3))


if __name__ == "__main__":
    main()
