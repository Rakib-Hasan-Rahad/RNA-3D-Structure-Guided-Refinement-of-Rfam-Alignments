"""Realign R8: methodology website (outputs_realign/methods_site/index.html) for the new methods, with counts and real
examples read from the R2-R6 outputs. Serve with: python3 -m http.server 8792 --directory outputs_realign/methods_site
"""
import html
import json
import os
import re
import shutil

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = lambda *a: os.path.join(ROOT, "outputs_realign", *a)  # noqa: E731
SITE = R("methods_site")


def main():
    os.makedirs(os.path.join(SITE, "figures"), exist_ok=True)
    for f in os.listdir(R("r6", "figures")):
        shutil.copy2(R("r6", "figures", f), os.path.join(SITE, "figures", f))
    fn = json.load(open(R("r2", "funnel_figure.json")))
    s4 = json.load(open(R("r4", "summary.json")))
    ex = fn["excluded"]
    c = pd.read_csv(R("r2", "candidate_review.tsv"), sep="\t", dtype=str)
    pick = lambda pdb, ch: c[(c.pdb_id == pdb) & (c.auth_chain == ch)].iloc[0]  # noqa: E731
    e3v7e, e1ehz, e3j9w, e6e1v = pick("3V7E", "C"), pick("1EHZ", "A"), pick("3J9W", "BB"), pick("6E1V", "A")
    jobs = pd.read_csv(R("r3", "jobs.tsv"), sep="\t")
    reused = int((jobs.alignment == "reused_v1_alignment").sum())
    crop = pd.read_csv(os.path.join(ROOT, "reference_checks", "cropcheck_20261201", "cropcheck_results.tsv"), sep="\t")
    ident = int((crop.identical_inside == True).sum())  # noqa: E712
    shared = 100 * crop.shared.sum() / crop.crop_n.sum()
    n = lambda v: f"{int(v):,}"  # noqa: E731
    geo, geoc = s4["geometry"], s4["geometry_consensus_frame"]

    steps = [
        ("1", "Rfam seed alignments", [
            ("What was done", f"Every family of the Rfam 15.1 seed file was read: {n(fn['rfam']['families'])} families, {n(fn['rfam']['seed_rows'])} sequences. Residues are kept exactly as written; no letter is changed."),
            ("Ambiguity codes", "474 seed sequences contain IUPAC ambiguity codes. Only N is used, and N matches only an N residue in a structure. R, Y and the other codes never occur in PDB sequences, so sequences with them cannot match."),
        ]),
        ("2", "Rfam sequences with 3D structures", [
            ("What was done", f"PDB chains named by Rfam (seed-row tags, Rfam's PDB mapping files and PDB IDs in the family text) were checked for an exact, letter-for-letter occurrence of a seed sequence: {n(fn['candidates']['chains'])} chains in {n(fn['candidates']['entries'])} PDB entries for {fn['candidates']['families']} families. A region is kept when it matches one seed sequence and the match is confirmed in the structure file."),
            ("Result", f"{fn['with_3d']['families']} families, {fn['with_3d']['sequences']} sequences, {n(fn['with_3d']['chains'])} chains. Regions that fit several different seed rows could not be assigned ({n(ex.get('seed_row_not_assignable', 0))})."),
            ("Example", "1C2X chain C (5S rRNA) is mapped to RF00001 by Rfam but differs from every 5S seed sequence at one internal position, so it is not used."),
        ]),
        ("3", "Wild-type RNAs", [
            ("What was done", "Rfam is the reference: the compared region must equal an Rfam seed sequence, and Rfam seed sequences are natural sequences. A structure is excluded when its RNA is documented as engineered, mutant, chimeric or fused, or when the seed sequence itself is a synthetic construct."),
            ("Result", f"{fn['wild_type']['families']} families, {fn['wild_type']['sequences']} sequences, {n(fn['wild_type']['chains'])} chains ({ex.get('documented_engineering', 0)} regions with documented engineering, {ex.get('seed_row_synthetic', 0)} with a synthetic seed sequence)."),
            ("Example", f"3V7E chain C ({e3v7e.family}) matches seed sequence {e3v7e.seed_row_id} exactly, but the entry describes the RNA as \"{e3v7e.doc_description}\"; it is excluded."),
        ]),
        ("4", "Complete, unmodified regions", [
            ("What was done", "The compared region must contain only standard nucleotides with coordinates. Modified nucleotides are not converted to their parent base, so a region with a modified nucleotide is not used; neither is a region with an unobserved residue. Residues outside the region do not matter. Species must be known, because pairs must come from different species."),
            ("Result", f"{fn['usable']['families']} families, {fn['usable']['sequences']} sequences, {fn['usable']['chains']} chains, {fn['usable']['entries']} PDB entries ({n(ex.get('modified_nucleotide_in_region', 0))} regions with a modified nucleotide, {n(ex.get('unobserved_residue_in_region', 0))} with an unobserved residue, {ex.get('species_unknown', 0)} without a resolved species)."),
            ("Examples", f"1EHZ chain A (yeast tRNA-Phe) carries {len(e1ehz.modified_residues.split(';'))} modified nucleotides in the region ({', '.join(e1ehz.modified_residues.split(';')[:5])}, …): excluded. 3J9W chain BB (5S rRNA) has unobserved residues {e3j9w.unobserved_residues.replace(';', ', ')}: excluded. 6E1V chain A ({e6e1v.family}) has N at {e6e1v.modified_residues.replace(';', ', ')}, matching N in its seed sequence: kept."),
        ]),
        ("5", "RNA pairs", [
            ("What was done", "Within each family, every two different sequences from different species and different PDB entries form a pair. When a sequence has several structures, the structure with the best resolution is used."),
            ("Result", f"{fn['pairs']['pairs']} pairs in {fn['pairs']['families']} families."),
        ]),
        ("6", "Structure preparation", [
            ("What was done", "For each chain, the first model and first alternate conformation are taken and only the residues of the compared region are written for alignment. Coordinates are copied unchanged and author residue numbers are kept."),
            ("Check", f"Running STAR3D on the full chains instead of the compared regions (all {len(crop)} affected pairs of the earlier cohort) gave identical matchings inside the region for {ident} pairs ({100 * ident / len(crop):.1f}%; {shared:.1f}% of matchings) and unchanged agreement with Rfam."),
        ]),
        ("7", "3D alignment", [
            ("What was done", f"Each pair was aligned once with the original STAR3D (version 1.2, default parameters). STAR3D returned an alignment for {s4['pairs_aligned']} pairs ({s4['families']} families); for {s4['pairs'] - s4['pairs_aligned']} pairs it found no similar stacks. Alignments of {reused} pairs whose input files are identical to an earlier run were reused."),
        ]),
        ("8", "Analysis", [
            ("Matchings", "A matching pairs one residue of RNA A with one residue of RNA B. Rfam matchings come from the seed alignment columns, STAR3D matchings from its residue mapping. A matching found by both is consistent. Every other matching is inconsistent and is classified by whether its residue in A, in B, both or neither is matched elsewhere by the other method (Figure 3). The disagreement rate is the number of inconsistent matchings divided by all distinct matchings."),
            ("Result", f"{n(s4['rfam_matchings'])} Rfam and {n(s4['star3d_matchings'])} STAR3D matchings; {n(s4['consistent'])} consistent; {100 * s4['rfam_matchings_not_in_star3d']:.1f}% of Rfam matchings are not reproduced by STAR3D; {100 * s4['disagreement_rate']:.1f}% of all matchings are inconsistent."),
            ("Base pairs", "Base pairs are annotated with FR3D and with MC-Annotate (Leontis-Westhof classes); every statistic is given for both. Canonical pairs are cis Watson-Crick A-U, G-C and G-U; all other classes are noncanonical. Each base pair of the compared region is carried to the other RNA by each matching and counted as kept when the matched residues form a base pair of the same class there. Base pairs whose residues are matched identically by both methods test conservation; base pairs touching an inconsistent matching show which alignment keeps more structure."),
            ("Geometry", f"For every residue matched to different partners, the C1'-C1' distance to each partner is measured after superposition, with no cutoff. In STAR3D's superposition the STAR3D partner is closer for {n(geo['STAR3D'])} residues and the Rfam partner for {n(geo['Rfam'])}; in a superposition fitted only on consistent matchings, {n(geoc['STAR3D'])} and {n(geoc['Rfam'])}."),
        ]),
    ]
    body = []
    for num, title, items in steps:
        rows = "".join(f"<dt>{html.escape(k)}</dt><dd>{html.escape(v)}</dd>" for k, v in items)
        body.append(f'<section class="card" id="s{num}"><h2><span class="n">{num}</span>{html.escape(title)}</h2><dl>{rows}</dl></section>')
    toc = "".join(f'<a href="#s{num}">{num}. {html.escape(t)}</a>' for num, t, _ in steps)
    page = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "methods_site_template.html")).read()
    page = page.replace("{{TOC}}", toc).replace("{{BODY}}", "\n".join(body))
    open(os.path.join(SITE, "index.html"), "w").write(page)
    print("methods site:", SITE)


if __name__ == "__main__":
    main()
