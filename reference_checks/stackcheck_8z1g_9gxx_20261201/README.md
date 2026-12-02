# Stack check of the STAR3D inputs: 8Z1G chain T vs 9GXX chain Y (tRNA, RF00005)

Purpose: to answer two questions. Are the MC-Annotate stacks correctly predicted? Are they correctly passed to STAR3D?
The answers are given for the pair 8Z1G T / 9GXX Y and for every chain in the current dataset.

Regenerate the analysis with `python3 scripts/stack_check.py`. It needs only the standard library and reads the files in this folder plus
`inputs/rfam/15.1/Rfam.seed.gz` and `outputs_realign/` of the project.

## Folder contents

| Path | Content |
|---|---|
| `1_inputs/source_mmcif/8Z1G.cif.gz`, `9GXX.cif.gz` | Deposited PDB entries (mmCIF) from which the chains were extracted. |
| `1_inputs/star3d_input_pdb/rf00005_8z1g_tu_1_66.pdb` | Staged chain T, residues 1–66, as given to STAR3D. SHA-256 `817bbfe5…`, identical to the checksum in the STAR3D run record. |
| `1_inputs/star3d_input_pdb/rf00005_9gxx_yu_1_90.pdb` | Staged chain Y, 90 residues, author numbering (20A, 20B, 47A–47P; no residue 17), as given to STAR3D. SHA-256 `e645dd17…`, identical to the run record. |
| `2_mcannotate/<chain>/*.mca` | MC-Annotate output produced by STAR3D's preprocessing: stacking and base-pair annotation of the chain. |
| `2_mcannotate/<chain>/*_<chain>.ct` | Secondary structure STAR3D derived from the MC-Annotate canonical pairs (sequence index 1..n). |
| `2_mcannotate/<chain>/*_<chain>.npk.ct` | The same structure after pseudoknot removal. **This is the structure STAR3D aligns**; its helices of ≥ 3 bp are the stacks. |
| `2_mcannotate/<chain>/preprocess.json`, `.stdout`, `.stderr` | Preprocessing record: command, software checksums, input checksum, exit status (0, no problems reported). |
| `3_fr3d/8Z1G_basepair.txt`, `9GXX_basepair.txt` | FR3D base-pair annotation of the full entries (independent annotator used as a reference). |
| `4_star3d/…__forward.aln` | STAR3D alignment: parameters (RMSD cutoff 4.0 Å, minimum stack size 3), 25 aligned nucleotides, RMSD 2.91 Å, residue mapping in author numbering. |
| `4_star3d/…__forward.aln.pdb` | Both chains superposed by STAR3D (open in PyMOL or ChimeraX). |
| `4_star3d/result.json`, `align.stdout`, `align.stderr` | Run record: command, default parameters, input checksums, exit status 0, parsed alignment. |
| `4_star3d/pair_comparison_v1.json` | Earlier per-residue comparison of the Rfam and STAR3D matchings for this pair, as shown on the previous results website. |
| `5_analysis/structure_comparison.txt` | For each chain: Rfam consensus structure, FR3D cWW pairs, MC-Annotate pairs and the STAR3D input as dot-bracket strings; helices and usable stacks; placement of every STAR3D-aligned 8Z1G residue compared with its Rfam placement. |
| `5_analysis/residue_mapping_8Z1G_T_to_9GXX_Y.tsv` | One row per 8Z1G T residue: author number, base, tRNA element, MC-Annotate and FR3D partners, Rfam and STAR3D partner in 9GXX Y (index, author number, element), status and index offset. |
| `5_analysis/dataset_chain_stacks.tsv` | Every chain of the current dataset: base pairs and stacks (≥ 3 bp) in its STAR3D input, family median, stack-deficiency flag, source file. |
| `5_analysis/dataset_pair_stack_quality.tsv` | Every pair of the current dataset: stacks of both chains, deficiency flag, matchings, disagreement. |
| `5_analysis/dataset_stack_summary.txt` | Disagreement and STAR3D coverage for pairs with and without a stack-deficient chain, overall and per family. |
| `6_star3d_stack_size_test/s3.aln`, `s3.aln.pdb` | STAR3D rerun of this pair on identical inputs with the default minimum stack size 3. Same output as the original run. |
| `6_star3d_stack_size_test/s2.aln`, `s2.aln.pdb` | The same rerun with minimum stack size 2. The `.aln.pdb` opens in PyMOL for comparison with the PyMOL superposition. |
| `6_star3d_stack_size_test/summary.txt` | Matchings and RMSD at stack size 3 and 2, agreement with Rfam, and the residues that still differ. |
| `7_dataset_stack_size_2/` | All 450 pairs realigned with minimum stack size 2 (same inputs, same STAR3D; only `-s` differs), analysed with the unchanged project scripts: `r3/aln/` (alignments), `r4/` (pairs.tsv, metrics.json, family_metrics.tsv, base_pairs.tsv.gz, …), `comparison_s3_vs_s2.txt` and `pair_comparison_s3_vs_s2.tsv` (default vs stack size 2), `run_record/` (command, parameters, run status). |
| `8_comparison_with_rfam/` | This pair's rows from the earlier project's comparison of the original STAR3D alignment with Rfam (`RfamAlign3D/outputs/04_comparison/step2_r8/`, `05_results/step2_r8/`): `run_outcomes.tsv` (STAR3D run status, 25 residues, RMSD 2.91 Å), `alignment_edges.tsv` (89 matchings: 64 Rfam, 25 STAR3D), `pair_scores.tsv` (0 of 64 Rfam matchings reproduced), `side_scores.tsv` (per-chain counts), `residue_comparisons.tsv` (one row per residue: Rfam and STAR3D partner, category), `regions.tsv` (8 contiguous disagreement regions), `basepair_preservation_pairs.tsv` (30 MC-Annotate base pairs and whether each method preserves them), `candidate_corrections.tsv` (3 regions with C1′ distances). |
| `9_fresh_run_default/` | Fresh STAR3D run (1 Dec 2026, default parameters) from the two staged PDB files only: STAR3D's own preprocessing (MC-Annotate) and the alignment were both repeated. Every regenerated file is identical to the original; see its `README.txt`. |
| `scripts/stack_check.py` | Script that produces `5_analysis/`. |
| `scripts/analyse_stack_size_2.py` | Analyses `7_dataset_stack_size_2/` with the unchanged project analysis scripts and writes the comparison. |

## Findings

1. **Inputs are correct.** STAR3D received the intended staged chains (checksums match), and preprocessing and alignment both exited without error.
2. **MC-Annotate annotation is consistent with the coordinates.**
   - 8Z1G T (cryo-EM, 3.7 Å) contains 14 MC-Annotate base pairs and 12 FR3D cWW pairs. Of the 21 pairs in the Rfam consensus structure, MC-Annotate finds 13 and FR3D 12.
   - The two annotators agree. The D, anticodon and T stems are incompletely formed in the deposited model; the acceptor stem is the only helix of at least 3 bp.
   - 9GXX Y has a complete cloverleaf with five stacks (acceptor 7, D 3, anticodon 6, variable arm 7, T 5 bp).
3. **STAR3D input:** 1 usable stack for 8Z1G T and 5 for 9GXX Y.
4. **STAR3D placement.** With a single anchoring stack, STAR3D superposed the coaxial acceptor/T-arm helix of 8Z1G T onto the corresponding helix of 9GXX Y, but **shifted by three base pairs along the helix**.
   - Residues 1–4 map to 4–7 instead of 1–4; 44–47 to 52–55 instead of 49–52; 54–66 to 58–70 instead of 61–73 (author numbers).
   - Residues 5–7 continue onto the 5′ strand of the T stem (49–51).
   - The alignment is geometrically plausible (RMSD 2.91 Å) because an A-form helix superposes well on itself after a shift of whole base pairs. It is nevertheless out of register, so all 25 STAR3D matchings differ from Rfam.
   - The D and anticodon arms are not aligned at all.
5. **Interpretation.** The result reflects a stack-poor input structure, not a fault in MC-Annotate or in the way inputs were passed to STAR3D. PyMOL `align` starts from a sequence alignment and therefore recovers the homologous register; it is not an independent structural test.
6. **Current dataset.**
   - 9 chains are stack-deficient (fewer than 75% of the family median number of stacks), 5 of them tRNAs. 8Z1G T remains in the dataset (21 pairs, 18 aligned, 61.3% disagreement).
   - Pairs with both chains adequate: 364 pairs, all aligned, 25.5% disagreement.
   - Pairs with a stack-deficient chain: 86 pairs, 58 aligned, 43.8% disagreement.
   - All 28 pairs without a STAR3D alignment contain a stack-deficient chain.
   - SAM-I (RF00162) is a separate case: its stacks are normal, but STAR3D covers only 29% of the Rfam matchings.
7. **Stack-size test.** Rerun on identical inputs.
   - With the default minimum stack size 3, STAR3D reproduces the original alignment exactly: 25 residues, none identical to Rfam.
   - With minimum stack size 2, it aligns 64 residues (RMSD 2.73 Å), 37 of them identical to Rfam.
   - The remaining differences are mostly shifts of one position in the D arm, the 3′ strand of the anticodon stem and the T loop.
8. **Whole dataset with minimum stack size 2.**
   - Overall: 426 pairs aligned instead of 422; disagreement 26.9% instead of 28.0%; matchings with no shared residue fall from 2,148 to 1,143.
   - SAM-I improves from 100% to 17.5% disagreement (STAR3D coverage from 0.29 to 0.98); 5.8S rRNA from 32.3% to 27.8%.
   - Some families become worse: tRNA 27.8% to 28.9%, tRNA-Sec 37.9% to 46.0%; the single SRP RNA pair goes from fully consistent to fully shifted.
   - The other pairs containing 8Z1G T do not improve (61.3% vs 60.8%).
   - Canonical base pairs at a disagreement (FR3D): kept by Rfam 45.7%, by STAR3D 66.8% (default: 53.6% vs 55.7%).

Note (2 December 2026): the disagreement percentages in findings 6–8 and in `7_dataset_stack_size_2/comparison_s3_vs_s2.txt`
use the earlier definition (correspondences sharing a residue only). The project now counts every correspondence made by
only one method as a disagreement (professor's instruction): 28.9% with minimum stack size 2 and 31.8% with the default,
see `outputs_realign/r4/metrics.json` and `outputs_realign/archive_min_stack_3/r4/metrics.json`.
