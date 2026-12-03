# Decisions of version 2 (Rfam3DRealign), with their reasons

Version 2 rebuilds the comparison of Rfam seed alignments with STAR3D structural alignments on revised selection and
counting rules. Each entry gives the date, the decision and the reason. The full methods are in `PLAN.md` and in the
methodology site.

## Selection of structures

| Date | Decision | Reason |
|---|---|---|
| 2026-12-01 | Wild type is established from Rfam itself: the matched region must equal an Rfam seed sequence, the seed sequence must not be synthetic or a placeholder taxon, and the PDB entity must not document engineering. No genome search. | Rfam is the reference of the study; the genome search of version 1 depended on the availability of genome records and removed natural chains whose genome was not found. |
| 2026-12-01 | Regions with a modified nucleotide or a residue without coordinates are excluded (Step 4); no base is converted to a parent base anywhere. | Modified bases are not the bases of the seed sequence, and MC-Annotate (STAR3D's input) does not annotate base pairs of modified residues. |
| 2026-12-01 | The compared region is cropped to the residues matching the seed sequence before alignment (coordinates unchanged). | A sensitivity check on the version-1 pairs reproduced the agreement with Rfam (82.93% cropped vs 82.97% full chain). |
| 2026-12-02 | Sequence ambiguities: every IUPAC code, N included, matches the bases it denotes; a letter-for-letter match takes precedence; a region is assigned to the seed sequence identical to its whole length; several identical seed sequences are accepted only when Rfam aligns them identically. | Recovers structures of seed sequences with incompletely determined bases without guessing between differently aligned rows (NC-IUB 1985; Cornish-Bowden 1985). |
| 2026-12-02 | A residue of unknown or absent base (component N) is not wild type. | A natural RNA has a base at every position; removes engineered abasic constructs (PreQ1 6E1U–6E1W, 7E9E). |
| 2026-12-02 | Flanking residues outside the region identical to the seed sequence do not exclude a structure (example: 6AH3 T, yeast pre-tRNA). | The flanks are removed before alignment; only documented engineering excludes. |
| 2026-12-02 | Exclusion criteria are applied in the order of the methods (Steps 2, 3, 4) and the funnel is computed by a script (`r2d_funnel.py`). | Reproducible counts that follow the methods. |

## Alignment and counting

| Date | Decision | Reason |
|---|---|---|
| 2026-12-01 | Disagreement is counted on residue correspondences of both RNAs, never on the residues of one RNA. | A count over the residues of RNA A depends on which RNA is called A. |
| 2026-12-01 | Every correspondence made by only one method is differing, including those whose residues the other method leaves unaligned. Disagreement = differing / (consistent + differing) (= 1 − Jaccard similarity of the two alignments). | Leaving a residue unaligned is also a difference between the alignments. |
| 2026-12-01 | Base-pair statistics use the same basis as the disagreement rate. | One denominator for all percentages. |
| 2026-12-01 | The rate is reported as disagreement between Rfam and STAR3D, not as Rfam error; candidate corrections are disagreements supported by base pairs and geometry. | STAR3D can itself misalign. |
| 2026-12-02 | Pairs for which STAR3D returns no alignment ("no similar stacks") are not counted as disagreement; they are reported separately. | Without an alignment there is nothing to compare. |
| 2026-12-02 | Main results use STAR3D default parameters (minimum stack size 3); the same pairs aligned with minimum stack size 2 are a supplementary analysis. | STAR3D as distributed is the reference method; the stack size is a sensitivity question. |
| 2026-12-02 | The whole pipeline was rerun from scratch without reusing earlier files; every result was reproduced. | Verification of the reported numbers (`outputs_realign/FRESH_RUN_20261202.md`). |

## Evaluation of the discrepancies

| Date | Decision | Reason |
|---|---|---|
| 2026-12-02 | Every discrepancy (a residue whose two alignments differ) is evaluated by two complementary criteria: spatial proximity of the aligned nucleotides (C1′ distance to each proposed partner; the partner closer by more than 1.0 Å is supported; a residue aligned by one method only is supported if its partner lies within 4.0 Å, STAR3D's own cutoff) and conservation of their base pairs (FR3D, same Leontis–Westhof class). | The two criteria test the alignment independently: geometry without annotation, interactions without coordinates. |
| 2026-12-02 | Proximity is measured in a superposition fitted only on the correspondences both methods share (local, ±10 residues, where at least 5 exist; otherwise global), not in STAR3D's own superposition. | STAR3D's superposition is fitted on STAR3D's correspondences and favours them (STAR3D partner closer for 77.9% vs 61.8% of decided residues). |
| 2026-12-03 | Verdicts are given only to residues with two different partners: the closer partner is supported, without a margin, and the base-pair verdict compares the two alignments on the same residue. Residues aligned by one method only are described (distance of the single partner, base pairs kept), not judged. The superposition is unchanged (local, ±10 residues, where at least 5 exist; otherwise global). | A margin (1.0 Å) and a cutoff for single partners (4.0 Å, taken from STAR3D's RMSD cutoff, a different quantity) are chosen numbers; for a residue with one partner neither criterion compares two alternatives, and base pairs can only favour the method that aligns it. Margins of 0.5, 1.0 and 2.0 Å change STAR3D's share of decided residues only from 60.3% to 62.9% (sensitivity table in evaluation.json). |

## Open questions

- SAM-I riboswitch: 15 pairs pair one *B. subtilis* structure with 15 *Caldanaerobacter* sequences that differ from each
  other at 1–7 positions, very probably engineered variants that Rfam imported as seed sequences. Exclusion is under review.
- PDB species labels: some PDB entries label a chain with the organism of the complex rather than of the RNA (for example
  yeast tRNA-Phe in bacterial ribosomes). Whether "different species" should also use the organism of the seed sequence is
  under review.
- No resolution cutoff is applied; one tmRNA structure is a 13 Å cryo-EM model.
