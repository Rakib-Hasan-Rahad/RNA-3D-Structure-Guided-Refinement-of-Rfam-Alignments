# Rfam3DRealign: build plan (started 2026-12-01)

A new version of the RfamAlign3D study, built on the methods decided on 2026-12-01 and 2026-12-02 after a review of the
version-1 methods (decisions and reasons: docs/DECISIONS_v2.md).
Existing results are reused wherever the new rules do not change them. Only what the new methods require is run.

## 1. Data selection (a series of filters; every count is reported as data -> action -> data)
1. Rfam 15.1 seed alignments (4,227 families, 109,390 rows).
2. Rfam sequences with a 3D structure: the ungapped seed row occurs inside one PDB RNA chain, letter for letter, or
   through IUPAC codes (NC-IUB 1984; every code, N included, matches the standard bases it denotes; a residue without a
   base never matches; used only where no seed row matches letter for letter, and only if one seed row fits). A region is
   assigned to the seed row identical to its whole length (shorter rows inside it are not alternatives); several such
   rows are acceptable when aligned identically (same gapped row), otherwise an explicit annotation or the chain's
   species must identify one. The region must
   have deposited coordinates that can be staged. Candidate chains come from Rfam's own PDB
   annotations (row tags, Rfam.pdb.gz, pdb_full_region, PDB IDs named in the family text); sequences from the wwPDB
   pdb_seqres file (snapshot 7 Nov 2026); every match confirmed in the mmCIF entry (RCSB PDB).
3. Wild type: the matched sequence equals an Rfam seed row (Rfam is the reference); the seed row is not a synthetic or
   placeholder-taxon sequence; the PDB entity does not document engineering (mutation field, or terms such as mutant,
   engineered, chimera, fusion, linker); no residue without a defined base (component N, e.g. an engineered abasic
   site: a natural RNA has a base at every position). No genome search.
4. Usable structure: species known (NCBI taxonomy); no modified nucleotide and no residue without coordinates inside the
   matched region (residues with incomplete atoms are kept). Residues outside the matched region are ignored.
   No resolution cutoff, no length cutoff.
   Criteria are applied as one conjunction; each excluded region is labelled with the first criterion it fails in the
   order of Steps 2-4, and the funnel counts (scripts/realign/r2d_funnel.py) are computed from these labels.
5. Pairs: same family, different sequences, different species, different PDB entries; one structure pair per sequence
   pair, choosing the combination with the best (lowest) worse resolution, then summed resolution, then identifiers.
6. Structure preparation: first model, first alternate conformation, matched region only (coordinates copied unchanged),
   author numbering kept; multi-character chain identifiers written as A. (Cropping check on the previous dataset:
   90.4% of pairs identical inside the region.)

## 2. Alignment
STAR3D v1.2 with its default parameters (minimum stack size 3, RMSD cutoff 4.0 A, gap opening -5, gap extension -2,
match 3, mismatch 0); one run per pair. All results, figures and both websites use the defaults (decision 2 Dec 2026).
Supplementary analysis for the professor: the same pairs aligned with minimum stack size 2 (-s 2, requested 1 Dec 2026)
and analysed with the same scripts: outputs_realign/min_stack_2 (recompute.py, figures.py, comparison_with_default.txt).

## 3. Analysis (professor's definitions)
- Matchings (residue correspondences): Rfam = residues in the same seed column; STAR3D = its residue mapping.
- Consistent: a correspondence made by both methods (present in both alignments).
- Differing: a correspondence made by only one method, including those whose residues the other method leaves unaligned
  ("no matching is also different from matching"). Four kinds, counted symmetrically, never per single residue: shares
  its A residue, its B residue, both, or no residue with the other alignment.
  differing = shared residue in A + in B + in both + no shared residue.
- Disagreement = differing / (consistent + differing)   (equal to 1 - Jaccard similarity of the two alignments).
  Pairs without a STAR3D alignment are not counted as disagreement and are reported separately (nothing to compare).
- Base-pair evidence (FR3D and MC-Annotate, every statistic for both), on the same basis as the disagreement rate:
  canonical = cWW A-U, G-C, G-U; noncanonical = all other Leontis-Westhof classes. Three cases by the number of
  residues of the base pair matched differently (0, 1, 2; a residue aligned by one method only counts as different).
  * Consistent: conserved with the same class; substitution = conserved with different bases.
  * At a disagreement: kept by Rfam only, STAR3D only, both, neither. Rate A = noncanonical share of base pairs at a
    disagreement; rate B = share of each type at a disagreement.
- Geometric check: C1'-C1' distance to both partners, in the STAR3D superposition and in a superposition fitted on the
  consistent correspondences; residues whose STAR3D partner is closer in both are candidate refinements of Rfam.
- Framing: the rate measures disagreement between the two alignments, not Rfam errors; candidate Rfam errors are the
  disagreements supported by base-pair conservation and geometry.
- Removed from the previous version: disagreement regions, region cutoffs, net gain, resampling statistics,
  "accessible nucleotides", summed RMSDs.

## 4. Rules for the write-up
No infrastructure details anywhere (where or on what anything ran). Short, confident method text. Figures
self-contained; data collection figure = data/action zigzag with counts.

## Status (2026-12-02)
| Step | Script | Output |
|---|---|---|
| Review of regions never reviewed before + IUPAC matches | scripts/realign/r2a_review_new.py | outputs_realign/r2/review_new.tsv |
| Selection and pairs | r2b_select.py | r2/candidate_review.tsv, eligible_intervals.tsv, pairs.tsv, funnel.json |
| STAR3D inputs | r2c_stage.py | r2/inputs_star3d/, staged.tsv |
| STAR3D job list | r3_jobs.py | r3/jobs.tsv |
| STAR3D, default parameters (all pairs, from-scratch run 2 Dec) | outputs_realign/r3/returned/star3d_runner.py | r3/aln/, r3/returned/ |
| FR3D (81 entries, all annotated in the from-scratch run) | r5_fr3d.py (REALIGN_FRESH=1), r5/fr3d/run_fr3d.py | r5/fr3d/ |
| Comparison (correspondences, base pairs, geometry) | r4_analysis.py | r4/*.tsv(.gz), summary.json |
| Metrics | r4b_metrics.py | r4/metrics.json, family_metrics.tsv |
| Systematic evaluation of the discrepancies (spatial proximity + base-pair conservation) | r4c_evaluation.py, r6e_evaluation_figure.py; independent check r4d_evaluation_check.py | r4/evaluation_residues.tsv.gz, evaluation.json, r6/figures/fig10_evaluation (also for min_stack_2) |
| Supplementary: minimum stack size 2 | outputs_realign/min_stack_2/recompute.py, figures.py | min_stack_2/r4/, figures/, comparison_with_default.txt |
| Figures 1-9, methods figure (A4) | r6_figures.py, r6d_methods_figure_a4.py | r6/figures/ |
| Results website | r7_results_site.py | outputs_realign/results_site/ (http://127.0.0.1:8791/) |
| Why the rate differs from the earlier project (18.6%) | r9_disagreement_change.py | outputs_realign/r9/, reports/why_disagreement_increased.md |
| Results browser, default and stack size 2 (switch), verified against the outputs; methodology site bundled | r10_results_browser.py, results_browser_index.html | outputs_realign/results_browser/ (http://127.0.0.1:8794/) |
| Methodology website (steps, analysis pages, file explorer, glossary) | methodology_site/build_site.py, assets/*.js | methodology_site/ (python3 methodology_site/serve.py, http://127.0.0.1:8793/) |
Environment: .venv (Python 3.11: gemmi 0.7.5, fr3d 288f98c, pandas, matplotlib).
Headline (STAR3D defaults): 458 pairs / 10 families; 429 aligned, 29 without similar stacks (24 with 9HM0 chain t, 3 with
8Z1G T or 8ASW X, 2 tmRNA with 5ZEY; not counted as disagreement). Disagreement = differing / (consistent + differing) =
13,498 / (28,535 + 13,498) = 32.1%; 22.8% in the 347 pairs with STAR3D coverage >= 90% and 71.2% in the 82 pairs below
(STAR3D aligns only part of the region, e.g. SAM-I, coverage 0.29). FR3D base pairs at a disagreement, kept by Rfam /
STAR3D: canonical 54.4% / 38.7%, noncanonical 19.1% / 21.9%. 5,548 refinement candidates.
Supplementary (minimum stack size 2): 434 aligned; 29.8% (24.5% at coverage >= 90%); canonical 42.0% / 53.9%.
Funnel (chains): 13,043 candidates; 2,299 with a 3D structure; 2,143 wild type; 1,117 complete and unmodified (1,122
regions, 125 sequences, 49 families).
Open: PDB species labels. 415 of the earlier 862 regions carry a PDB source organism that differs from the organism of
their seed row (mostly benign: identical 5S/5.8S rRNA in several mammals; some mislabels: yeast tRNA-Phe in bacterial
ribosomes labelled E. coli / T. thermophilus); 29 tRNA pairs join two sequences whose seed rows come from one species.
Open (reports/why_disagreement_increased.md, section 5): SAM-I (15 pairs, 100%): the 16 Caldanaerobacter/B. subtilis
sequences are very probably engineered variants imported into Rfam as seed rows (the earlier genome check rejected all 16);
recommended: exclude (overall 29.1%). Mitochondrial tRNAs (6ZM6 B, 8Z1G T; 38 pairs, 71.0%): keep, report separately.
No resolution cutoff: tmRNA 3IYQ A is a 13 A model.

## Revision history (newest last; numbers in earlier entries are superseded by the Status above)

## Revision (2026-12-01, professor's instruction): IUPAC matching and refined comparison metrics
- Seed sequences with ambiguity codes: N matches only an N residue; R, Y, S, W, K, M, B, D, H, V match the nucleotides they denote.
  An IUPAC-compatible match is used only where no seed sequence is identical to the region letter for letter.
  Result: 11 IUPAC regions (6 PreQ1 via N; 6BG9 A/B, 1ESY A, 1F6U B, 2N1Q A via S/Y already matched identically by another
  seed sequence, which takes precedence). Selected pairs unchanged (450; 422 aligned); no new STAR3D or FR3D runs required.
- Comparison metrics (r4b_metrics.py -> outputs_realign/r4/metrics.json, family_metrics.tsv):
  disagreement = differing matchings / matchings aligned by both methods = 28.0% (22.2% where STAR3D coverage >= 90%);
  2,148 matchings aligned by one method only reported as coverage differences; 5,463 refinement candidates
  (STAR3D partner closer in both superpositions).
- Methodology figure (A4): scripts/realign/r6d_methods_figure_a4.py -> outputs_realign/r6/figures/fig_methods_a4.{png,pdf}.

## Revision (2026-12-01): disagreement and base-pair counting as defined in the meeting with the professor
Source: meeting transcript (counting "based on the matching, not individual residues"; three cases for a non-consistent
matching; "these two cases are the ones you want to analyze"; one denominator throughout; rates A and B; substitution).
- Matchings: consistent (in both alignments); differing = shares its A residue (conflict_A), its B residue (conflict_B) or
  both (conflict_AB) with a different matching of the other alignment; no shared residue (unmatched_other) reported
  separately. Disagreement = differing / (consistent + differing) = 10,842 / 38,666 = 28.0%. The per-pair rate in
  outputs_realign/r4/pairs.tsv now uses this definition (previously (union − consistent) / union); new columns differing,
  one_method_only.
- Base pairs: same denominator, i.e. only base pairs whose two residues are matched by both methods (new columns joint,
  residues_differing, rfam_target_letters, star3d_target_letters in base_pairs.tsv.gz). Three cases by the number of
  residues matched differently (0, 1, 2). FR3D: canonical at a disagreement kept by Rfam 53.6% vs STAR3D 55.7% (n = 2,407);
  noncanonical 14.8% vs 31.2% (n = 919). Previously reported 50.6% vs 36.6% and 18.2% vs 21.0% included base pairs whose
  residues STAR3D did not align.
- Rate A (noncanonical share of base pairs at a disagreement): FR3D 27.6%, MC-Annotate 30.9%. Rate B (share of each type
  at a disagreement): canonical 13.5% / 13.8%, noncanonical 17.1% / 18.2%.
- Consistent base pairs: conserved 90.6% canonical, 59.5% noncanonical (FR3D); substitution (same class, different bases)
  54.5% and 16.8% of conserved pairs.
- Figures: fig3 (case labels), fig5 (conserved / substituted / not conserved), fig6 (same denominator), fig8c, new fig9
  (rates A and B); results and methodology websites updated. Matchings, geometry and all other outputs unchanged.
- Methodology website: new navigation group "Analysis" (Step 8 plus two interactive pages, assets/analysis.js):
  8.A worked example (editable hairpin alignment: matching cases, disagreement formula, the three base-pair cases,
  substitution, rates A and B, then the same calculation over all pairs from metrics.json); 8.B pair calculator
  (recomputes the cases, disagreement and base-pair outcomes of any aligned pair in the browser from the pair data of the
  results site and checks them against r4_analysis.py; every 5th pair checked: 85/85 identical).

## Revision (2026-12-02): STAR3D minimum stack size 2, and the professor's disagreement rule
- STAR3D: all 450 pairs aligned with a minimum stack size of 2 (option -s 2; other parameters default), as instructed by
  the professor (1 Dec 2026). Alignments: outputs_realign/r3/aln; run record: outputs_realign/r3/returned_min_stack_2.
  426 pairs aligned, 24 without similar stacks. The default (-s 3) results are kept in outputs_realign/archive_min_stack_3
  (recomputed with the same scripts by archive_min_stack_3/recompute.py).
- Disagreement (professor, 1 Dec 2026: "No matching is also different from matching"; last worked example 6/10): every
  residue correspondence made by only one method is a disagreement, including those whose residues the other method
  leaves unaligned. Disagreement = differing / (consistent + differing) = 1 − Jaccard similarity of the two alignments.
  Stack size 2: 11,958 / (29,395 + 11,958) = 28.9% (24.7% in the 376 pairs with STAR3D coverage >= 90%); stack size 3: 31.8%.
  Differing by kind: shared residue in A 1,319, in B 1,761, in both 7,735, no shared residue 1,143.
- Terminology (2026-12-02): "differing" now means every correspondence made by one method only (all four kinds), so the
  formula reads Disagreement = differing / (consistent + differing). Columns of outputs_realign/r4/pairs.tsv and
  family_metrics.tsv: differing (all four kinds), differing_shared_residue, differing_no_shared_residue (replacing the
  earlier differing = shared-residue kinds only and one_method_only). Values unchanged.
- Base pairs on the same basis: a residue aligned by one method only counts as matched differently and a pair is not kept
  by a method that leaves one of its residues unaligned; base pairs with a residue aligned by neither method are left out.
  FR3D canonical at a disagreement kept by Rfam 41.7%, by STAR3D 55.7%; noncanonical 12.6% vs 26.8%. Rate A 33.0%;
  rate B canonical 16.1%, noncanonical 24.9%. Consistent: conserved 90.8% / 59.7%, substituted 53.2% / 17.0%.
- Open question to the professor: whether the 24 pairs without a STAR3D alignment count as disagreement (currently
  reported separately).

## Revision (2026-12-02): selection fixes and decisions on unaligned and abasic pairs
- 6BG9 A/B (RF00175): the IUPAC match (AB078005.1/649-688, S at one position) had replaced the letter-for-letter match
  (AF042100.1/691-730). r2b_select.py now keeps IUPAC matches apart and uses one only where no seed row matches letter
  for letter (and only if unique). 6BG9 forms no pair; no result changed.
- Funnel: the stage counts were computed by an unscripted command from first-failure labels assigned in a different
  order from the stages (e.g. a synthetic-seed region with an unobserved residue counted as wild type). Criteria are now
  ordered as in the methods (Step 2: assignment, confirmation, coordinates; Step 3: engineering, synthetic seed,
  abasic/unknown residue; Step 4: modified, unobserved, species), every failed criterion is recorded (all_exclusions),
  and scripts/realign/r2d_funnel.py computes funnel_figure.json. Regions without usable coordinates now leave at Step 2.
  Wild-type stage: 96 families / 214 sequences / 1,768 chains (previously reported 101 / 232 / 1,848).
- Abasic sites (decision 2 Dec 2026, not wild type): regions containing component N are excluded at Step 3. Removes
  6E1U, 6E1V, 6E1W, 7E9E (6E1S, 6E1T already excluded as documented engineering) and the pairs 7E9E-7REX and
  6E1V-7REX (66.7% disagreement each). 448 pairs, 424 aligned; the other 446 pairs are unchanged.
- Pairs without a STAR3D alignment (decision 2 Dec 2026): not counted as disagreement, reported separately.
- The comparison (r4_analysis.py, r7_results_site.py) now uses only the pairs in r2/pairs.tsv; r3/jobs.tsv remains the
  record of the 450 STAR3D runs. r5_fr3d.py keeps its own earlier annotations when they cover the needed chains.

## Revision (2026-12-02): sequence ambiguities
- Compared on the data: (a) N in a seed row matching only N vs any base: no change in the eligible set (all extra
  matches already have an identical seed row); any base adopted (IUPAC meaning; a residue without a base never
  matches, so the abasic PreQ1 constructs 6E1S-6E1W, 7E9E no longer match). (b) Regions matched by several seed rows:
  excluded (v1) vs assigned to the row identical to the whole region (319 regions; shorter rows inside the region are
  not alternatives) and to identically aligned identical rows (71 regions). 390 regions assigned, 260 pass every
  later criterion; 3 regions previously assigned by organism to a shorter row are now assigned to the full-length row.
  10 regions remain excluded (identical rows aligned differently, e.g. 5O9Z chain 4, human U4 snRNA).
- Effect: 10 new pairs (5.8S rRNA 4 with 8CCS CC; tmRNA 2 with 6Q9A 4; SRP RNA 1LNG B-5NCO 1; tRNA-Sec 3 with 7ZJW F);
  no existing pair changed. STAR3D (-s 2 and default) and FR3D run for the new pairs only
  (default: r3/returned_add_20261202, returned_add2_20261202; stack size 2: min_stack_2/run_records). New script r3_jobs.py builds
  the STAR3D job list (reproduces the 450 recorded jobs) and the runner inputs for new pairs.
- 6AH3 chain T (yeast pre-tRNA-Phe): region 5-77 identical to K01553.1/1-73, flanks (5' leader,
  3' trailer) removed, no engineering documented: eligible (it was excluded in the earlier project only by the genome
  check that this version does not use). Its sequence is represented in pairs by 6XIR AX (3.2 A) and 4V4P BB.

## Revision (2026-12-02): main results with STAR3D defaults
- Decision (researcher, 2 Dec 2026): all reports, figures and both websites show the results with STAR3D default
  parameters. The minimum-stack-size-2 analysis is supplementary, for the professor.
- Files: outputs_realign/r3/aln and r3/jobs.tsv now hold the default alignments (previously in archive_min_stack_3, now
  retired); the stack-size-2 alignments, job list and run records moved to outputs_realign/min_stack_2 with
  recompute.py, figures.py and comparison_with_default.txt. r4, r6 and both websites recomputed from the defaults.
- Interpretation (defaults): disagreement is concentrated in pairs in which STAR3D aligns only part of the region
  (coverage < 90%: 82 pairs, 71.2%) and there the base-pair evidence favours Rfam (canonical kept 54.4% vs 38.7%), so the
  rate is reported as disagreement between the methods, not Rfam error; candidate Rfam errors are disagreements where
  STAR3D keeps the base pair and its partner is closer in both superpositions.

## Revision (2026-12-02): from-scratch rerun, comparison with the earlier project, results browser
- Whole pipeline rerun in an empty folder without reusing earlier files (REALIGN_FRESH=1 in r2c, r3_jobs, r4, r5): every
  chain staged again, STAR3D preprocessing and alignment of all 458 pairs (default and -s 2), FR3D of all 81 entries,
  all analyses, figures and websites. Every output identical to the earlier results (alignments apart from the time
  stamp); one correction: funnel_figure.json had 434 aligned pairs (stack-size-2 count) instead of 429 (figure 1 fixed).
  Record: outputs_realign/FRESH_RUN_20261202.md. Not rerun: pinned inputs and network-based checks of the earlier
  project (fixed for the snapshot). r6b_method_figure.py (unused draft) moved to scripts/realign/superseded.
- Family label fix: RF00622 is the CPEB3 ribozyme (was labelled MT-RNR2-like in the figure and website scripts).
- Earlier project 18.6% vs 32.1% now (r9_disagreement_change.py): definition (RNA-A nucleotides vs correspondences of both
  RNAs) 18.6 -> 25.9% on the earlier pairs; dataset 25.9 -> 32.1%, almost entirely SAM-I (15 pairs, 100%) and
  mitochondrial tRNA pairs (38 pairs, 71.0%); without them 25.1% vs 24.1% (earlier, without its mitochondrial pairs).
  The 82 pairs common to both projects give identical counts.
- Results browser (r10_results_browser.py): the earlier project's results explorer rebuilt for the current data, with
  the methodology site bundled (methodology/; links relative so it works without its server, previews excepted).

## Revision (2026-12-02): results browser for both STAR3D parameter sets
- One browser for both parameter sets (switch at the top; ?p=s2): every number, figure, pair view and the correction
  example are built from the alignments and comparison outputs of the selected set. The build (r10_results_browser.py)
  stops unless, for every pair: the status agrees with the STAR3D run record, the alignment header states the set's
  minimum stack size, the counts recomputed from both alignments equal r4/pairs.tsv, C1' distances equal r4 geometry,
  and the RMSD recomputed from the superposition equals STAR3D's (STAR3D superposes residue centroids of C3', C4', C5',
  O3', O5', P; verified in its source, STAR3D.java/PDB.java). Default: 458/429/429/429, 4,596 distances; stack size 2:
  458/434/434/434, 4,654 distances. 256 of the 429 pairs aligned in both have an identical STAR3D mapping.
- Colours: Rfam orange, STAR3D blue, consistent grey, differing purple, in every legend, map, table and 3D view.
- Pair page: correspondence map, STAR3D superposition (bases, FR3D base pairs, partner lines and distances, toggles),
  residue table, and details (outcomes by RNA, disagreement regions, RMSD and distances in both frames, all base pairs,
  downloads).
- Correction example (9J1M B / 9N5T B, 5S helix V): candidate realignment of seed row X55251.1/3-116 derived from
  STAR3D; agreement with STAR3D 0/9 -> 9/9; helix V base pairs of 9J1M kept 0/4 -> 4/4; fit to SS_cons unchanged
  (22/30); the Rfam row's gap pattern is unique among the 712 seed rows, the candidate's is shared by 6 rows.

## Revision (2026-12-02): systematic evaluation of the discrepancies (professor's two criteria)
- Every residue whose two alignments differ (both RNAs; 17,579 by default: 9,417 different partners, 6,809 Rfam only,
  1,353 STAR3D only) is evaluated by spatial proximity of the aligned nucleotides and by conservation of their base pairs
  (meeting with the professor: C1' distance to each proposed partner, the closer one is better, no length constraints;
  whoever keeps the base pair suggests the correct alignment).
- Most accurate implementation, chosen by comparison (r4c_evaluation.py, evaluation.json): STAR3D's own superposition
  favours STAR3D (fitted on its own correspondences): STAR3D partner closer for 77.9% of decided residues (1.0 A margin)
  vs 61.8% in a superposition fitted only on the correspondences both methods share (local, +-10 residues, >= 5 shared,
  else global). C1' (professor) as representative; base centroid agrees for 83%; backbone centroid (STAR3D's fit atoms)
  is the most biased. Margin 1.0 A (coordinate error). One-method residues: partner within STAR3D's 4.0 A cutoff.
  Base pairs: FR3D, same Leontis-Westhof class; MC-Annotate agrees for all 3,789 residues both decide.
- Verdicts (default): both criteria STAR3D 1,030, both Rfam 434, conflict 942, proximity only STAR3D 6,517 / Rfam 3,384,
  base pairs only STAR3D 217 / Rfam 1,752, undecided 3,303. Criteria agree for 60.8% where both decide (38.2% in
  STAR3D's own superposition). No unbiased superposition for 3,915 residues (pairs with < 3 shared correspondences, SAM-I).
- Revised 3 Dec 2026 (DECISIONS_v2.md): verdicts only for the 9,417 residues with two different partners; closer partner,
  no margin; same superposition (local +-10 / >= 5, else global). Proximity: STAR3D 5,119, Rfam 3,374, 923 not testable,
  1 tie (60.3% STAR3D; 61.0 / 61.8 / 62.9% with 0.5 / 1.0 / 2.0 A margins). Base pairs (FR3D): STAR3D 1,165, Rfam 1,163.
  Verdicts: both STAR3D 827, both Rfam 419, conflict 708, proximity only 3,840 / 2,699, base pairs only 82 / 292,
  undecided 550; agreement 63.8% (1,246 of 1,954). One-method residues (6,809 Rfam only, 1,353 STAR3D only) are
  described: median single-partner distance 8.0 A and 3.6 A. The verdict lines above are the earlier definition.
- Methodology site: task 8.5 with rules, worked example (9J1M B A83-A86), tables and figure 10; results browser:
  structural-evidence section and per-residue verdicts; glossary and term definitions; the shared-residue breakdown of
  differing correspondences is shown only in the methodology site.
- Independent check (r4d_evaluation_check.py: gemmi coordinates, scipy superposition, browser correspondences, raw
  base-pair table): frame, every distance in both superpositions and every base-pair count reproduced for all
  residues of both parameter sets (default 17,579; stack size 2 16,083).
