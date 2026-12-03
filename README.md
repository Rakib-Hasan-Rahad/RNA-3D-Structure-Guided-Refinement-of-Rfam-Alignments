# RNA 3D Structure-Guided Refinement of Rfam Alignments

**Testing Rfam seed-alignment correspondences against 3D structural alignment.**

Rfam seed alignments are curated multiple sequence alignments of RNA families, guided by a consensus secondary
structure; most have never been checked against 3D structure. This project links Rfam 15.1 seed sequences to
experimentally determined RNA structures, aligns pairs of those structures from different species with the 3D aligner
STAR3D, and compares the two alignments residue correspondence by residue correspondence. Where they disagree, it asks
which alignment keeps the base pairs of the two RNAs (FR3D and MC-Annotate) and which partner is closer in space, without
treating either alignment as ground truth, and derives candidate corrections of the seed alignment.

## Versions

| Version | Date | What it is | Where |
|---|---|---|---|
| **2.0.0 (current)** | 2 Dec 2026 | Rebuilt dataset and analysis (working name *Rfam3DRealign*): revised selection rules, disagreement counted on correspondences of both RNAs, STAR3D default parameters with minimum stack size 2 as a supplement, whole pipeline rerun from scratch and verified | this branch (`main`), [release v2.0.0](https://github.com/Rakib-Hasan-Rahad/RNA-3D-Structure-Guided-Refinement-of-Rfam-Alignments/releases/tag/v2.0.0) |
| 1.2.0 | 29 Nov 2026 | First version (cohort `step2_r8`, 538 aligned pairs, 18.6% of RNA-A nucleotides placed differently) | [release v1.2.0](https://github.com/Rakib-Hasan-Rahad/RNA-3D-Structure-Guided-Refinement-of-Rfam-Alignments/releases/tag/v1.2.0), branch [`v1`](https://github.com/Rakib-Hasan-Rahad/RNA-3D-Structure-Guided-Refinement-of-Rfam-Alignments/tree/v1) |

Version 2 keeps every file of version 1 (`outputs/`, `scripts/step*`, `docs/` describe version 1) and adds the
rebuilt analysis in `scripts/realign/` and `outputs_realign/`. Why the rate is 32.1% now and was 18.6% before: the
measure changed (correspondences of both RNAs instead of nucleotides of RNA A; 18.6% becomes 25.9% on the version-1
pairs) and so did the dataset; see [`reports/why_disagreement_increased.md`](reports/why_disagreement_increased.md).

## Results of version 2

**Interactive results browser:** <https://rakib-hasan-rahad.github.io/RNA-3D-Structure-Guided-Refinement-of-Rfam-Alignments/>
— overview, disagreement, structural evidence, families, every pair (correspondence map, STAR3D superposition with
bases, base pairs and distances), a worked correction example, methods with the full methodology site. A switch at the
top shows the results for STAR3D default parameters or minimum stack size 2.

| | STAR3D default (main) | Minimum stack size 2 (supplement) |
|---|---|---|
| Rfam 15.1 families screened | 4,227 | |
| Families / sequences / chains with a 3D structure | 118 / 294 / 2,299 | |
| … wild type | 105 / 242 / 2,143 | |
| … complete and unmodified region | 49 / 125 / 1,117 | |
| Cross-species RNA pairs | 458 (10 families) | 458 |
| Pairs aligned by STAR3D | 429 | 434 |
| **Disagreement** = differing / (consistent + differing) | **32.1%** (13,498 / (28,535 + 13,498)) | 29.8% |
| … pairs where STAR3D aligns ≥ 90% of the molecule | 22.8% (347 pairs) | 24.5% (382 pairs) |
| … pairs where STAR3D aligns < 90% | 71.2% (82 pairs) | 65.3% (52 pairs) |
| Canonical base pairs kept at a disagreement, Rfam / STAR3D (FR3D) | 54.4% / 38.7% | 42.0% / 53.9% |
| Noncanonical base pairs kept at a disagreement, Rfam / STAR3D (FR3D) | 19.1% / 21.9% | 12.7% / 26.7% |
| Residues whose STAR3D partner is closer in both superpositions | 5,548 (326 pairs) | 6,218 (349 pairs) |
| Discrepancies (residues of both RNAs) supported by both proximity and base pairs: STAR3D / Rfam | 1,030 / 434 | 1,243 / 394 |

*Consistent*: a correspondence made by both methods; *differing*: made by one method only (its residues are matched
elsewhere, or left unaligned, by the other). Pairs without a STAR3D alignment are not counted as disagreement.
Disagreement is concentrated in pairs where STAR3D aligns only part of the molecule, in the 15 SAM-I riboswitch pairs
(very probably engineered variants that Rfam imported as seed sequences; under review) and in pairs with the two
mitochondrial tRNAs. Without SAM-I and the mitochondrial tRNA pairs the default rate is 25.1%.

**Correction example** (browser, "Correction example"): 5S rRNA helix V of *M. tuberculosis* (9J1M B) and
*M. smegmatis* (9N5T B). A realignment of seed row X55251.1/3-116 derived from STAR3D agrees with STAR3D at 9 of 9
residues (Rfam 0), keeps the 4 helix V base pairs of 9J1M (Rfam 0), leaves the fit to Rfam's consensus structure
unchanged, and gives the row the residue/gap pattern of 6 other seed rows (the current pattern is unique to this row).

**Systematic evaluation of the discrepancies.** Every residue whose two alignments differ is judged by two
complementary criteria: spatial proximity of the aligned nucleotides (C1′ distance to each proposed partner, in a
superposition fitted only on the correspondences both methods share, because STAR3D's own superposition favours its own
partners) and conservation of their base pairs (FR3D). Results: `outputs_realign/r4/evaluation.json`, figure 10;
rules and checks: methodology site, Step 8.

## Verification
- The whole pipeline was rerun from scratch on 2 Dec 2026 without reusing earlier files (staging, STAR3D preprocessing
  and alignment of every pair with both parameter sets, FR3D, every analysis); every result was reproduced
  ([`outputs_realign/FRESH_RUN_20261202.md`](outputs_realign/FRESH_RUN_20261202.md)).
- The browser build (`scripts/realign/r10_results_browser.py`) stops unless, for every pair of both parameter sets,
  the status agrees with the STAR3D run record, the counts recomputed from the two alignments equal the analysis
  outputs, the C1′ distances agree, and the RMSD recomputed from the superposed coordinates equals the RMSD STAR3D
  reports (STAR3D superposes residue centroids of C3′, C4′, C5′, O3′, O5′ and P).

## Reproduce version 2
```bash
./setup.sh                                          # environment and pinned sources (see docs/REPRODUCE.md)
.venv/bin/python scripts/realign/r2a_review_new.py  # Step 2: regions not reviewed in version 1, IUPAC matches
.venv/bin/python scripts/realign/r2b_select.py      # Steps 2-5: eligibility and pairs
.venv/bin/python scripts/realign/r2c_stage.py       # Step 6: STAR3D input files
.venv/bin/python scripts/realign/r2d_funnel.py      # funnel counts
.venv/bin/python scripts/realign/r3_jobs.py <run>   # Step 7: STAR3D job list and runner inputs
# STAR3D (Java 8): copy outputs_realign/r3/returned/star3d_runner.py into outputs_realign/r3/upload/<run>/, run there
#   python3 star3d_runner.py <STAR3D_source> <workers>   (default parameters; one fresh STAR3D home per job)
# then copy its aln/star/ to outputs_realign/r3/aln/ and pre/<id>/ to outputs_realign/r3/returned/pre/
.venv/bin/python scripts/realign/r5_fr3d.py         # FR3D base pairs
.venv/bin/python scripts/realign/r4_analysis.py && .venv/bin/python scripts/realign/r4b_metrics.py   # Step 8
.venv/bin/python outputs_realign/min_stack_2/recompute.py   # supplement: minimum stack size 2
.venv/bin/python scripts/realign/r6_figures.py && .venv/bin/python scripts/realign/r6d_methods_figure_a4.py
.venv/bin/python scripts/realign/r4c_evaluation.py && .venv/bin/python scripts/realign/r4d_evaluation_check.py   # evaluation and its independent check
.venv/bin/python scripts/realign/r6e_evaluation_figure.py && .venv/bin/python scripts/realign/r6f_method_schematics.py   # figures 10-13
.venv/bin/python scripts/realign/r9_disagreement_change.py  # comparison with version 1
.venv/bin/python scripts/realign/r7_results_site.py && .venv/bin/python methodology_site/build_site.py
.venv/bin/python scripts/realign/r10_results_browser.py     # results browser (outputs_realign/results_browser)
```
`REALIGN_FRESH=1` makes staging, the job list, the comparison and FR3D ignore every earlier file. STAR3D alignments,
superpositions, MC-Annotate files and run records of both parameter sets, the staged inputs and the results browser are
in the [v2.0.0 release](https://github.com/Rakib-Hasan-Rahad/RNA-3D-Structure-Guided-Refinement-of-Rfam-Alignments/releases/tag/v2.0.0).

## Repository map (version 2 additions)
| Path | Contents |
|---|---|
| `PLAN.md` | Methods of version 2, status, headline numbers, revision history |
| `docs/DECISIONS_v2.md` | Decisions of version 2 and their reasons; open questions |
| `reports/why_disagreement_increased.md` | Why the rate differs from version 1, with examples |
| `scripts/realign/` | Pipeline of version 2 (r2a–r2d selection and staging, r3 jobs, r4 comparison, r5 FR3D, r6 figures, r7 site data, r9 comparison with version 1, r10 results browser) |
| `methodology_site/` | Methodology website (every step: rules, examples, input/output files, scripts); `python3 methodology_site/serve.py` |
| `site_v1_reference/` | Version-1 Step 2 stage tables read by the version-2 selection |
| `outputs_realign/r2/` | Reviewed regions, eligibility, pairs, staged-file list, funnel |
| `outputs_realign/r3/` | STAR3D job list and run records (alignments in the release) |
| `outputs_realign/r4/`, `r5/`, `r6/`, `r9/` | Comparison tables and metrics, FR3D annotations, figures, comparison with version 1 |
| `outputs_realign/min_stack_2/` | Supplement with minimum stack size 2: results, figures, comparison with the defaults, run records |
| `reference_checks/` | Checks of STAR3D inputs and of cropping (README in each folder; large data in the release) |
| Version 1 | `docs/` (methods, decisions, limitations of version 1), `scripts/step*`, `outputs/`, `cache/`, `tests/`, `env/` |

## Data sources and versions
Rfam 15.1 seed alignments · wwPDB `pdb_seqres` (snapshot 7 Nov 2026) and RCSB PDB mmCIF files · NCBI taxonomy ·
STAR3D v1.2 with its bundled MC-Annotate · FR3D (fr3d-python, commit 288f98c). Checksums are in `config.yaml` and
`logs/sources_manifest.tsv`.

## Citation
See [`CITATION.cff`](CITATION.cff). Manuscript in preparation (ICCABS 2027).

## License
Code: MIT. Generated data and documentation: CC BY 4.0. Third-party data keep their own terms (Rfam and PDB data
are CC0; NCBI data are public domain). STAR3D is not redistributed here (its distribution contains no license file); `setup.sh` downloads it. See [`LICENSE`](LICENSE).
