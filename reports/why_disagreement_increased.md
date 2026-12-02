# Why the disagreement rate is 32.1% now and was 18.6% in the earlier project

*Rfam3DRealign, 2 December 2026. All numbers are computed by `scripts/realign/r9_disagreement_change.py` from the
comparison files of both projects (earlier project: `outputs/04_comparison/step2_r8`; this project: `outputs_realign/r4`).
Outputs: `outputs_realign/r9/`. STAR3D default parameters in both projects.*

---

## 1. The short answer

The two numbers measure different things on different sets of RNA pairs.

| | Earlier dataset (538 aligned pairs) | Current dataset (429 aligned pairs) |
|---|---|---|
| **Earlier definition**: nucleotides of RNA A placed differently / assessable nucleotides of RNA A | **18.6%** (8,996 / 48,399) | 23.8% (8,902 / 37,437) |
| **Current definition**: differing / (consistent + differing) correspondences | 25.9% (13,737 / 53,140) | **32.1%** (13,498 / 42,033) |

Reading the table:

1. **The definition changed (≈ +7 to +8 points).** On the *same* earlier pairs, the current definition gives 25.9%
   instead of 18.6%. On the current pairs, it gives 32.1% instead of 23.8%. The earlier project had already reported
   25.9% as its "set difference" (`results_report.md`, line 13); it was not the headline.
2. **The set of pairs changed (≈ +6 points).** With the definition fixed, the earlier pairs give 25.9% and the current
   pairs 32.1%. Almost all of this difference comes from two groups (Section 4):
   - **15 SAM-I riboswitch pairs, all 100% disagreement.** Not in the earlier dataset, and very probably engineered
     variants (Section 5).
   - **38 tRNA pairs involving a human mitochondrial tRNA (71.0%).** The earlier dataset had 26 such pairs (65.1%).
3. **The computation did not change.** 82 pairs are identical in both projects (same two sequences, same two structures,
   same STAR3D alignment). They give exactly the same counts in both projects: 23.2% under the current definition.
   The whole pipeline was also rerun from scratch today, and every alignment and count was reproduced
   (`outputs_realign/FRESH_RUN_20261202.md`).

Without SAM-I and the mitochondrial tRNA pairs, the current dataset gives **25.1%** (376 pairs). The earlier dataset
without its mitochondrial tRNA pairs gives **24.1%** (512 pairs). Both use the current definition.

---

## 2. Terms used

- **Correspondence (matching):** a residue of RNA A paired with a residue of RNA B. Rfam makes one when the two residues
  sit in the same seed-alignment column; STAR3D makes one for each line of its residue mapping.
- **Consistent:** a correspondence made by both methods.
- **Differing:** a correspondence made by one method only.
- **Coverage:** STAR3D correspondences / Rfam correspondences for a pair (how much of the molecule STAR3D aligned).
- **Stack-poor chain:** a chain whose STAR3D input has fewer helices of at least 3 base pairs than 75% of its family's
  median. STAR3D builds its alignment from such helices.

---

## 3. Reason 1: the definition (≈ +7 to +8 points)

### What changed

| | Earlier project (18.6%) | This project (32.1%) |
|---|---|---|
| Unit counted | a nucleotide of RNA A | a correspondence (a pair of residues, one from each RNA) |
| Which RNA is looked at | RNA A only | both RNAs |
| A one-position shift counts as | 1 nucleotide | 2 differing correspondences (Rfam's and STAR3D's) |
| A consistent position counts as | 1 nucleotide | 1 correspondence |
| Formula | (different partner + Rfam only + STAR3D only) / assessable nucleotides of A | differing / (consistent + differing) |

Because a shift is counted twice and agreement once, the same alignment gives a higher rate under the current
definition. It roughly doubles the rate when it is low.

The current definition is the one the professor set on 1 December 2026 ("no matching is also different from matching";
Disagreement = differing / (consistent + differing)). It is the standard set measure 1 − Jaccard similarity. It treats the
two methods and the two RNAs symmetrically, which the earlier RNA-A-only count did not.

### Example: tRNA, 6POM chain B vs 9LPC chain C (the same pair in both projects)

Both methods agree on 71 correspondences. They differ at one nucleotide:

| | A16 is matched to |
|---|---|
| Rfam | B16 |
| STAR3D | B17 |

- **Earlier definition:** 1 nucleotide of A placed differently out of 72, which is **1.4%**.
- **Current definition:** two differing correspondences (A16–B16 made by Rfam only, A16–B17 made by STAR3D only)
  against 71 consistent: 2 / (71 + 2) = **2.7%**.

Same alignment, same single disagreement: the rate doubles because each shift now counts as two correspondences.

### The kinds of differing correspondence, before and after

| Kind | Earlier dataset | Current dataset |
|---|---|---|
| Consistent | 39,403 | 28,535 |
| Differing, residue shared in A only | 1,415 | 1,440 |
| Differing, residue shared in B only | 2,251 | 1,890 |
| Differing, residues shared in A and B | 7,937 | 7,752 |
| Differing, no shared residue (one method leaves both residues unaligned) | 2,134 | 2,416 |
| **Disagreement** | **25.9%** | **32.1%** |

- **The earlier 18.6% left out most of the B-side cases.** A correspondence whose B residue is matched elsewhere by the
  other method was only partly visible from RNA A, so the old count missed much of row "shared in B only".
- **No shared residue:** the RNA-A view counted these as "Rfam only" or "STAR3D only" nucleotides. Here each is a
  differing correspondence.

---

## 4. Reason 2: the dataset (≈ +6 points)

### The path from the earlier pairs to the current pairs (current definition throughout)

| Step | Pairs | Disagreement |
|---|---|---|
| Earlier dataset | 538 | 25.9% |
| − pairs whose sequence pair is no longer in the dataset | 279 removed (27.6%) | |
| = earlier pairs whose two sequences are still paired today | 259 | 24.1% |
| same 259 sequence pairs, with the structures chosen today | 259 | 27.6% |
| + sequence pairs new in this project | 170 added (40.0%) | |
| **Current dataset** | **429** | **32.1%** |

Removing pairs *lowered* the rate (25.9 → 24.1). The rise comes from the structures now chosen for the same sequence
pairs (24.1 → 27.6) and from the added pairs (→ 32.1).

### 4a. Removed pairs (279): the Step 4 rules

| Why the pair is no longer formed | Pairs |
|---|---|
| a chain has a modified nucleotide in the region | 127 |
| a chain has an unobserved residue (no coordinates) in the region | 100 |
| both | 45 |
| both chains still eligible, sequence pair not formed | 7 |

The earlier project kept modified nucleotides (mapped to their parent base) and unobserved residues (it excluded only
the correspondences without coordinates). This project removes such regions entirely: Step 4, "complete and
unmodified". The rule matters most for tRNA:

| Earlier tRNA pairs | Pairs | Disagreement |
|---|---|---|
| with a modified nucleotide in a chain (native, cell-extracted tRNAs) | 200 | 23.8% |
| without | 150 | 35.4% |

Native tRNAs aligned better than unmodified ones. Example: human tRNA-Lys3 9DPL chain C is labelled "cellular
modified" (modified residues 2MG10, H2U16, H2U20, PSU27, 70U34, 12A37, PSU39…). It is now excluded.

### 4b. Same sequence pairs, other structures (177 of the 259): the ranking rule

For 177 of the 259 shared sequence pairs, the structures differ from those used earlier. Their disagreement rose from
24.5% to 29.6%.

| Why another structure pair is used now | Pairs |
|---|---|
| the earlier structures are still eligible, but another combination ranks first | 130 |
| an earlier structure is now excluded (modified nucleotide) | 35 |
| an earlier structure is now excluded (unobserved residue) | 12 |

The ranking changed:
- **Earlier:** the most completely observed combination first, then resolution.
- **Now:** the best (lowest) worse resolution of the two structures first, then summed resolution.

The median resolution hardly changed (3.1 Å vs 3.07 Å). Resolution alone does not identify the structure that STAR3D
aligns best, and one structure is often chosen for many pairs.

| Chain chosen now | Pairs now | Disagreement now | Note |
|---|---|---|---|
| 5CCB N, human tRNA-Lys3, X-ray 2.0 Å | 20 | 42.5% | replaces 9DOW C (cryo-EM 3.1 Å) in pairs such as 6T7T 6 – 9DOW C: 5.5% earlier, 5CCB N – 6T7T 6: 57.4% now |
| 6ZM6 B, human mitochondrial tRNA-Val, cryo-EM 2.59 Å | 20 | 74.9% | not used earlier (see 4c) |
| 8QBT 7, *E. coli* tRNA-Ala, cryo-EM 2.2 Å | 17 | 55.9% | 1 usable helix in its STAR3D input |
| 4V7E Ae, wheat P-site tRNA, cryo-EM 5.5 Å | 25 | 41.4% | not used earlier |

### 4c. Added pairs (170, 40.0%)

| Family | Added pairs | Disagreement | Differing correspondences | Why it entered |
|---|---|---|---|---|
| SAM-I riboswitch (RF00162) | 15 | **100%** | 1,778 (13% of all differing) | the genome check of the earlier project was dropped (see Section 5) |
| tRNA (RF00005) | 138 | 30.4% | 3,398 | other chains eligible under the new rules; includes 6ZM6 B (mitochondrial) |
| tmRNA (RF00023) | 1 | **100%** | 341 | 6Q9A 4 assigned by the identical-rows rule; partner 3IYQ A is a 13 Å cryo-EM model |
| tRNA-Sec (RF01852) | 5 | 43.9% | 231 | 7ZJW F (identical rows), 3ADB C (earlier flank rule no longer applied) |
| 5.8S rRNA (RF00002) | 7 | 22.5% | 251 | |
| SRP RNA (2), group II intron (1), CPEB3 ribozyme (1) | 4 | 0–49% | 73 | |

### Which family rates went up

| Family | Earlier pairs | Earlier % | Current pairs | Current % |
|---|---|---|---|---|
| 5S rRNA (RF00001) | 171 | 21.6 | 120 | 24.0 |
| 5.8S rRNA (RF00002) | 10 | 30.2 | 10 | 27.4 |
| tRNA (RF00005) | 350 | 28.9 | 272 | 31.3 |
| tmRNA (RF00023) | 0 | – | 1 | 100.0 |
| SAM-I (RF00162) | 0 | – | 15 | 100.0 |
| SRP (RF00169) | 1 | 100.0 | 2 | 37.2 |
| PreQ1 (RF00522) | 1 | 66.7 | 1 | 66.7 |
| tRNA-Sec (RF01852) | 1 | 11.0 | 6 | 39.1 |
| U4, U6, SSU, other families of the earlier set | 4 | 7.8–63.2 | 0 | – |

The **tRNA increase comes from mitochondrial tRNAs**:

| tRNA pairs | Earlier | Current |
|---|---|---|
| with a human mitochondrial tRNA | 26 pairs, 65.1% (8Z1F T, 8Z1G T) | 38 pairs, 71.0% (8Z1G T, 6ZM6 B) |
| all other tRNA pairs | 324 pairs, 25.6% | 234 pairs, **23.7%** |

Mitochondrial tRNAs are genuinely different molecules: shortened or missing D and T arms, and non-canonical tertiary
structure. 8Z1G T is a mitochondrial pre-tRNA with only one usable helix. Comparing them with cytoplasmic tRNAs produces
real, biologically expected disagreement, not an error in either method. The other tRNA pairs agree slightly
*better* than before.

### STAR3D coverage and stack-poor chains

| | Earlier | Current |
|---|---|---|
| Pairs with coverage ≥ 90% | 458 pairs, 19.4% | 347 pairs, 22.8% |
| Pairs with coverage < 90% | 80 pairs, 67.1% | 82 pairs, 71.2% |
| Share of all differing correspondences in pairs with coverage < 90% | 35.2% | 42.8% |
| Pairs without a stack-poor chain | 442 pairs, 21.3% | 373 pairs, 29.1% |
| Pairs with a stack-poor chain | 96 pairs, 46.8% | 56 pairs, 51.3% |

SAM-I is not stack-poor (5–6 helices per chain) but STAR3D covers only 29% of it. That is why the "without a stack-poor
chain" group rose: the 15 SAM-I pairs sit in it.

### Summary of the dataset effect (current definition)

| Data | Pairs | Disagreement |
|---|---|---|
| Current, all | 429 | 32.1% |
| Current, without SAM-I | 414 | 29.1% |
| Current, without mitochondrial tRNA pairs | 391 | 28.5% |
| Current, without SAM-I and mitochondrial tRNA pairs | 376 | **25.1%** |
| ... and STAR3D coverage ≥ 90% | 337 | 21.3% |
| Earlier, all | 538 | 25.9% |
| Earlier, without mitochondrial tRNA pairs | 512 | **24.1%** |

---

## 5. Points that need a decision (validity of declaring disagreement)

### 5.1 SAM-I: very probably engineered variants, against the wild-type rule (recommended: exclude)

- **The structures.** All 15 SAM-I pairs pair *B. subtilis* 4KQY A with one of 15 *Caldanaerobacter subterraneus*
  structures: 2YGH, 4AOB, 4B5R, 5FK1–5FKH, 7EAF.
- **The sequences.** Those 15 sequences differ from each other at only 1 to 7 positions (for example, 5FK2 differs
  from 5FK1 at one position, 5FK3 at two). This is the pattern of a series of engineered variants of one riboswitch,
  not of natural sequences.
- **Why they passed.** Each is a separate Rfam seed row because Rfam 15 imports sequences from RNAcentral, which
  includes sequences from PDB entries. So "identical to an Rfam seed row" does not prove wild type for these chains.
- **The earlier check.** The earlier project admitted none of the 16 because the sequence was not found in the organism's
  genome. This project dropped the genome search, and no engineering is documented in the PDB entity records.
- **The alignments.** STAR3D aligns only 29% of each pair and none of its correspondences agree with Rfam. Example:
  5FK1 A vs 4KQY A has 93 Rfam and 24 STAR3D correspondences; consistent 0, differing 117. With minimum stack size 2,
  SAM-I drops to 19.9% (coverage 98%), so the 100% reflects a STAR3D default-parameter failure on this fold as much as
  anything else.
- **Recommendation.** Exclude them as not wild type, or at least report them separately. The overall rate becomes
  **29.1%**. The primary citations of 5FK1–5FKH should be checked to confirm they are designed variants before the
  paper states it.

### 5.2 Mitochondrial tRNAs inside the tRNA family (recommended: keep, report separately)

- **The question.** Rfam's tRNA family includes mitochondrial tRNAs, so they are valid members. Their pairs with
  cytoplasmic tRNAs (71.0%) measure real structural divergence.
- **Recommendation.** Keep them, and report tRNA with and without mitochondrial tRNAs (23.7% vs 71.0%).

### 5.3 Very low-resolution models (open)

- **The case.** The tmRNA pair uses 3IYQ A, a 13 Å cryo-EM model. At that resolution nucleotide positions are modelled,
  not observed, and STAR3D aligns 10% of it.
- **The current rule and the option.** The methods have no resolution cutoff. A cutoff (for example ≤ 4.5 Å) is a
  defensible option; this pair alone adds 341 differing correspondences.

### 5.4 Other chains the earlier genome check could not verify (information)

- **The count.** 26 of the 83 chains in the current pairs had "genome not found" in the earlier project: the 16 SAM-I
  chains, 7 tRNA chains, 8IP8 SB (5.8S), 5AKA 7 (SRP) and the two CPEB3 ribozyme chains (RF00622).
- **The effect.** Pairs containing one of them: 133 pairs, 39.3%. The others: 296 pairs, 29.4%.
- **Caution.** A failed genome search is not proof of engineering (assemblies can be missing or incomplete), so these are
  not excluded automatically.

### 5.5 What to report

- **The professor's measure on the full dataset:** 32.1% (all 429 aligned pairs).
- **Next to it:**
  - the rate where STAR3D aligned the whole molecule (coverage ≥ 90%): 22.8%;
  - the breakdown in Sections 3 and 4.
- **The comparison with the earlier project:** state it on the same definition. Earlier 25.9% vs now 32.1%, or 24.1% vs
  25.1% without SAM-I and the mitochondrial tRNAs.
- **Interpretation:** at the correspondences where the methods disagree, the FR3D base pairs favour Rfam. Canonical
  base pairs are kept 54.4% by Rfam vs 38.7% by STAR3D (`outputs_realign/r4/metrics.json`). The disagreement rate
  measures where the methods differ, not how often Rfam is wrong.

---

## 6. Files

| File | Content |
|---|---|
| `scripts/realign/r9_disagreement_change.py` | the analysis in this report (runs in about a second) |
| `outputs_realign/r9/disagreement_change.json` | every number in this report |
| `outputs_realign/r9/family_change.tsv` | per family: pairs, disagreement and differing correspondences, earlier and current |
| `outputs_realign/r9/pair_path.tsv` | every pair: removed / same structures / other structures / added, rates and reason |
| `outputs_realign/r9/chain_contributions.tsv` | every chain: pairs and disagreement, earlier and current |
| `outputs_realign/FRESH_RUN_20261202.md` | the from-scratch rerun and its comparison with the earlier results |
