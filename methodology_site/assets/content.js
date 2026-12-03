/* Rfam3DRealign methodology. {{path}} values are computed from the project files by build_site.py (data/facts.json).
   "repo:<path>" is relative to the Rfam3DRealign folder; "stages:<file>" refers to data/step2_stages/. */
window.SITE = {
  title: "Rfam3DRealign methodology",
  subtitle: "Structure-based assessment of Rfam seed alignments using experimentally determined RNA 3D structures",
  groups: [
    { id: "prep", title: "Dataset construction" },
    { id: "align", title: "Structural alignment" },
    { id: "analysis", title: "Analysis" }
  ],
  steps: [
  /* ------------------------------------------------------------------ STEP 0 */
  {
    id: "s0", group: "prep", num: "0", title: "Data sources and software", tag: "inputs",
    purpose: "Define the reference data and the software used throughout the study.",
    summary: `The reference is the Rfam 15.1 seed alignment set. Candidate structures are taken from Rfam's PDB annotations and the wwPDB sequence file pdb_seqres (snapshot of 7 November 2026); coordinates, chemical composition, source organism and resolution are read from the mmCIF entries downloaded from the RCSB PDB. Pairwise structural alignment uses STAR3D v1.2 with its default parameters; base pairs are annotated with FR3D and with MC-Annotate (as invoked by STAR3D).`,
    scripts: [["repo:scripts/fetch_sources.py", ".venv/bin/python scripts/fetch_sources.py"]],
    stats: [["Rfam release", "15.1"], ["Structural aligner", "STAR3D v1.2, default parameters"], ["Base-pair annotation", "FR3D, MC-Annotate"], ["Structure format", "mmCIF, model 1"]],
    tasks: [
      { t: "Reference alignment",
        what: "The Rfam 15.1 seed alignments (Rfam.seed.gz) are the sole alignment reference. Full alignments, cmalign output and other releases are not used.",
        why: "Seed alignments are the curated alignments from which Rfam covariance models are built; they are the object under assessment.",
        ex: [{ text: "Reference policy in the project configuration.", file: "repo:config.yaml", q: "reference" }] },
      { t: "Structural aligner",
        what: "STAR3D v1.2 is run as distributed, with its bundled MC-Annotate and RemovePseudoknots programs. All parameters keep their default values (minimum stack size 3 base pairs, RMSD cutoff 4.0 Å). A supplementary analysis with a minimum stack size of 2 is described in Step 7.",
        why: "STAR3D anchors an alignment on stacks; with the default of 3 base pairs, structures whose helices are short or interrupted in the deposited model provide too few anchors (Step 7)." }
    ],
    checks: ["Input archives verified against pinned SHA-256 checksums"]
  },
  /* ------------------------------------------------------------------ STEP 1 */
  {
    id: "s1", group: "prep", num: "1", title: "Rfam seed alignment inventory", tag: "inventory",
    purpose: "Parse every Rfam 15.1 seed alignment into a structured, row-level record that later steps can query.",
    summary: `All {{step1.families}} seed alignments ({{step1.seed_rows}} sequences) are parsed. For each seed sequence the gapped and ungapped forms and the alignment columns are recorded, together with every explicit seed-sequence-to-PDB-chain annotation. Seed sequences containing IUPAC ambiguity codes ({{ambig.rows}} sequences) are retained and handled as described in task 1.3.`,
    scripts: [["repo:scripts/step1_inventory.py", ".venv/bin/python scripts/step1_inventory.py"]],
    stats: [["Families", "{{step1.families}}"], ["Seed rows", "{{step1.seed_rows}}"], ["Explicit row→chain links", "{{step1.links}}"], ["Families with a linked sequence", "{{step1.families_with_link}}"]],
    tasks: [
      { t: "Row-level parsing of seed alignments",
        what: "Each seed sequence is stored with its family, identifier (accession/start-end), gapped and ungapped sequence and the family consensus structure.",
        why: "The Rfam correspondence between two sequences is defined by their shared alignment columns, so the gapped rows are retained exactly.",
        ex: [{ text: "Seed sequence X75601.1/91-203 (5S rRNA, Mycobacterium tuberculosis).", file: "repo:outputs/01_inventory/seed_rows.jsonl.gz", q: "X75601.1/91-203", peek: { k: "grep", q: "\"X75601.1/91-203\"", n: 1, json: true } }] },
      { t: "Explicit PDB annotations",
        what: "Stockholm annotations of the form #=GR <sequence> <PDB>_<chain>_SS are recorded as explicit links; PDB identifiers given without a chain are recorded separately as leads.",
        why: "These annotations are Rfam's own statements that a seed sequence corresponds to a solved structure.",
        ex: [{ text: "Explicit links of the PreQ1 riboswitch family (RF00522).", file: "repo:outputs/01_inventory/row_pdb_links.tsv", q: "RF00522", peek: { k: "table", q: "RF00522", n: 4 } }] },
      { t: "Sequence ambiguities and how they are resolved",
        what: "A structure is compared only when its region is identical to an Rfam seed sequence; identity with a natural seed sequence is the evidence that the molecule is wild type, and the seed row supplies the Rfam alignment of that region. Identity can be ambiguous in six ways. Each rule below decides identity only; Step 3 then still excludes documented engineering, synthetic seed sequences and residues without a base, so only wild-type RNAs are kept. {{ambig.rows}} seed sequences ({{ambig.families}} families) contain IUPAC codes; in the current data no compared region depends on an IUPAC match. Rules 4–5 assign {{funnel_counts.reassigned.assigned}} regions that a stricter rule would discard, {{funnel_counts.reassigned.eligible}} of which pass every later criterion.",
        tables: [
          { title: "Issues and rules",
            head: ["Issue", "Rule", "Example"],
            rows: [
              ["1. IUPAC code (R, Y, S, …) in a seed sequence: the base of that record was not fully determined.", "The code matches the bases it denotes (table below); the structure residue must be a standard, unmodified base.", "AB078005.1/649-688 (HIV-1 dimerization signal) has S (C or G) where 6BG9 chain A has C: compatible."],
              ["2. N in a seed sequence.", "N stands for any of A, C, G, U, as in the IUPAC recommendations. A structure residue without a base (abasic site, component N) never matches.", "URS0000E60BA5_119072/1-33 (PreQ1 riboswitch) has N at positions 13–14, copied from a construct. 6E1U–6E1W and 7E9E carry abasic residues there: no match. 6VUH and 7E9I carry A: compatible, but see rule 3."],
              ["3. A region matches one seed sequence letter for letter and another only through IUPAC codes.", "The letter-for-letter match is used. An IUPAC match is used only when no seed sequence is identical, and only if a single seed sequence fits.", "6BG9 A/B are assigned to AF042100.1/691-730 (identical), not AB078005.1/649-688 (S). 6VUH and 7E9I keep URS000080E32E_119072/1-33 (identical)."],
              ["4. Shorter seed sequences also occur inside the region.", "The region is assigned to the seed sequence identical to its whole length; a shorter one describes a shorter molecule and is not an alternative.", "8CCS chain CC (yeast 5.8S rRNA, 154 nt) equals AB011808.1/289-442 (154 nt); AJ229062.1/241-389 (149 nt) lies inside it. Assigned to AB011808.1/289-442."],
              ["5. The same sequence is present several times in the seed alignment (isolates, strains).", "Kept when all these seed sequences are aligned identically (same gapped row): the Rfam correspondences are then the same whichever is taken. If they are aligned differently, an explicit Rfam annotation or the chain's species must identify one; otherwise the region is excluded.", "Kept: 6Q9A chain 4 (E. coli tmRNA) is identical to 11 E. coli seed sequences, all aligned identically; 7ZJW chain F (human tRNA-Sec) to 5. Excluded: 5O9Z chain 4 (human U4 snRNA) is identical to URS0000200C70_9606/1-145 and URS0000E60BB1_9606/2-146, aligned one column apart."],
              ["6. The deposited chain is longer than the seed sequence.", "Only the identical region is compared; flanking residues are removed (Step 6). Flanks of a natural precursor are not mutations and do not exclude the structure; documented engineering does (Step 3).", "6AH3 chain T (yeast pre-tRNA-Phe, 80 nt): positions 5–77 are identical to K01553.1/1-73; the 5′ leader AGAA and 3′ trailer UUU are removed. No engineering is documented: retained."]
            ] },
          { title: "IUPAC codes (for RNA, U replaces T of the recommendations)",
            head: ["Code", "Bases matched", "Meaning"],
            rows: [["R", "A, G", "purine"], ["Y", "C, U", "pyrimidine"], ["S", "C, G", "strong (three hydrogen bonds)"], ["W", "A, U", "weak (two hydrogen bonds)"],
                   ["K", "G, U", "keto"], ["M", "A, C", "amino"], ["B", "C, G, U", "not A"], ["D", "A, G, U", "not C"], ["H", "A, C, U", "not G"], ["V", "A, C, G", "not U"],
                   ["N", "A, C, G, U", "any base"]] }
        ],
        refs: [{ text: "Cornish-Bowden A. (1985) Nomenclature for incompletely specified bases in nucleic acid sequences: recommendations 1984. Nucleic Acids Research 13(9):3021–3030. PMID 2582368.", doi: "10.1093/nar/13.9.3021" },
               { text: "Nomenclature Committee of the International Union of Biochemistry (NC-IUB) (1985) Nomenclature for incompletely specified bases in nucleic acid sequences. Recommendations 1984. European Journal of Biochemistry 150(1):1–5. PMID 2410266.", doi: "10.1111/j.1432-1033.1985.tb08977.x" }],
        why: "Each rule keeps a structure only when identity with a natural seed sequence is certain at every position (rules 1–3) and the Rfam alignment of the region is unambiguous (rules 4–5); ambiguity in the record is not treated as a difference in the molecule, and a residue without a base is never treated as a base.",
        ex: [{ text: "Regions assigned by rules 4 and 5, with the seed sequences they match.", file: "repo:outputs_realign/r2/candidate_review.tsv", q: "identical_rows", peek: { k: "table", q: "identical_rows", n: 4, cols: ["candidate_id", "seed_row_id", "screening_status", "equivalent_seed_rows", "exclusion"] } },
             { text: "Seed sequences containing IUPAC codes, with their positions.", file: "stages:derived/ambiguous_seed_rows.tsv", q: "", peek: { k: "table", n: 5, cols: ["family", "seed_row_id", "ambiguity_codes", "positions_in_row", "explicit_pdb_links"] } }] }
    ],
    checks: ["Family count equals the Rfam 15.1 release notes (4,227)"]
  },
  /* ------------------------------------------------------------------ STEP 2 */
  {
    id: "s2", group: "prep", num: "2", title: "Identification of Rfam sequences with 3D structures", tag: "filter 1",
    purpose: "Identify PDB RNA chains that contain an Rfam seed sequence with complete sequence identity.",
    summary: `Candidate chains are those annotated by Rfam for each family. A chain region is retained when it is identical to one seed sequence, can be assigned to that sequence unambiguously, is confirmed in the mmCIF entry and has deposited coordinates. Result: {{funnel_counts.with_3d.families}} families, {{funnel_counts.with_3d.sequences}} sequences and {{funnel_counts.with_3d.chains}} chains.`,
    scripts: [["repo:scripts/step2/s01_discover.py", ".venv/bin/python scripts/step2/s01_discover.py"], ["repo:scripts/realign/r2a_review_new.py", ".venv/bin/python scripts/realign/r2a_review_new.py"]],
    stats: [["Candidate chains", "{{funnel_counts.candidates.chains}}"], ["PDB entries", "{{funnel_counts.candidates.entries}}"], ["Chains with an exact match", "{{funnel_counts.with_3d.chains}}"], ["Families", "{{funnel_counts.with_3d.families}}"], ["Region without usable coordinates", "{{funnel_counts.excluded.structure_unusable}}"]],
    tasks: [
      { t: "Candidate chains from Rfam annotations",
        what: "Candidates are collected from three Rfam sources: explicit seed-sequence annotations (one chain each), the family-to-PDB mapping files Rfam.pdb.gz and pdb_full_region (one chain each), and PDB identifiers cited in the family description (all RNA chains of the entry).",
        why: "Explicit annotations exist for only 74 families; the mapping files record the structures that Rfam's covariance models detect in the PDB.",
        ex: [{ text: "Evidence records for 5S rRNA (RF00001), all from the mapping files.", file: "stages:discovery_evidence.tsv", q: "RF00001", peek: { k: "table", q: "RF00001", n: 4, cols: ["family", "source", "pdb_id", "chain_hint", "detail"] } }] },
      { t: "Sequence identity screening",
        what: "Each candidate chain is searched for every A/C/G/U seed sequence of its family; a hit requires 100% identity over the full seed sequence.",
        why: "Both alignment methods must be evaluated on identical sequences.",
        ex: [{ text: "1C2X chain C is mapped to 5S rRNA by Rfam but differs from every 5S seed sequence at one internal position.", file: "stages:candidate_chains.tsv", q: "1C2X", peek: { k: "table", q: "1C2X", n: 3, cols: ["family", "pdb_id", "auth_chain", "sources", "n_intervals", "screening"] } }] },
      { t: "Assignment to a single seed sequence",
        what: "A region is assigned to the seed sequence identical to its whole length; shorter seed sequences found inside it are not alternatives. When several seed sequences are identical to the region, it is kept if they are aligned identically in the seed alignment, or if an explicit annotation or the source organism identifies one of them; otherwise it is excluded. A letter-for-letter match takes precedence over an IUPAC match, which is used only if unique (rules of task 1.3).",
        why: "The Rfam correspondences are defined by a specific seed sequence.",
        ex: [{ text: "Regions that could not be assigned to a single seed sequence.", file: "repo:outputs_realign/r2/candidate_review.tsv", q: "seed_row_not_assignable", peek: { k: "table", q: "seed_row_not_assignable", n: 4, cols: ["candidate_id", "seed_row_id", "screening_status", "exclusion"] } }] },
      { t: "Verification in the mmCIF entry",
        what: "Every retained region is confirmed against the deposited polymer sequence of the mmCIF entry, which also provides residue numbering, chemical components and organism. Seed sequences with ambiguity codes are matched by the IUPAC rule of task 1.3. Sequence screening and confirmation use the deposited sequence, in which a modified nucleotide is represented by its parent base; regions containing a modified nucleotide are removed in Step 4, so no converted residue enters the comparison. A region without deposited coordinates, or whose residues cannot be written to a STAR3D input file, is excluded (structure unusable).",
        why: "The archive sequence file is used for screening; the coordinate file is authoritative.",
        ex: [{ text: "All 15 IUPAC matches, each superseded by a letter-for-letter match (task 1.3, rule 3): 6BG9 A/B (S) by AF042100.1/691-730; 1ESY, 1F6U, 2N1Q (Y) by 11 identically aligned HIV-1 seed sequences (rule 5); five PreQ1 structures (N) by URS000080E32E_119072/1-33 or a synthetic seed sequence.", file: "repo:outputs_realign/r2/review_new.tsv", q: "iupac", peek: { k: "table", q: "iupac", n: 15, cols: ["candidate_id", "seed_row_id", "seed_symbols", "mmcif_interval_confirmed"] } }] }
    ],
    checks: ["Every retained region confirmed in its mmCIF entry"]
  },
  /* ------------------------------------------------------------------ STEP 3 */
  {
    id: "s3", group: "prep", num: "3", title: "Selection of wild-type RNAs", tag: "filter 2",
    purpose: "Exclude engineered or synthetic RNAs so that every compared sequence is a natural Rfam family member.",
    summary: `Because each retained region is identical to an Rfam seed sequence, Rfam serves as the reference for natural sequence. Structures whose RNA entity is documented as engineered, mutated, chimeric or fused, regions matching a synthetic seed sequence, and regions containing a residue without a defined base (abasic site) are excluded. Result: {{funnel_counts.wild_type.families}} families, {{funnel_counts.wild_type.sequences}} sequences and {{funnel_counts.wild_type.chains}} chains.`,
    scripts: [["repo:scripts/realign/r2b_select.py", ".venv/bin/python scripts/realign/r2b_select.py"]],
    stats: [["Documented engineering", "{{funnel_counts.excluded.documented_engineering}}"], ["Synthetic seed sequence", "{{funnel_counts.excluded.seed_row_synthetic}}"], ["Abasic or unknown residue", "{{funnel_counts.excluded.unknown_or_abasic_residue}}"]],
    tasks: [
      { t: "Documented engineering",
        what: "The description, details and mutation fields of the RNA entity are inspected; terms such as engineered, mutant, chimera, fusion or linker, or a non-empty mutation field, exclude the structure.",
        why: "A seed sequence may itself be derived from a designed construct, so sequence identity alone does not establish a wild-type molecule.",
        ex: [{ text: "3V7E chain C (SAM-I riboswitch) is identical to its 126-nt seed sequence but is deposited as an aptamer with an engineered helix P3.", file: "repo:outputs_realign/r2/candidate_review.tsv", q: "3V7E", peek: { k: "table", q: "3V7E", n: 3, cols: ["candidate_id", "seed_row_id", "doc_description", "exclusion"] } }] },
      { t: "Synthetic seed sequences",
        what: "Seed sequences assigned to a synthetic-construct or other placeholder taxon (e.g. NCBI taxon 32630) are excluded.",
        why: "Such sequences are not natural family members.",
        ex: [{ text: "Regions excluded because the seed sequence is synthetic.", file: "repo:outputs_realign/r2/candidate_review.tsv", q: "seed_row_synthetic", peek: { k: "table", q: "seed_row_synthetic", n: 4, cols: ["candidate_id", "seed_row_id", "exclusion"] } }] },
      { t: "Abasic or unknown residues",
        what: "A region containing a residue of chemical component N (a nucleotide whose base is absent or unknown) is excluded. Such regions no longer reach this step: an N in a seed sequence stands for a base, so a residue without a base does not match it (task 1.3, rule 2). The PreQ1 riboswitch structures 6E1S–6E1W and 7E9E, in which positions 13–14 (13–15) were replaced by abasic sites (declared only in 6E1S as A13N, A14N), are therefore not matched to their seed sequences, which carry N there because they were taken from these constructs. The rule is kept as a safeguard.",
        why: "A natural RNA has a defined base at every position, so such a region is an engineered construct; the seed sequence, copied from the construct, does not establish the natural sequence.",
        ex: [{ text: "PreQ1 regions with abasic sites.", file: "repo:outputs_realign/r2/candidate_review.tsv", q: "RF00522__", peek: { k: "table", q: "RF00522__", n: 8, cols: ["candidate_id", "seed_row_id", "modified_residues", "exclusion", "all_exclusions"] } }] },
      { t: "Residues outside the compared region",
        what: "No genome-level verification is performed; only the region identical to the seed sequence is compared, and flanking residues are removed before alignment (Step 6).",
        why: "The study evaluates the Rfam alignment; any sequence present in an Rfam seed alignment is treated as a family member, as Rfam itself does." }
    ],
    checks: []
  },
  /* ------------------------------------------------------------------ STEP 4 */
  {
    id: "s4", group: "prep", num: "4", title: "Selection of complete, unmodified regions", tag: "filter 3",
    purpose: "Retain only regions whose residues are standard nucleotides with experimentally determined coordinates and whose source species is known.",
    summary: `Regions containing a chemically modified nucleotide or an unobserved residue are excluded; residues outside the region are not considered. The source organism must resolve to an NCBI species. Result: {{funnel_counts.usable.families}} families, {{funnel_counts.usable.sequences}} sequences and {{funnel_counts.usable.chains}} chains in {{funnel_counts.usable.entries}} PDB entries.`,
    scripts: [["repo:scripts/realign/r2b_select.py", ".venv/bin/python scripts/realign/r2b_select.py"]],
    stats: [["Modified nucleotide in region", "{{funnel_counts.excluded.modified_nucleotide_in_region}}"], ["Unobserved residue in region", "{{funnel_counts.excluded.unobserved_residue_in_region}}"], ["Species unknown", "{{funnel_counts.excluded.species_unknown}}"]],
    tasks: [
      { t: "Modified nucleotides",
        what: "Regions containing a non-standard nucleotide component (e.g. PSU, H2U, 5MC, 1MA) are excluded; modified residues are not mapped to their parent nucleotides.",
        why: "Modified nucleotides differ chemically from their parent bases, and MC-Annotate does not assign base pairs to them.",
        ex: [{ text: "1EHZ chain A (yeast tRNA-Phe) contains 14 modified nucleotides in the compared region.", file: "repo:outputs_realign/r2/candidate_review.tsv", q: "RF00005__1EHZ_A", peek: { k: "table", q: "RF00005__1EHZ_A", n: 1, cols: ["candidate_id", "modified_residues", "exclusion"] } }] },
      { t: "Unobserved residues",
        what: "Every residue of the region must have deposited coordinates (at least one atom); residues with incomplete atoms, such as a 5′-terminal residue without its phosphate, are retained.",
        why: "Residues without coordinates cannot be structurally aligned or annotated.",
        ex: [{ text: "3J9W chain BB (5S rRNA) lacks coordinates for U1, U2, G115 and C116.", file: "repo:outputs_realign/r2/candidate_review.tsv", q: "3J9W_BB", peek: { k: "table", q: "3J9W_BB", n: 1, cols: ["candidate_id", "unobserved_residues", "exclusion"] } }] },
      { t: "Species assignment",
        what: "The source organism recorded in the mmCIF entity is resolved to species rank with the NCBI taxonomy.",
        why: "Pairs are restricted to different species (Step 5).",
        ex: [{ text: "Retained regions with species and resolution.", file: "repo:outputs_realign/r2/eligible_intervals.tsv", q: "RF00001", peek: { k: "table", q: "RF00001", n: 4, cols: ["candidate_id", "species_name", "method", "resolution", "seqres_interval"] } }] }
    ],
    checks: []
  },
  /* ------------------------------------------------------------------ STEP 5 */
  {
    id: "s5", group: "prep", num: "5", title: "Pair formation", tag: "pairs",
    purpose: "Form the RNA pairs to be aligned, one structure pair per pair of distinct sequences.",
    summary: `Within each family, two distinct sequences form a pair when they are represented by structures from different species and different PDB entries. When the sequences have several structures, the combination of one structure per sequence with the best resolution is used. Result: {{pairs.n}} pairs in {{pairs.families}} families, involving {{pairs.chains}} chains.`,
    scripts: [["repo:scripts/realign/r2b_select.py", ".venv/bin/python scripts/realign/r2b_select.py"], ["repo:scripts/realign/r2d_funnel.py", ".venv/bin/python scripts/realign/r2d_funnel.py"]],
    stats: [["Pairs", "{{pairs.n}}"], ["Families", "{{pairs.families}}"], ["Chains", "{{pairs.chains}}"]],
    tasks: [
      { t: "Pairing criteria",
        what: "All pairs of distinct sequences within a family are considered (n(n−1)/2 for n sequences); a pair is formed when structures from different species and different PDB entries are available.",
        why: "Pairwise comparison across species reflects the evolutionary relationships represented in a seed alignment.",
        ex: [{ text: "Pairs involving the M. tuberculosis 5S rRNA (9J1M chain B).", file: "repo:outputs_realign/r2/pairs.tsv", q: "9J1M_B", peek: { k: "table", q: "9J1M_B", n: 4, cols: ["query_pdb_chain", "target_pdb_chain", "query_species", "target_species", "query_resolution", "target_resolution"] } }] },
      { t: "Representative structure",
        what: "Among the combinations of one structure per sequence that satisfy the pairing criteria, the one with the lowest (best) value of the worse of the two resolutions is used; ties are broken by the summed resolution, then by identifiers. A sequence can therefore be represented by different structures in different pairs; structures without a reported resolution (NMR) rank last.",
        why: "Higher-resolution structures provide more accurate coordinates and base-pair annotations." }
    ],
    checks: []
  },
  /* ------------------------------------------------------------------ STEP 6 */
  {
    id: "s6", group: "align", num: "6", title: "Structure preparation", tag: "STAR3D input",
    purpose: "Generate STAR3D input files restricted to the compared region of each chain.",
    summary: `For each chain, the first model and first alternate conformation are extracted and only the residues of the compared region are written, with coordinates and author numbering unchanged. All {{staging.chains}} input files were generated from the mmCIF entries in the from-scratch run of 2 Dec 2026; each is byte-identical to the file used in the earlier runs.`,
    scripts: [["repo:scripts/realign/r2c_stage.py", ".venv/bin/python scripts/realign/r2c_stage.py"]],
    stats: [["Chains", "{{staging.chains}}"], ["Generated", "{{staging.new}}"], ["Reused", "{{staging.reused}}"]],
    tasks: [
      { t: "Restriction to the compared region",
        what: "Residues outside the region identical to the seed sequence are removed; a residue conversion table links each written residue to its mmCIF identifiers.",
        why: "Rfam aligns only the seed-sequence residues; restricting the input ensures that both methods operate on the same nucleotides.",
        ex: [{ text: "Residue conversion table for 9J1M chain B (residues 2–114 of 115).", file: "repo:outputs_realign/r2/inputs_star3d/rf00001_9j1m_Bu_2_114.conversion.tsv", q: "", peek: { k: "table", n: 4 } }] },
      { t: "Sensitivity to region restriction",
        what: "STAR3D was run on complete chains and on restricted regions for all {{cropcheck.pairs}} affected pairs of the previous dataset.",
        how: ["Identical correspondences within the region for {{cropcheck.identical}} pairs ({{cropcheck.pct}}%); {{cropcheck.shared_pct}}% of all correspondences shared.", "Agreement with Rfam unchanged (82.9% in both conditions)."],
        why: "Removing flanking residues could, in principle, alter the secondary-structure input of STAR3D near the region boundaries.",
        ex: [{ text: "Per-pair comparison of restricted and complete-chain alignments.", file: "repo:reference_checks/cropcheck_20261201/cropcheck_results.tsv", q: "", peek: { k: "table", n: 4, cols: ["pair_id", "crop_n", "full_inside_n", "shared", "identical_inside"] } }] }
    ],
    checks: ["Every input file passes the STAR3D reader check (single chain, residue order, unique identifiers)"]
  },
  /* ------------------------------------------------------------------ STEP 7 */
  {
    id: "s7", group: "align", num: "7", title: "Pairwise structural alignment", tag: "STAR3D",
    purpose: "Obtain a 3D structure-based residue alignment for every RNA pair.",
    summary: `Each pair is aligned once with STAR3D v1.2 with its default parameters. Alignments were obtained for {{step3.aligned}} pairs ({{step3.families}} families); for {{step3.no_alignment}} pairs STAR3D reported no similar stacks. A supplementary analysis with a minimum stack size of 2 (task 7.2) is reported separately; all results on this site use the defaults.`,
    scripts: [["repo:scripts/realign/r3_jobs.py", ".venv/bin/python scripts/realign/r3_jobs.py <run_name>"], ["repo:outputs_realign/r3/returned/star3d_runner.py", "python3 star3d_runner.py <STAR3D_source> <workers>"], ["repo:outputs_realign/min_stack_2/recompute.py", ".venv/bin/python outputs_realign/min_stack_2/recompute.py   # supplementary, stack size 2"]],
    stats: [["Aligned pairs", "{{step3.aligned}}"], ["No alignment", "{{step3.no_alignment}}"], ["Parameters", "STAR3D defaults"]],
    tasks: [
      { t: "STAR3D alignment",
        what: "STAR3D is invoked with the two structures, an output file and the option to write the superposed structures; all parameters are defaults (minimum stack size 3, RMSD cutoff 4.0 Å, gap opening −5, gap extension −2, match score 3, mismatch score 0). Each run returns a residue mapping and the superposed structures. The job list is built from the selected pairs by r3_jobs.py; each preprocessing and alignment runs in a fresh STAR3D home.",
        why: "The published defaults are used so that the comparison reflects STAR3D as distributed.",
        ex: [{ text: "STAR3D alignment of 9J1M chain B and 9N5T chain B.", file: "repo:outputs_realign/r3/aln/RF00001__rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t_Bu_3_116.aln", q: "", peek: { k: "lines", n: 24 } }] },
      { t: "Supplementary analysis: minimum stack size 2",
        what: "STAR3D builds its alignment from stacks: runs of consecutive base pairs (cis Watson–Crick edge pairs from MC-Annotate, pseudoknots removed) of at least the minimum stack size (default 3). At the professor's request all selected pairs were also aligned with a minimum stack size of 2 (option -s 2, otherwise default) and analysed with the same scripts. These results are supplementary; the main results use the defaults.",
        how: ["Default: {{step3.aligned}} pairs aligned, disagreement {{metrics.all.disagreement_pct}}% ({{metrics.star3d_coverage_ge_0_9.disagreement_pct}}% where STAR3D coverage ≥ 90%). Stack size 2: {{s2.aligned}} pairs, {{s2.disagreement}}% ({{s2.disagreement_cov}}%).",
              "SAM-I riboswitch: disagreement {{s2.samI_d}}% with the default (STAR3D coverage {{s2.samI_cov_d}}) and {{s2.samI}}% with 2 (coverage {{s2.samI_cov}}). tRNA: {{s2.trna_d}}% and {{s2.trna}}%; tRNA-Sec: {{s2.sec_d}}% and {{s2.sec}}%.",
              "Example: 8Z1G chain T (cryo-EM, 3.7 Å) has only one helix of at least 3 consecutive base pairs, its acceptor stem; with 3, STAR3D places that helix on 9GXX chain Y three base pairs out of register (25 residues, none as in Rfam); with 2 it aligns 64 residues, 37 as in Rfam."],
        why: "Stacks of 2 base pairs give STAR3D anchors in structures whose helices are short or interrupted in the deposited model; STAR3D is deterministic, and a fresh run reproduced the original alignments exactly.",
        ex: [{ text: "Default and stack size 2 compared over all pairs and by family (current pairs).", file: "repo:outputs_realign/min_stack_2/comparison_with_default.txt", q: "", peek: { k: "lines", n: 34 } }] }
    ],
    checks: ["Every alignment parsed; residue mapping one-to-one; declared count equals mapped residues"]
  },
  /* ------------------------------------------------------------------ STEP 8 */
  {
    id: "s8", group: "analysis", num: "8", title: "Comparison of Rfam and STAR3D alignments", tag: "analysis",
    purpose: "Quantify where the Rfam and STAR3D alignments disagree and assess each disagreement by base-pair conservation and 3D proximity.",
    defs: {
      items: [["Consistent", "a residue correspondence made by both methods (present in the Rfam and in the STAR3D alignment)."],
              ["Differing", "a residue correspondence made by only one method. It includes all four kinds: (1) it shares its residue in A with a different correspondence of the other alignment; (2) it shares its residue in B; (3) it shares both; (4) it shares no residue, because the other method leaves both residues unaligned (“no matching is also different from matching”)."]],
      formula: "Disagreement = differing / (consistent + differing)",
      note: "All aligned pairs: {{metrics.all.differing}} / ({{metrics.all.consistent}} + {{metrics.all.differing}}) = {{metrics.all.disagreement_pct}}%. Differing = {{metrics.all.differing_shared_residue}} sharing a residue + {{metrics.all.differing_no_shared_residue}} sharing none. The same value equals 1 − Jaccard similarity of the two alignments."
    },
    summary: `Both alignments are expressed as residue correspondences (matchings), counted symmetrically in the two RNAs and the two methods. Each correspondence is either consistent (made by both methods) or differing (made by only one method). Over all aligned pairs the disagreement is {{metrics.all.disagreement_pct}}%. The rate measures how far the two alignments differ, not how often Rfam is wrong; disagreements are therefore assessed by base-pair conservation (FR3D and MC-Annotate) and by C1′–C1′ distance after superposition.`,
    scripts: [["repo:scripts/realign/r5_fr3d.py", ".venv/bin/python scripts/realign/r5_fr3d.py"], ["repo:scripts/realign/r4_analysis.py", ".venv/bin/python scripts/realign/r4_analysis.py"], ["repo:scripts/realign/r4b_metrics.py", ".venv/bin/python scripts/realign/r4b_metrics.py"], ["repo:scripts/realign/r4c_evaluation.py", ".venv/bin/python scripts/realign/r4c_evaluation.py   # systematic evaluation of the discrepancies"], ["repo:scripts/realign/r4d_evaluation_check.py", ".venv/bin/python scripts/realign/r4d_evaluation_check.py   # independent recomputation (gemmi, scipy)"], ["repo:scripts/realign/r6_figures.py", ".venv/bin/python scripts/realign/r6_figures.py && .venv/bin/python scripts/realign/r6d_methods_figure_a4.py"], ["repo:scripts/realign/r6e_evaluation_figure.py", ".venv/bin/python scripts/realign/r6e_evaluation_figure.py"]],
    stats: [["Consistent correspondences", "{{step4.consistent}}"], ["Differing correspondences", "{{step4.differing}}"], ["Disagreement", "{{metrics.all.disagreement_pct}}%"], ["Pairs without alignment", "{{metrics.pairs_without_alignment}}"], ["Refinement candidates", "{{metrics.geometry.refinement_candidates}}"]],
    tasks: [
      { t: "Consistent and differing correspondences",
        what: "A residue correspondence (matching) pairs one residue of RNA A with one residue of RNA B: for Rfam, residues in the same seed-alignment column; for STAR3D, one line of its residue mapping. A correspondence present in both alignments is consistent. A correspondence present in only one alignment is differing; failing to align a residue that the other method aligns is itself a difference between the alignments. Differing correspondences are classified by whether they share the residue in A, the residue in B, both, or neither with a correspondence of the other alignment.",
        how: ["Disagreement = differing / (consistent + differing) = {{metrics.all.differing}} / ({{metrics.all.consistent}} + {{metrics.all.differing}}) = {{metrics.all.disagreement_pct}}% overall; {{metrics.star3d_coverage_ge_0_9.disagreement_pct}}% in the {{metrics.star3d_coverage_ge_0_9.pairs}} pairs in which STAR3D reproduces at least 90% of the Rfam correspondences.",
              "Differing, by kind: shared residue in A ({{metrics.categories.conflict_A}}), in B ({{metrics.categories.conflict_B}}), in both ({{metrics.categories.conflict_AB}}; typical of a register shift), or no shared residue ({{metrics.categories.unmatched_other}}; residues aligned by one method only).",
              "Pairs for which STAR3D returns no alignment ({{metrics.pairs_without_alignment}}, all involving 9HM0 chain t, whose deposited model has no stack) are not counted as disagreement and are reported separately: without an alignment there is nothing to compare.",
              "The rate is symmetric and independent of which RNA is the reference. One shifted residue contributes about two differing correspondences, so the rate is not a percentage of nucleotides."],
        why: "Two alignments are compared as two sets of correspondences; a correspondence made by one method and not by the other, including one the other method omits, is a difference between them.",
        figs: [["repo:outputs_realign/r6/figures/fig11_method_comparison.png", "How the two alignments are compared (schematic example). (a) Rfam: residues in the same seed-alignment column correspond. (b) Both alignments as correspondences: grey, made by both methods (consistent); orange dashed, Rfam only; blue, STAR3D only (differing); purple residues are matched differently. (c) Disagreement = differing / (consistent + differing): here 4 / (8 + 4) = 33%. A residue matched differently gives two differing correspondences, one per method."]],
        ex: [{ text: "The 17 differing correspondences of the 9J1M B–9N5T B pair: a one-position register shift in helix V.", file: "repo:outputs_realign/r4/inconsistent_matchings.tsv.gz", q: "rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t", peek: { k: "table", q: "rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t", n: 6, cols: ["method_only", "a", "b", "category"] } }] },
      { t: "Base pairs at consistent correspondences",
        what: "Base pairs annotated in either RNA (FR3D and MC-Annotate, Leontis–Westhof classes) whose two residues are matched identically by both methods are transferred to the other RNA. A pair is conserved when the matched residues form a pair of the same class, and substituted when it is conserved with a different base combination (e.g. G–C to A–U). Canonical pairs are cis Watson–Crick A–U, G–C and G–U; all other classes are noncanonical.",
        how: ["FR3D: {{bp.fr3d_canonical.cons_kept}}% of {{bp.fr3d_canonical.cons_n}} canonical pairs conserved, {{bp.fr3d_canonical.subst}}% of these with substituted bases; {{bp.fr3d_noncanonical.cons_kept}}% of {{bp.fr3d_noncanonical.cons_n}} noncanonical pairs conserved, {{bp.fr3d_noncanonical.subst}}% substituted.",
              "MC-Annotate: {{bp.mcannotate_canonical.cons_kept}}% and {{bp.mcannotate_noncanonical.cons_kept}}% conserved; {{bp.mcannotate_canonical.subst}}% and {{bp.mcannotate_noncanonical.subst}}% substituted."],
        why: "Where both methods agree, conservation of the interaction and substitution of its bases describe how base pairs vary between species.",
        ex: [{ text: "Base pairs at consistent correspondences, with the bases in each RNA.", file: "repo:outputs_realign/r4/base_pairs.tsv.gz", q: "rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t", peek: { k: "table", q: "rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t", where: "residues_differing:0", n: 5, cols: ["annotator", "side", "i", "j", "cls", "letters", "rfam_target_letters", "rfam_same_class"] } }] },
      { t: "Base pairs at disagreements",
        what: "Base pairs with one or both residues matched differently are evaluated under each alignment and counted as kept with the same class by Rfam only, by STAR3D only, by both or by neither. As for differing correspondences, a residue aligned by one method only counts as matched differently, and a pair is not kept by a method that leaves one of its residues unaligned; base pairs with a residue aligned by neither method ({{bp.fr3d.excluded}} for FR3D) are left out.",
        how: ["Canonical (FR3D, n = {{bp.fr3d_canonical.n}}): kept by Rfam {{bp.fr3d_canonical.rfam}}%, by STAR3D {{bp.fr3d_canonical.star3d}}% (Rfam only {{bp.fr3d_canonical.rfam_only}}, STAR3D only {{bp.fr3d_canonical.star3d_only}}); MC-Annotate {{bp.mcannotate_canonical.rfam}}% vs {{bp.mcannotate_canonical.star3d}}%.",
              "Noncanonical (FR3D, n = {{bp.fr3d_noncanonical.n}}): kept by Rfam {{bp.fr3d_noncanonical.rfam}}%, by STAR3D {{bp.fr3d_noncanonical.star3d}}% (Rfam only {{bp.fr3d_noncanonical.rfam_only}}, STAR3D only {{bp.fr3d_noncanonical.star3d_only}}); MC-Annotate {{bp.mcannotate_noncanonical.rfam}}% vs {{bp.mcannotate_noncanonical.star3d}}%.",
              "Rate A, noncanonical share of base pairs at a disagreement: {{bp.fr3d.rate_a}}% (FR3D), {{bp.mcannotate.rate_a}}% (MC-Annotate).",
              "Rate B, share of each type at a disagreement: canonical {{bp.fr3d_canonical.rate_b}}%, noncanonical {{bp.fr3d_noncanonical.rate_b}}% (FR3D); {{bp.mcannotate_canonical.rate_b}}% and {{bp.mcannotate_noncanonical.rate_b}}% (MC-Annotate)."],
        why: "Where the alignments differ, the alignment that conserves base pairs places residues at structurally equivalent positions; base-pair conservation is evidence independent of the two alignments.",
        ex: [{ text: "Base pairs at the disagreements of the 9J1M B–9N5T B pair.", file: "repo:outputs_realign/r4/base_pairs.tsv.gz", q: "rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t", peek: { k: "table", q: "rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t", where: "residues_differing:1|2", n: 9, cols: ["annotator", "side", "i", "j", "cls", "letters", "residues_differing", "rfam_same_class", "star3d_same_class"] } }] },
      { t: "Geometric assessment",
        what: "For every residue that both methods align but to different partners, the C1′–C1′ distance to each partner is computed after superposition, without distance or length cutoffs, in the STAR3D superposition and in a superposition fitted to the consistent correspondences only. The next task combines these distances with base-pair conservation into one verdict per discrepancy, including residues aligned by one method only.",
        how: ["STAR3D superposition: STAR3D partner closer for {{step4.geo_star3d}} residues, Rfam partner for {{step4.geo_rfam}}.",
              "Superposition on consistent correspondences: {{step4.geoc_star3d}} and {{step4.geoc_rfam}}, respectively.",
              "Residues whose STAR3D partner is closer in both superpositions ({{metrics.geometry.refinement_candidates}} residues in {{metrics.geometry.refinement_pairs}} pairs) are reported as candidate refinements of the Rfam alignment."],
        why: "Proximity in a common frame identifies the structurally equivalent residue independently of base-pair annotation.",
        ex: [{ text: "C1′–C1′ distances for the 9J1M B–9N5T B pair.", file: "repo:outputs_realign/r4/geometry.tsv.gz", q: "rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t", peek: { k: "table", q: "rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t", n: 6, cols: ["side", "residue", "rfam_partner", "star3d_partner", "c1_dist_rfam", "c1_dist_star3d", "closer"] } }] },
      { t: "Systematic evaluation of the discrepancies",
        what: "Every discrepancy is evaluated by two complementary criteria: the spatial proximity of the aligned nucleotides and the conservation of their base-pairing interactions. Of the {{eval.residues}} residues of RNA A or RNA B whose two alignments differ, the {{eval.different}} residues matched to different partners are judged: both criteria then compare two real partners. Each criterion gives a verdict (Rfam, STAR3D, or no decision), and the two are combined. The {{eval.rfam_only}} residues aligned by Rfam only and {{eval.star3d_only}} aligned by STAR3D only have no alternative partner; they are described (median distance of the single partner {{eval.one_rfam_med}} Å and {{eval.one_star3d_med}} Å) but not judged.",
        how: ["Spatial proximity. For residue a with Rfam partner b and STAR3D partner c, the C1′–C1′ distances a–b and a–c are compared; the closer partner is supported, without a margin (no chosen threshold). As a sensitivity analysis, margins below which a comparison counts as undecided were tested: STAR3D wins {{eval.margins.m0}}% of decided residues without a margin, {{eval.margins.m05}}% with 0.5 Å, {{eval.margins.m1}}% with 1.0 Å and {{eval.margins.m2}}% with 2.0 Å. A residue aligned by one method only has no second partner to compare with and is not judged.",
              "Superposition. STAR3D's superposition is fitted on STAR3D's own correspondences and therefore favours STAR3D's partners. Distances are measured instead in a superposition fitted only on the correspondences both methods share: a local fit on the shared correspondences within ±10 residues where at least 5 exist ({{eval.frames.local}} residues), otherwise a global fit on all shared correspondences ({{eval.frames.consensus}}); with fewer than 3 shared correspondences no unbiased superposition exists and the residue is not assessed ({{eval.frames.none}}, e.g. all SAM-I pairs).",
              "Base-pair conservation. Every base pair the residue forms (FR3D; MC-Annotate as a second annotator) is carried to the other RNA by each alignment and counted as kept when the matched residues form a base pair of the same Leontis–Westhof class. The alignment that keeps more of the residue's base pairs is supported; equal counts, a residue without base pairs, or base pairs kept by neither alignment give no decision.",
              "Verdict. Both criteria favour the same method (strongest evidence), one decides and the other does not, the two conflict, or neither decides."],
        tables: [{ title: "Verdicts (default parameters; residues of both RNAs with two different partners)", head: ["Verdict", "Residues"],
                   rows: [["both criteria favour STAR3D", "{{eval.both_star3d}}"], ["proximity only favours STAR3D", "{{eval.geo_star3d}}"], ["base pairs only favour STAR3D", "{{eval.bp_star3d}}"], ["the criteria conflict", "{{eval.conflict}}"], ["neither criterion decides", "{{eval.undecided}}"], ["base pairs only favour Rfam", "{{eval.bp_rfam}}"], ["proximity only favours Rfam", "{{eval.geo_rfam}}"], ["both criteria favour Rfam", "{{eval.both_rfam}}"]] },
                 { title: "Choice of superposition and residue representative: share of decided proximity verdicts won by STAR3D (residues with different partners; closer partner, no margin)", head: ["Superposition", "C1′", "Base centroid", "Backbone centroid (STAR3D's fit atoms)"],
                   rows: [["STAR3D's own (fitted on STAR3D's correspondences)", "{{eval.share.star3d.c1}}%", "{{eval.share.star3d.base}}%", "{{eval.share.star3d.backbone}}%"], ["global fit on shared correspondences", "{{eval.share.consensus.c1}}%", "{{eval.share.consensus.base}}%", "{{eval.share.consensus.backbone}}%"], ["local fit on shared correspondences (±10)", "{{eval.share.local.c1}}%", "{{eval.share.local.base}}%", "{{eval.share.local.backbone}}%"], ["recommended: local, else global", "{{eval.share.unbiased.c1}}%", "{{eval.share.unbiased.base}}%", "{{eval.share.unbiased.backbone}}%"]],
                   note: "50% would mean no preference. STAR3D's own superposition and its own fit atoms give STAR3D the largest share; the base centroid, which no superposition uses, gives the smallest." }],
        why: "Proximity identifies the structurally equivalent residue without any annotation; base-pair conservation tests whether the match preserves the interactions that define the RNA's structure. Using both, in a superposition that favours neither alignment, separates well-supported corrections from disagreements that the structures do not resolve. The checks: STAR3D's own superposition gives STAR3D {{eval.share.star3d.c1}}% of the decided proximity verdicts, the unbiased superposition {{eval.share.unbiased.c1}}%; C1′ and base-centroid verdicts agree for {{eval.base_agree}}% of residues; FR3D and MC-Annotate agree for {{eval.ann_agree}} of the {{eval.ann_n}} residues both decide; proximity and base pairs agree for {{eval.concord_agree}} of {{eval.concord_n}} residues where both decide ({{eval.concord_pct}}%).",
        figs: [["repo:outputs_realign/r6/figures/fig12_method_proximity.png", "Criterion 1, spatial proximity (schematic example). (a) The two structures are superposed on the correspondences both methods share (grey), so the frame favours neither method. (b) The C1′–C1′ distance from residue A8 to its Rfam partner (B8, 6.8 Å) and to its STAR3D partner (B9, 0.6 Å). (c) The closer partner is supported; a residue aligned by one method only has no alternative partner and is described, not judged."],
               ["repo:outputs_realign/r6/figures/fig13_method_basepairs.png", "Criterion 2, base-pair conservation (schematic example). Arcs: base pairs annotated in each RNA (FR3D). Each base pair of RNA A is carried to RNA B by each alignment and kept when the two matched residues of B also form a base pair of the same Leontis–Westhof class. (a) The Rfam alignment carries A2–A9 and A3–A8 to B2–B9 and B3–B8, which are not base pairs: 0 of 2 kept. (b) The STAR3D alignment carries them to B2–B10 and B3–B9, which are: 2 of 2 kept. (c) The alignment that keeps more of a residue's base pairs is supported."]],
        fig: ["repo:outputs_realign/r6/figures/fig10_evaluation.png", "Systematic evaluation. (a) Spatial proximity: A84 of 9J1M B is 0.4 Å from its STAR3D partner and 8.8 Å from its Rfam partner. (b) Base-pair conservation: the C83–G88 base pair is kept by the STAR3D alignment, not by the Rfam alignment. (c) Proximity verdicts depend on the superposition: STAR3D's own superposition favours STAR3D. (d) Verdicts of the residues with two different partners. (e) Agreement of the two criteria."],
        ex: [{ text: "9J1M B–9N5T B, helix V: A83 both criteria favour STAR3D (5.5 vs 0.1 Å; base pair C83–G88 kept only by STAR3D); A84 proximity favours STAR3D (8.8 vs 0.4 Å; no base pair); A85 proximity favours Rfam (3.8 vs 4.2 Å); A86 proximity favours Rfam (3.0 vs 4.2 Å); A91, aligned by STAR3D only, is not judged.", file: "repo:outputs_realign/r4/evaluation_residues.tsv.gz", q: "rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t", peek: { k: "table", q: "rf00001_9j1m_Bu_2_114__vs__rf00001_9n5t", where: "side:A", n: 6, cols: ["residue", "outcome", "rfam_partner", "star3d_partner", "unbiased_frame", "d_rfam_c1_unbiased", "d_star3d_c1_unbiased", "bp_n_fr3d", "bp_rfam_fr3d", "bp_star3d_fr3d"] } }] }
    ],
    checks: ["Rfam matchings identical to the independently constructed reference for all 82 pairs compared", "Base-pair statistics use the same basis as the disagreement rate"]
  }
  ],
  glossary: [
    ["Seed alignment", "Curated multiple sequence alignment from which Rfam builds the covariance model of a family."],
    ["Seed sequence (seed row)", "One sequence of a seed alignment, identified as <accession>/<start>-<end>."],
    ["IUPAC ambiguity code", "Symbol for an incompletely specified base (N, R, Y, …)."],
    ["Compared region", "Segment of a PDB chain identical to one seed sequence; identifier <family>__<PDB>_<chain>__<start>-<end>."],
    ["Wild type", "Compared region identical to an Rfam seed sequence, RNA not documented as engineered, seed sequence not synthetic."],
    ["Modified nucleotide", "Non-standard nucleotide component (e.g. pseudouridine)."],
    ["Unobserved residue", "Residue of the deposited sequence without coordinates."],
    ["Pair", "Two compared regions of one family with distinct sequences, from different species and PDB entries."],
    ["Matching", "Correspondence between one residue of RNA A and one residue of RNA B in an alignment."],
    ["Consistent correspondence", "Residue correspondence (matching) present in both alignments."],
    ["Differing correspondence", "Residue correspondence made by only one method: it shares its residue in A, in B, both, or no residue with a correspondence of the other alignment."],
    ["No shared residue", "Differing correspondence whose two residues are not aligned at all by the other method."],
    ["Disagreement", "Differing / (consistent + differing) correspondences; equal to 1 − Jaccard similarity of the two alignments."],
    ["Substitution", "Base pair conserved with the same class but a different base combination in the other RNA (e.g. G–C to A–U)."],
    ["Leontis–Westhof class", "Base-pair geometry defined by the interacting edges and glycosidic orientation (e.g. cWW, tHS)."],
    ["Canonical / noncanonical", "cis Watson–Crick A–U, G–C, G–U / all other base-pair classes."],
    ["Conserved base pair", "Base pair whose corresponding residues in the other structure form a pair of the same class."],
    ["C1′–C1′ distance", "Distance between the C1′ atoms of two residues after superposition."]
  ]
};
