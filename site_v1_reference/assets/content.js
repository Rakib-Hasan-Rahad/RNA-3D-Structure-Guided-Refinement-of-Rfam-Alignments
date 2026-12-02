/* Narrative of the RfamAlign3D workflow. Numbers written as {{path}} are filled in from data/facts.json, which
   build_site.py computes from the project files. File references "repo:<path>" point into the RfamAlign3D
   repository; "stages:<file>" are intermediate Step 2 files kept in data/step2_stages/. */
window.SITE = {
  title: "RfamAlign3D methodology",
  subtitle: "RNA 3D Structure-Guided Refinement of Rfam Alignments: every step from the raw Rfam release to the analysis-ready tables",
  groups: [
    { id: "prep", title: "Data preparation: raw data to STAR3D alignments" },
    { id: "analysis", title: "From alignments to analysis-ready tables and evidence" }
  ],
  steps: [
  /* ------------------------------------------------------------------ STEP 0 */
  {
    id: "s0", group: "prep", num: "0", title: "Pinned sources and environment", tag: "raw inputs",
    summary: `Before any data step, every external input is fixed by URL and sha256 in <code>config.yaml</code>, downloaded once into <code>inputs/</code>, and the software environment (Python packages, Docker image with STAR3D, FR3D) is checked. Nothing later in the pipeline downloads a different version.`,
    scripts: [
      ["repo:setup.sh", "bash setup.sh   # venv, Docker image, pinned downloads, environment check"],
      ["repo:scripts/fetch_sources.py", ".venv/bin/python scripts/fetch_sources.py"],
      ["repo:scripts/check_env.py", ".venv/bin/python scripts/check_env.py"]
    ],
    inputs: [
      ["repo:config.yaml", "Pinned URLs and sha256 of Rfam 15.1 seed, Rfam family→PDB mapping, Rfam README, STAR3D v1.2; analysis policy (reference, dataset, STAR3D, FR3D)"],
      ["repo:env/Dockerfile.star3d", "Ubuntu 22.04 + OpenJDK 8 (linux/amd64) image that runs the original STAR3D v1.2"],
      ["repo:requirements.txt", "Pinned Python packages (gemmi, numpy, pandas, scipy, openpyxl, fr3d-python at commit 288f98c, …)"]
    ],
    outputs: [
      ["repo:inputs/rfam/15.1", "Rfam.seed.gz (all 4,227 seed alignments), Rfam.pdb.gz, README, database_files/pdb_full_region"],
      ["repo:inputs/pdb", "pdb_seqres.txt.gz: deposited polymer sequence of every PDB chain (screening only)"],
      ["repo:inputs/ncbi_taxonomy", "NCBI taxdump snapshot (species resolution, merged/deleted IDs)"],
      ["repo:inputs/software", "STAR3D_v1.2.tar.gz from the authors' site (sha256 c9da4405…, not redistributed)"],
      ["repo:logs/sources_manifest.tsv", "Every file obtained: URL, local path, how, bytes, sha256, UTC time"],
      ["repo:logs/environment.md", "Environment check: every package, input checksum, Docker, STAR3D smoke test"]
    ],
    stats: [["Rfam release", "15.1"], ["Rfam.seed.gz sha256", "41f014f4…"], ["STAR3D", "v1.2 (default parameters)"], ["FR3D", "commit 288f98c"]],
    tasks: [
      { t: "Pin every source by sha256",
        what: "config.yaml lists each external file with its URL, local path and sha256. fetch_sources.py keeps a file that is already correct, copies an identical mirror copy, or downloads to a temporary file, verifies it and only then moves it into place.",
        how: ["A checksum mismatch is a hard error.", "An existing file in inputs/ is never overwritten.", "Each outcome is appended to logs/sources_manifest.tsv."],
        why: "Rfam, the PDB and NCBI change over time (new releases, revised entries, new genome records). A result is reproducible only if the exact bytes that went in are known. Pinning Rfam 15.1 also fixes which seed alignment is being judged.",
        ex: [{ text: "The Rfam seed archive used everywhere is 5,928,432 bytes with sha256 41f014f4ab56…; the manifest records where it came from and when.", file: "repo:logs/sources_manifest.tsv", q: "rfam_seed" }] },
      { t: "Use only the Rfam seed alignment as the reference",
        what: "The reference is Rfam.seed.gz of release 15.1. Rfam.3d.seed, full-family alignments, cmalign-added rows and other releases are explicitly forbidden in config.yaml.",
        why: "Seed alignments are the curated alignments Rfam builds its covariance models from; full alignments and cmalign output are model predictions. Judging curation requires the curated object itself.",
        ex: [{ text: "config.yaml → reference.forbidden lists Rfam.3d.seed.gz, cmalign-added rows, full-family alignments and other releases.", file: "repo:config.yaml", q: "forbidden" }] },
      { t: "Run the original STAR3D in a fixed container",
        what: "STAR3D v1.2 is a Java program that bundles Linux x86-64 binaries (MC-Annotate, RemovePseudoknots). It runs either natively on Linux x86-64 or in the star3d-runtime:1 Docker image (Ubuntu 22.04 + OpenJDK 8, linux/amd64).",
        why: "The study evaluates the published STAR3D, not a re-implementation, so its own binaries must run unchanged. A container gives the same Java and libraries on any machine, which was later confirmed by reproducing a native run byte-for-byte (Step 3).",
        ex: [{ text: "The environment check runs a STAR3D smoke test in the container: Java starts, STAR3D.jar prints its usage, and the bundled MC-Annotate and RemovePseudoknots execute.", file: "repo:logs/environment.md", q: "" }] },
      { t: "Fix every analysis rule before looking at data",
        what: "config.yaml (written 2026-11-13, before any data step) fixes sequence normalisation (uppercase, T→U), natural sequences only, first model / first altloc / author numbering, STAR3D defaults with one forward run per pair, and FR3D as the annotator.",
        why: "Rules chosen after seeing results can be tuned (consciously or not) towards an answer. Every later change is appended with a date and reason (docs/DECISIONS.md, step2_policy.yaml revisions R1–R8).",
        ex: [{ text: "Every later change is dated and justified in the decisions log.", file: "repo:docs/DECISIONS.md", q: "" }] }
    ],
    checks: ["Every pinned file matches its sha256 (environment.md: PASS)", "Docker daemon, image star3d-runtime:1 and Java present", "STAR3D.jar, MC-Annotate and RemovePseudoknots execute in the container"]
  },
  /* ------------------------------------------------------------------ STEP 1 */
  {
    id: "s1", group: "prep", num: "1", title: "Inventory of the Rfam 15.1 seed alignments", tag: "parse",
    summary: `Every seed alignment of Rfam 15.1 is parsed and stored losslessly: each family, each seed row (gapped and ungapped), all column tracks (SS_cons, RF, …) and every explicit link from a seed row to a PDB chain. This step records what Rfam says; it excludes nothing.`,
    scripts: [
      ["repo:scripts/step1_inventory.py", ".venv/bin/python scripts/step1_inventory.py      # ~14 s; exit 0 only if all gates pass"],
      ["repo:scripts/step1_rf00522_check.py", ".venv/bin/python scripts/step1_rf00522_check.py  # independent re-count of one family"]
    ],
    inputs: [["repo:inputs/rfam/15.1/Rfam.seed.gz", "Rfam 15.1 seed alignments (Stockholm), 4,227 families"], ["repo:inputs/rfam/15.1/README", "Release README (official family count, used as a check)"]],
    outputs: [
      ["repo:outputs/01_inventory/families.tsv", "One row per family: width, seed rows, distinct sequences, linked rows/entries/chains, leads"],
      ["repo:outputs/01_inventory/seed_rows.jsonl.gz", "One JSON line per seed row: ID, source range/strand, gapped + ungapped sequence, sha256, flags, all #=GR tracks"],
      ["repo:outputs/01_inventory/family_tracks.jsonl.gz", "One JSON line per family: alignment width, all #=GC tracks (SS_cons, RF, …), all #=GF fields"],
      ["repo:outputs/01_inventory/row_pdb_links.tsv", "Every explicit seed-row → PDB-chain link (#=GR <row> <PDB>_<chain>_SS)"],
      ["repo:outputs/01_inventory/pdb_leads.tsv", "PDB mentions that are not explicit links (kept as leads, never converted)"],
      ["repo:outputs/01_inventory/feature_census.tsv", "Which Stockholm markup tags occur in the release"],
      ["repo:outputs/01_inventory/anomalies.tsv", "Parser notes (one Latin-1 line in a #=GF RA field)"],
      ["repo:outputs/01_inventory/validation.json", "All integrity checks and release-wide counts"],
      ["repo:outputs/01_inventory/rfam15.1_step1_inventory.xlsx", "Browsing workbook (About, Families, Row_PDB_links, PDB_leads)"],
      ["repo:outputs/01_inventory/RF00522_raw_record.sto", "Raw RF00522 record for the independent check"],
      ["repo:outputs/01_inventory/rf00522_independent_check.json", "Result of the independent RF00522 check"],
      ["repo:outputs/01_inventory/README.md", "Step 1 rules and results"]
    ],
    stats: [["Families parsed", "{{step1.families}}"], ["Seed rows", "{{step1.seed_rows}}"], ["Explicit row→chain links", "{{step1.links}}"], ["Families with ≥1 link", "{{step1.families_with_link}}"], ["Unresolved PDB leads", "{{step1.leads}}"]],
    tasks: [
      { t: "Parse every family and keep every row",
        what: "Each Stockholm record is split into its #=GF (family), #=GS, #=GR (per-row) and #=GC (per-column) lines and sequence rows. Every seed row is stored with its gapped sequence, its ungapped sequence (only '-' and '.' removed) and the sha256 of the upper-cased ungapped sequence.",
        how: ["Family count is checked against the release README (4,227 = 4,227).", "Every row must have the family's alignment width; every family must have RF and SS_cons lines.", "Rows with T, lowercase or non-ACGU symbols are flagged, not changed."],
        why: "Later steps must reproduce Rfam's alignment column by column. Losing a row, a column track or a symbol would silently change the reference. The sequence hash lets later steps find identical sequences across rows and families without string comparisons.",
        ex: [
          { text: "{{ambig.rows}} of the {{step1.seed_rows}} seed rows ({{ambig.families}} families) contain IUPAC ambiguity codes instead of a known base ({{ambig.letters}}). <b>Nothing is deleted.</b> Step 1's output still holds all {{step1.seed_rows}} rows; these rows are only flagged (field <code>non_ACGU_symbols</code>). There is no separate {{ambig.matchable_rows}}-row file: Step 2.1 reads the same file and simply skips the flagged rows when it looks for exact matches (task 2.1.3). The table below lists every flagged row with its line number in the raw Rfam.seed file.", file: "stages:derived/ambiguous_seed_rows.tsv", q: "", peek: { k: "table", n: 6, cols: ["family", "seed_row_id", "rfam_seed_line", "ambiguity_codes", "positions_in_row", "explicit_pdb_links"] } },
          { text: "The flag as stored in Step 1's output, for RF00522 row URS0000E60BA5_119072/1-33: <code>non_ACGU_symbols = \"N\"</code>, the sequence is unchanged.", file: "repo:outputs/01_inventory/seed_rows.jsonl.gz", q: "URS0000E60BA5_119072", peek: { k: "grep", q: "\"URS0000E60BA5_119072/1-33\"", n: 1, json: true } }
        ] },
      { t: "Extract explicit seed-row → PDB-chain links",
        what: "A link is a #=GR line whose tag matches ^[0-9][A-Za-z0-9]{3}_[A-Za-z0-9]{1,4}_SS$, attached to a sequence row of the same family. The PDB ID is upper-cased; the chain ID is kept exactly as written (case matters in mmCIF).",
        why: "An explicit tag is Rfam's own statement that a seed row corresponds to a structure. It is the strongest starting evidence, but Step 2 still verifies it, because a tag can point to a chain whose sequence differs from the row.",
        ex: [{ text: "RF00522 (PreQ1 riboswitch): seed row URS000080E020_32630/1-34 carries the tag 3FU2_A_SS, i.e. PDB 3FU2 chain A.", file: "repo:outputs/01_inventory/row_pdb_links.tsv", q: "3FU2" }] },
      { t: "Keep unresolved PDB mentions as leads, never as links",
        what: "A row tag that looks like a PDB ID but has no chain, or a PDB ID mentioned in the family's free-text comment (#=GF CC), is stored as a lead.",
        why: "Free text does not say which chain or which row is meant. Guessing a chain could pair a seed row with the wrong molecule. Leads are searched in Step 2 like any other candidate, so nothing is lost, but nothing is assumed.",
        ex: [{ text: "RF00051 has a row tag '9OBM' without a chain. It is a lead, not a link.", file: "repo:outputs/01_inventory/pdb_leads.tsv", q: "9OBM" }] },
      { t: "Independent re-count of one family",
        what: "step1_rf00522_check.py slices the raw RF00522 record with plain text search (it does not import the parser) and counts rows and links with its own logic.",
        why: "A parser bug would affect all families the same way and could go unnoticed in totals. An independent implementation on one family catches that. Expected: 43 rows, 8 linked rows, 7 distinct linked sequences, 16 chains; found the same.",
        ex: [{ text: "The independent check result.", file: "repo:outputs/01_inventory/rf00522_independent_check.json", q: "" }] }
    ],
    checks: ["19/19 validation gates pass (validation.json)", "4,227 families = release README count", "Every link resolves to an exact seed row of the same family", "Ungapped = gapped minus gaps for every row"]
  },
  /* ------------------------------------------------------------------ STEP 2.1 */
  {
    id: "s21", group: "prep", num: "2.1", title: "Discover candidate PDB chains for every family", tag: "Step 2 · s01",
    summary: `For all 4,227 families (not only the 74 with explicit links), candidate PDB chains are collected from three sources and every candidate chain is screened against every seed row of its family: does the <b>entire</b> ungapped seed row occur as one contiguous substring of the chain's deposited sequence?`,
    scripts: [["repo:scripts/step2/s01_discover.py", ".venv/bin/python scripts/step2/run_all.py   # runs s01 → s05 in order, resumable"], ["repo:scripts/step2/run_all.py", ".venv/bin/python scripts/step2/run_all.py --from s05   # resume from a stage"]],
    inputs: [
      ["repo:outputs/01_inventory/row_pdb_links.tsv", "Explicit tags (Step 1)"], ["repo:outputs/01_inventory/pdb_leads.tsv", "Leads (Step 1)"],
      ["repo:inputs/rfam/15.1/Rfam.pdb.gz", "Rfam's family → PDB chain mapping"], ["repo:inputs/rfam/15.1/database_files", "pdb_full_region (second Rfam mapping file; the union of both is used)"],
      ["repo:inputs/pdb/pdb_seqres.txt.gz", "Deposited polymer sequence of every PDB chain"], ["repo:outputs/01_inventory/seed_rows.jsonl.gz", "All seed rows (ungapped sequences)"]
    ],
    outputs: [
      ["stages:discovery_evidence.tsv", "Every evidence record (source, PDB, chain hint, seed row, searched?)"],
      ["stages:candidate_chains.tsv", "Every candidate chain: deposited length, sha256, non-ACGU flag, screening result"],
      ["stages:candidate_intervals.tsv", "Every chain interval that matches a seed row: interval, matching rows, row identity basis"],
      ["stages:family_discovery.tsv", "Discovery status of every family"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/input_reconciliation.json", "Step 1 figures reproduced before anything else"]
    ],
    stats: [["Evidence records", "{{stages.evidence_records}}"], ["Candidate chains", "{{stages.candidate_chains}}"], ["PDB entries", "{{stages.candidate_entries}}"], ["Chain intervals matching a seed row", "{{stages.candidate_intervals}}"]],
    tasks: [
      { t: "Search all families, from three sources",
        what: "Evidence = explicit seed-row tags ∪ Step 1 leads ∪ Rfam's family→PDB mapping files (Rfam.pdb.gz and pdb_full_region). For a tag, the tagged chain; for a mapping row, the mapped chain; for a lead, every nucleic-acid chain of the named entry.",
        why: "Only 74 families have explicit tags, but many more seed rows have a solved structure that Rfam maps without tagging the row. Restricting to tags would make the cohort depend on Rfam's annotation habits instead of on what structures exist.",
        ex: [{ text: "Evidence records by source: explicit tags, leads and Rfam mapping rows. Filter for one family, e.g. RF00001.", file: "stages:discovery_evidence.tsv", q: "RF00001" }] },
      { t: "Exact, whole-row sequence screening",
        what: "A chain matches a seed row only if the whole ungapped seed row (upper-cased) occurs as one contiguous substring of the chain's deposited sequence (modified residues read as their parent base). Mismatch-tolerant alignment is diagnostic only; chains are never concatenated.",
        why: "The study asks whether Rfam aligned <i>this row</i> correctly. If the structure's sequence differs from the row, even by one nucleotide, a disagreement could come from the sequence difference rather than from the alignment. A whole-row match removes that doubt.",
        ex: [
          { text: "PDB 1C2X chain C (120-nt 5S rRNA): the closest RF00001 seed row, AB035926.1/5989-6104, differs by one nucleotide (U vs G at row position 11). The chain is screened as <code>no_exact_seed_match</code> and not used.", file: "stages:candidate_chains.tsv", q: "1C2X" },
          { text: "PDB 1YHQ chain 9 (122 nt): the seed row AF034619.1/5584-5700 (117 nt) occurs exactly at positions 4–120, giving the candidate interval RF00001__1YHQ_9__4-120. Only those 117 residues are used later.", file: "stages:candidate_intervals.tsv", q: "1YHQ\t9\t" }
        ] },
      { t: "Seed rows with ambiguity codes (N, R, Y…) are never matched exactly",
        what: "Exact screening uses a seed row only if its ungapped sequence contains nothing but A, C, G and U. The {{ambig.rows}} rows in {{ambig.families}} families that contain an IUPAC ambiguity code are skipped (<code>s01_discover.py</code>, <code>match_chain</code>: <code>if not set(s) &lt;= STD: continue</code>). They are not removed from any file: {{step1.seed_rows}} − {{ambig.rows}} = {{ambig.matchable_rows}} rows take part in exact matching, and the other {{ambig.rows}} stay in the inventory, flagged. A chain with no exact match at all is then searched once more as a diagnostic, letting unknown letters on either side match anything. A hit is recorded as <code>wildcard_only</code> and never makes the chain a candidate.",
        how: ["Codes found: {{ambig.letters}}. N = any base; R = A or G; Y = C or U; M = A or C; W = A or U; K = G or U; S = C or G; H, V, D, B = one of three bases.",
              "{{ambig.one_code}} of the {{ambig.rows}} rows contain a single code; the rest contain two or more.",
              "Only {{ambig.with_link}} of these rows carry an explicit #=GR PDB link. Only {{ambig.wildcard_chains}} PDB chains matched any of them in the wildcard diagnostic, all in RF00522, and those chains themselves contain unknown residues at the same positions.",
              "Full list: <code>data/step2_stages/derived/ambiguous_seed_rows.tsv</code> (written by build_site.py from seed_rows.jsonl.gz, Rfam.seed.gz, row_pdb_links.tsv and candidate_chains.tsv)."],
        why: "An ambiguity code means the base at that position was not known in the source sequence. With an N in the row we cannot show that the nucleotide in the structure is the one Rfam aligned, so a disagreement could come from a sequence difference instead of from the alignment. Replacing the N with the structure's base would test our guess, not Rfam's published row. The cost is negligible: as the RF00522 example below shows, the only structures that touch these rows have unknown residues themselves, so no usable structure is lost.",
        ex: [
          { text: "Raw seed file, RF00522 (PreQ1 riboswitch). Row <code>URS0000E60BA5_119072/1-33</code> is line 98,382 of Rfam.seed (line 153 of the extracted RF00522 record) and reads CUGGGU-CGCAG--U-<b>N</b>--<b>N</b>CCCCAGU…; its #=GR lines link it to 6E1S_A, 6E1U_A and 6E1W_A. The next row, <code>URS0000E60B99_119072/1-33</code> (line 98,386), has three N and links to 6E1T_A and 6E1V_A.", file: "repo:outputs/01_inventory/RF00522_raw_record.sto", q: "E60B", peek: { k: "ranges", ranges: [[153, 7]] } },
          { text: "The structure is unknown at the same place. PDB 6E1S chain A is deposited as CUGGGUCGCAGU<b>NN</b>CCCCAGU…: residues 13–14 are unknown nucleotides (the wwPDB entry writes them as <code>(N)</code>). The seed row was copied from this structure, so neither side says which base is there.", file: "repo:inputs/pdb/pdb_seqres.txt.gz", q: ">6e1s_A", peek: { k: "grep", q: ">6e1s_A ", after: 1, n: 1 } },
          { text: "So s01 records 6E1S, 6E1T, 6E1U, 6E1V, 6E1W and 7E9E chain A as <code>wildcard_only_needs_mmcif</code>: they match these rows only if unknown letters may match anything. None of them becomes a candidate.", file: "stages:candidate_chains.tsv", q: "row_unknown=N", peek: { k: "table", q: "row_unknown=N", n: 6, cols: ["family", "pdb_id", "auth_chain", "deposited_has_non_ACGU", "screening", "diagnostic"] } },
          { text: "Ambiguity codes also occur in ordinary natural rows, for example RF00001 (5S rRNA) <code>X00991.1/1-118</code> (one N, at row position 57, Rfam.seed line 53,710) and RF00005 (tRNA) <code>D10743.1/4-76</code> (two N, at row positions 71 and 73, line 66,155). No PDB chain matched either row.", file: "stages:derived/ambiguous_seed_rows.tsv", q: "X00991.1", peek: { k: "table", where: "family:RF00001", n: 6, cols: ["family", "seed_row_id", "rfam_seed_line", "ambiguity_codes", "positions_in_row", "ungapped_length"] } }
        ] },
      { t: "Decide which seed row an interval belongs to",
        what: "Occurrences of all family rows in one chain are grouped into intervals. An interval is exact_unique if exactly one row ID occurs there and that row occurs nowhere else in the chain. If several row IDs share the identical sequence, the interval is resolved only by an explicit #=GR tag on this chain or by a unique URS taxon suffix of the same species; otherwise it is ambiguous (kept, not used as primary).",
        why: "Rfam's alignment of two identical sequences can still differ (different rows can be aligned differently). If we cannot tell which row the structure is, we cannot tell which alignment to evaluate.",
        ex: [{ text: "Interval screening status for each candidate interval (exact_unique, ambiguous, …).", file: "stages:candidate_intervals.tsv", q: "ambiguous" }] },
      { t: "Record a status for every family",
        what: "Each family gets one discovery status: no candidate in the searched sources, candidate found but no exact seed match, exact seed match found, or search incomplete.",
        why: "A family that is missing from the cohort should be missing for a stated reason. This makes the denominator (4,227) and every exclusion auditable.",
        ex: [{ text: "Family discovery status. RF00001 (5S rRNA) has many candidate chains; most families have none.", file: "stages:family_discovery.tsv", q: "" }] }
    ],
    checks: ["Step 1 counts reproduced (input_reconciliation.json)", "Screening is a candidate list only; the match is confirmed against the mmCIF in s04"]
  },
  /* ------------------------------------------------------------------ STEP 2.2 */
  {
    id: "s22", group: "prep", num: "2.2", title: "Entry metadata, species screening and early yield", tag: "Step 2 · s02",
    summary: `For every candidate PDB entry: experimental method, resolution, revision, obsolete status (RCSB). For every candidate interval: the species of the RNA, resolved with the pinned NCBI taxonomy. A first yield check shows which families could still give a pair of two different species.`,
    scripts: [["repo:scripts/step2/s02_metadata_yield.py", "(run by run_all.py)"]],
    inputs: [["stages:candidate_intervals.tsv", "Candidate intervals from s01"], ["repo:inputs/ncbi_taxonomy", "NCBI taxdump snapshot"], ["repo:outputs/01_inventory/seed_rows.jsonl.gz", "Seed row IDs (accession + range, URS taxon suffix)"]],
    outputs: [
      ["stages:entry_metadata.tsv", "Every candidate PDB entry: status, replacement, method, resolution, models, dates, revision"],
      ["stages:interval_screening.tsv", "Every interval: RNA entity, source organism(s), screening species, method, resolution, screening coverage"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/yield_by_family.tsv", "Per family: distinct sequences and how many different-species sequence pairs are possible"],
      ["stages:possible_partner.json", "Per candidate: could it have a partner at all (different sequence, different species)?"]
    ],
    stats: [["PDB entries with metadata", "{{stages.entry_metadata}}"], ["Intervals screened", "{{stages.candidate_intervals}}"]],
    tasks: [
      { t: "Obsolete entries are recorded, never substituted",
        what: "If an entry was removed from the PDB, its replacement is recorded but not used in its place.",
        why: "A replacement entry is a different model (often a re-refinement or a different construct). Substituting it would mean evaluating a structure the seed row was never matched to.",
        ex: [{ text: "Entry status column (current / obsolete) and replacement for each candidate entry.", file: "stages:entry_metadata.tsv", q: "obsolete" }] },
      { t: "Species of the RNA, not of the expression host",
        what: "The organism is taken from the RNA entity's own source records (_entity_src_nat, _entity_src_gen gene source, _pdbx_entity_src_syn), mapped to species rank with the pinned taxdump (merged IDs followed, deleted IDs unresolved).",
        why: "Pairs must come from two different species (see s05), and the natural-origin search (s03) is done in the genome of that species. An RNA transcribed in vitro or expressed in E. coli still has the sequence of its source organism, so the host is irrelevant.",
        ex: [{ text: "Columns source_taxids / source_names / src_method / screen_species_name show where each species came from.", file: "stages:interval_screening.tsv", q: "Haloarcula" }] },
      { t: "Early yield check",
        what: "Per family: how many distinct matched sequences exist, and how many sequence pairs from different species are possible. Candidates without any possible partner are not evaluated further.",
        why: "The natural-origin search (s03) is the slow, network-bound part. Skipping chains that can never be in a pair saves hours without changing any result.",
        ex: [{ text: "Yield by family; families with one sequence cannot form a pair.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/yield_by_family.tsv", q: "" }] }
    ],
    checks: ["Metadata is used for screening and ranking only; the mmCIF (s04) is the authority"]
  },
  /* ------------------------------------------------------------------ STEP 2.3 */
  {
    id: "s23", group: "prep", num: "2.3", title: "Natural-origin evidence for every sequence", tag: "Step 2 · s03",
    summary: `Each (full deposited sequence, species) combination is checked once: does the <b>entire deposited chain</b> occur exactly in an <b>independent</b> sequence record of that species? Prokaryotes are searched in downloaded genome assemblies; everything else through NCBI BLAST, with every hit confirmed by exact string search of the fetched record.`,
    scripts: [
      ["repo:scripts/step2/s03_sequence_evidence.py", "(run by run_all.py; evidence cached per key in cache/origin/)"],
      ["repo:scripts/step2/poll_blast.py", ".venv/bin/python scripts/step2/poll_blast.py --hours 20   # R8: wait on queued BLAST jobs"],
      ["repo:scripts/step2/megablast_fallback.py", ".venv/bin/python scripts/step2/megablast_fallback.py   # R8: megablast for 5 stalled species"]
    ],
    inputs: [["stages:interval_screening.tsv", "Intervals with species"], ["repo:outputs/02_structure_preparation/step2_policy.yaml", "Frozen origin rules (policy v2.0, revisions R1–R8)"]],
    outputs: [
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/sequence_evidence.tsv", "One row per (sequence, species) key: outcome, whole-chain and interval evidence, routes"],
      ["repo:cache/origin", "Full evidence per key (JSON): every hit, its record, title, strand, independence basis"],
      ["repo:cache/blast", "BLAST XML and job IDs behind every BLAST decision"],
      ["repo:outputs/06_audit/step2_r8/origin_check_reconciliation.tsv", "Every check ever cached, with its R7 and R8 state and disposition (Step 6 audit)"]
    ],
    stats: [["Origin checks (current)", "{{origin.keys_current}}"], ["Whole chain found", "{{origin.outcomes.whole_chain_found}}"], ["Not found", "{{origin.outcomes.not_found}}"], ["Flank differs", "{{origin.outcomes.interval_found_flank_differs}}"]],
    tasks: [
      { t: "Why natural sequences only",
        what: "Only chains whose sequence is shown to occur in the organism are used. Engineered constructs are excluded, and masking the engineered part does not rescue them.",
        why: "Rfam's seed alignment describes how natural sequences evolved. An engineered helix, a stabilising mutation or a crystallisation module changes the molecule's 3D structure, so a 3D-based alignment would penalise Rfam for something Rfam never aligned.",
        ex: [{ text: "PDB 3V7E chain C is described as a 'SAM-I riboswitch aptamer with an engineered helix P3'. It is excluded as DOCUMENTED_CONSTRUCT_CHANGE.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv", q: "3V7E" }] },
      { t: "Whole chain, not just the seed interval",
        what: "The full deposited polymer, including any residues outside the seed interval, must occur exactly (either strand). Cropping to the seed interval does not rescue a chain.",
        why: "Constructs usually differ from nature at the ends: added G's for T7 transcription, leaders, tags, linkers. If only the interval were checked, such constructs would pass. Requiring the whole chain catches them.",
        ex: [{ text: "PDB 6AH3 chain T (yeast pre-tRNA): the tRNA interval occurs exactly in K01553.1 (positions 1–73), but the whole deposited chain occurs in no searched record. It is excluded as NON_NATIVE_FLANK_AT_LOCUS.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv", q: "6AH3" }] },
      { t: "The independence rule: not PDB-derived, and either older than the structure or ≥ 50 nt longer than the chain",
        what: "A matching record counts only if (1) it is not derived from the PDB (esummary sourcedb ≠ pdb, title without 'Chain'/'synthetic construct'), (2) its organism is the resolved species, and (3) the record is at least 50 nt longer than the chain OR was created before the structure's initial deposition.",
        how: ["Longer by ≥ 50 nt → the sequence sits inside genomic or transcript context, so it was sequenced from the organism, not copied from the structure.", "Older than the structure → it cannot have been derived from the structure.", "A record of the same length created after the structure (e.g. a computational 'PREDICTED' annotation, or a submission of the construct itself) proves nothing about origin."],
        why: "NCBI's nucleotide database contains the PDB chains themselves and records generated from annotations. Matching the chain against a copy of itself is circular. The ≥ 50 nt margin and the date condition are fixed in the policy (frozen 2026-11-13, before any selection) so that only records that must have come from the organism count. The value 50 was not tuned on results.",
        ex: [
          { text: "Same 119-nt 5S rRNA sequence in three species. <b>Human</b>: exact match in X51545.1, a longer genomic record → verified. <b>Mouse</b>: exact match in AC140552.3 (a BAC clone, long record) → verified. <b>Rabbit</b>: the only exact matches were XR_016215177.1 ('PREDICTED: Oryctolagus cuniculus 5S ribosomal RNA', exactly 119 nt, newer than the structures) and PDB chain records 4D5Y_4, 4CXE_4, 6FRK_7. None is independent, so the 8 rabbit chains stay provisional_origin (GENOME_NOT_FOUND) and are not used.", file: "repo:outputs/06_audit/step2_r8/origin_check_reconciliation.tsv", q: "a531778a" },
          { text: "The rabbit evidence file itself, showing each rejected hit with independence_basis = short_record_not_older_than_structure or pdb_derived_record.", file: "repo:cache/origin/a531778a4504c81807d9_9986.json", q: "" },
          { text: "Yeast mitochondrial tRNA-fMet (76 nt): X00843.1 is exactly as long as the chain, but it is a 1980s record that predates the structure (record_predates_structure) → independent → verified. A PDB-derived hit for another yeast tRNA (5GAK_A, 'Chain A, The A-site tRNA was modeled…') is rejected as pdb_derived_record.", file: "repo:cache/origin/0f76371768cc595c18ae_4932.json", q: "" },
          { text: "Across all searches: {{origin.whole_chain_hits.yes|genome_assembly}} genome-assembly hits, {{origin.whole_chain_hits.yes|long_record}} long-record hits, {{origin.whole_chain_hits.yes|refseq_transcript}} transcript hits and {{origin.whole_chain_hits.yes|record_predates_structure}} older-record hits were accepted; {{origin.whole_chain_hits.no|pdb_derived_record}} PDB-derived and {{origin.whole_chain_hits.no|short_record_not_older_than_structure}} short, newer records were rejected.", file: "repo:outputs/06_audit/step2_r8/origin_check_reconciliation.tsv", q: "" }
        ] },
      { t: "BLAST finds candidates; exact string search decides",
        what: "BLAST (blastn, core_nt, restricted to the species' taxon) is used only to find candidate records. Every full-length identical hit is re-fetched (efetch, ±60 nt) and the deposited sequence is searched as an exact string. BLAST scores never verify on their own.",
        why: "BLAST reports local alignments and can report 100% identity over a partial length or merge near-identical copies. An exact string match on the fetched record is a yes/no fact that anyone can reproduce.",
        ex: [{ text: "Every check with its route (assembly / blastn / megablast), supporting records and independence basis.", file: "repo:outputs/06_audit/step2_r8/origin_check_reconciliation.tsv", q: "genome_assembly" }] },
      { t: "Prokaryotes: search the genome locally",
        what: "For Bacteria and Archaea one NCBI Datasets genome assembly per taxon (strain first, then species reference, up to 8 assemblies) is downloaded once and searched locally on both strands; only misses go to BLAST (revisions R1, R6).",
        why: "A genome assembly is the most direct evidence that a sequence is encoded by the organism, and a local search is fast and does not wait in NCBI's queue.",
        ex: [{ text: "E. coli tRNA (77 nt): found in assembly record NC_017625.1, basis genome_assembly; 15 chains share this check.", file: "repo:outputs/06_audit/step2_r8/origin_check_reconciliation.tsv", q: "0f27c982356c09ceb860" }] },
      { t: "Not found is not engineered",
        what: "A chain with no confirmed whole-chain record becomes provisional_origin (GENOME_NOT_FOUND). It is not used, but it is never labelled engineered.",
        why: "Absence from the searched records can mean the genome is not sequenced or not assembled at that locus. Calling it engineered would be a false biological claim; not using it is the conservative choice.",
        ex: [{ text: "{{chain_review.reasons.provisional_origin:GENOME_NOT_FOUND}} chain intervals are provisional for this reason, e.g. rabbit 5S rRNA 3JAH chain 7.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv", q: "GENOME_NOT_FOUND" }] },
      { t: "tRNA 3′ CCA",
        what: "If a tRNA's interval is found in the genome but the whole chain (with the 3′ CCA) is not, the chain is provisional (TRNA_3PRIME_CCA_POSSIBLY_NOT_ENCODED). 'Genome + CCA' is never accepted automatically. A mature-tRNA record that contains the whole chain including CCA is accepted.",
        why: "In many organisms CCA is added after transcription and is not in the gene. Accepting 'gene + CCA' would mean assuming the chain is natural without a record that shows it; rejecting it as engineered would be wrong too. So it is left unresolved.",
        ex: [
          { text: "Bovine tRNA-Lys3 (PDB 1FIR chain A): the interval is in XR_001501985.3 but the chain with CCA is in no record → provisional, not used.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv", q: "1FIR" },
          { text: "Contrast: yeast mitochondrial tRNA-fMet — the mature-RNA record X00843.1 contains all 76 nt including CCA → verified.", file: "repo:cache/origin/0f76371768cc595c18ae_4932.json", q: "" }
        ] },
      { t: "R8: finish the searches that NCBI's queue left open",
        what: "At R7 (2026-11-13) 39 checks were still waiting in NCBI's BLAST queue and Step 2 was closed with them as SEARCH_INCOMPLETE. At R8 (2026-11-25) they were re-queried with unchanged rules: queued jobs kept their job ID (poll_blast.py) and five species stalled for > 2 h were searched with megablast (word size 28) on the same database and taxon filter.",
        why: "Open checks could change the cohort. Megablast is valid here because the decision needs only full-length 100%-identical hits: every such hit contains megablast's 28-nt seed whenever the query is ≥ 28 nt, and every whole-chain query is ≥ 28 nt. Every hit is still confirmed by exact string search.",
        ex: [{ text: "R8 result: all 234 checks have an outcome. Megablast found whole-chain records for 2 of the 5 species (T. thermophila J01893.1, C. albicans X16634.1). With every check complete, 4V8P chain B3 (T. thermophila) and 6XU8 chain A7 (D. melanogaster) became verified, adding 35 RF00001 pairs; the 535 earlier pairs did not change.", file: "repo:logs/step2/r8_megablast.log", q: "" }] }
    ],
    checks: ["All 234 current checks have an outcome (R8)", "138/138 cohort chains verified natural by an exact independent record", "Evidence cached per key; failed network work is never cached"]
  },
  /* ------------------------------------------------------------------ STEP 2.3b */
  {
    id: "s23b", group: "prep", num: "2.3b", title: "Independent exact local search (cross-check)", tag: "Step 2 · verification",
    summary: `A second, independent search for the checks that were still open: versioned NCBI genome assemblies and transcripts were downloaded and searched for the exact full deposited sequence with no BLAST at all. Every hit was then re-confirmed against the NCBI record before it was used.`,
    scripts: [
      ["repo:scripts/step2/exact_local_verify.py", "python3 exact_local_verify.py pending_checks.tsv --workers 4   # stdlib only, Linux batch host"],
      ["repo:scripts/step2/import_exact_local.py", ".venv/bin/python scripts/step2/import_exact_local.py   # single importer, re-confirms each hit"]
    ],
    inputs: [["repo:outputs/02_structure_preparation/exact_local_exchange/pending_checks.tsv", "Checks still open: check id, species, sha256 of the full deposited sequence"]],
    outputs: [
      ["repo:outputs/02_structure_preparation/exact_local_exchange/evidence", "Evidence JSON per check from the exact local search"],
      ["repo:outputs/02_structure_preparation/exact_local_exchange/import_ledger.tsv", "Import ledger: each record validated, re-confirmed or not, and any disagreement with NCBI evidence"],
      ["repo:cache/origin_exact_local", "Imported, re-confirmed evidence (kept next to NCBI evidence, never overwriting it)"],
      ["repo:outputs/verification_archive", "As collected: run log, script copy, refs manifest, COLLECT.sha256"]
    ],
    stats: [],
    tasks: [
      { t: "Search without BLAST",
        what: "Per species, once: all current complete-genome/chromosome assemblies (prokaryotes, ≤ 60), the reference assembly plus RefSeq RNA transcripts (eukaryotes), or NCBI Virus genomes (viruses). The full deposited sequence (U→T) is searched exactly on both strands.",
        why: "If NCBI's BLAST queue is the bottleneck, a search that does not depend on it is the fastest way to resolve a check, and a different method gives an independent confirmation.",
        ex: [{ text: "Pending checks that were sent to the local search.", file: "repo:outputs/02_structure_preparation/exact_local_exchange/pending_checks.tsv", q: "" }] },
      { t: "Only a confirmed whole-chain match resolves a check",
        what: "Each hit is re-fetched from NCBI E-utilities, matched again as an exact string, and must pass the same independence rule. 'Not found' or 'flank differs' from a limited reference set leaves the check pending.",
        why: "A local reference set is limited (e.g. one assembly), so absence in it is not evidence. Re-confirming each positive hit makes the two evidence routes use exactly the same decision rule.",
        ex: [{ text: "Tobacco 5S rRNA (Nicotiana tabacum): NCBI BLAST found nothing, the exact local search found the chain in NC_134091.1 → verified via genome_assembly(local).", file: "repo:outputs/06_audit/step2_r8/origin_check_reconciliation.tsv", q: "4b8ec25761389490bb2f" }] }
    ],
    checks: ["COLLECT.sha256 lists every collected file", "Import ledger flags any outcome difference between routes"]
  },
  /* ------------------------------------------------------------------ STEP 2.4 */
  {
    id: "s24", group: "prep", num: "2.4", title: "Coordinates: confirm the match in the mmCIF", tag: "Step 2 · s04",
    summary: `Each candidate entry's mmCIF is downloaded once and parsed with gemmi: the deposited polymer (with modified-residue parents), which residues are observed in model 1, backbone atoms, source records and construct documentation. The seed-row match found on pdb_seqres in s01 is confirmed here on the mmCIF itself.`,
    scripts: [["repo:scripts/step2/s04_coordinates.py", "(run by run_all.py; parsed summaries cached in cache/mmcif_parsed/)"]],
    inputs: [["stages:interval_screening.tsv", "Intervals to review"], ["repo:outputs/02_structure_preparation/snapshots/step2_r8/structures.tsv", "Every entry used: mmCIF URL, sha256, bytes, method, resolution, revision"]],
    outputs: [
      ["stages:wildcard_rescreen.tsv", "Chains that matched only with wildcards, re-screened with parent-resolved modified residues"],
      ["stages:validation_sample.tsv", "10 mapping-only candidates re-checked against the mmCIF and seed row"],
      ["stages:prefetch_status.json", "Which entries were prefetched for stage 5"]
    ],
    stats: [["Wildcard chains re-screened", "{{stages.wildcard_rescreen}}"]],
    tasks: [
      { t: "One model, one conformer, author numbering",
        what: "First model in the file; gemmi remove_alternative_conformations keeps the first conformer of each atom; residues are selected by the verified label_seq_id interval, never by an author-number range; author number + insertion code are kept.",
        why: "NMR entries have many models and crystal structures have alternate locations. Using a fixed, standard choice avoids picking the conformation that suits one method. Author numbering is what other resources (BGSU, FR3D) use, so units can be matched exactly.",
        ex: [{ text: "Every entry with its mmCIF sha256, method, resolution and revision.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/structures.tsv", q: "" }] },
      { t: "Modified residues are read through their declared parent",
        what: "Parent base, in order: the entry's mon_nstd_parent_comp_id; the entity's canonical one-letter code; gemmi's table; the wwPDB Chemical Component Dictionary (revision R2). Unknown (N/UNK) or non-ACGU parents (e.g. inosine) stay unknown. Deposited chemistry is never rewritten.",
        why: "tRNAs carry many modified nucleotides. Without the parent, a natural tRNA would fail the exact match; with a guessed parent, a wrong match could pass. The declared chemistry is the authoritative source.",
        ex: [{ text: "PDB 7N1P chain Pt (tRNA) only matched with wildcards before parent resolution; with parents it is an exact_unique match to seed row K00282.1/1-73.", file: "stages:wildcard_rescreen.tsv", q: "7N1P" }] },
      { t: "Technical status for STAR3D",
        what: "ready = every interval residue observed with all six backbone atoms (P, O5′, C5′, C4′, C3′, O3′). ready_with_coverage_flags = readable but some residues unobserved or missing backbone atoms. technical_unusable = no observed residue, a residue without any backbone atom, a residue name longer than 3 characters, numbering outside −999..9999, or an ambiguous mapping.",
        why: "STAR3D computes each residue's position as the centroid of those six backbone atoms (STAR3D's PDB.java) and reads legacy fixed-column PDB files. A residue that breaks either assumption cannot be aligned. There is no hard coverage cut-off; coverage is used for ranking (s05).",
        ex: [
          { text: "PDB 9SFQ chain T: a modified residue name is longer than 3 characters, which the legacy PDB format cannot hold → technical_unusable.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv", q: "9SFQ" },
          { text: "PDB 7QVP chain L5 (human, RF00002 5.8S interval): no residue of the interval is observed in the model → technical_unusable.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv", q: "7QVP" }
        ] },
      { t: "Validation sample",
        what: "Ten candidates found only through Rfam's mapping files (seeded random choice spread over families, including an ambiguous and a rejected one) are re-checked against the mmCIF polymer sequence and the seed row.",
        why: "Screening uses pdb_seqres, a derived file. A sample re-check against the primary mmCIF shows the screening reproduces.",
        ex: [{ text: "All 10 reproduced.", file: "stages:validation_sample.tsv", q: "" }] }
    ],
    checks: ["Every staged residue round-trips through STAR3D's fixed-column reader rules (gate g3/g4 in s06)"]
  },
  /* ------------------------------------------------------------------ STEP 2.5 */
  {
    id: "s25", group: "prep", num: "2.5", title: "Chain review, pair formation and selection", tag: "Step 2 · s05",
    summary: `Every candidate interval receives a decision (verified natural, provisional, excluded engineered, …) with a reason. Eligible pairs are formed within each family, and for every unordered pair of distinct sequences exactly one representative pair of structures is selected by a fixed ranking.`,
    scripts: [["repo:scripts/step2/s05_select_prepare.py", "(run by run_all.py; reviews cached per candidate in cache/review/)"]],
    inputs: [["repo:outputs/02_structure_preparation/snapshots/step2_r8/sequence_evidence.tsv", "Origin outcome per key (s03)"], ["stages:interval_screening.tsv", "Intervals, species, coverage (s02/s04)"], ["repo:outputs/02_structure_preparation/step2_policy.yaml", "Pair rules and ranking"]],
    outputs: [
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv", "One row per candidate interval: match, species, origin decision + reason, technical status, coverage, documentation"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/pair_candidates.tsv", "Every chain combination: selected / eligible_alternate / pruned / member_not_eligible, with ranking key"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/pairs_to_run.tsv", "The selected pairs: both chains, seed rows, species, staged files + sha256, fixed query→target order, Step 3 commands"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/selection_state.json", "Per family: pairs selected, pending sequence pairs"]
    ],
    stats: [["Intervals reviewed", "{{chain_review.rows}}"], ["Verified natural", "{{chain_review.decisions.verified_natural}}"], ["Combinations considered", "{{funnel.pairs.0.1}}"], ["Pairs selected", "{{pairs.n}}"]],
    tasks: [
      { t: "One decision and one reason per chain",
        what: "Decisions: verified_natural, provisional_origin (GENOME_NOT_FOUND, SPECIES_UNRESOLVED, TRNA_3PRIME_CCA…, UNKNOWN_RESIDUES_IN_CHAIN, FLANK_DIFFERS…_NATURAL_SOURCE), excluded_engineered (DOCUMENTED_CONSTRUCT_CHANGE, NON_NATIVE_FLANK_AT_LOCUS), not_primary_ambiguous_rows, not_evaluated_no_possible_partner, not_evaluated_cannot_outrank_selected.",
        why: "Every chain that is not in the cohort is out for a stated, checkable reason, so the selection can be audited and an error in one rule can be traced to the chains it affected.",
        ex: [{ text: "The chart below counts the decisions. Open the table and filter by a reason, e.g. SPECIES_UNRESOLVED.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv", q: "SPECIES_UNRESOLVED" }] },
      { t: "Species must be resolvable",
        what: "Placeholder taxa (synthetic construct, metagenome, unclassified, unidentified, uncultured) never resolve a species (R5). An organism given only by name is resolved by exact match to an NCBI scientific name (R3).",
        why: "Without a species there is no genome to search and no way to check that the two members of a pair come from different species.",
        ex: [
          { text: "PDB 1VTQ chain A (tRNA): its only source record is 'synthetic construct' (taxon 32630) → SPECIES_UNRESOLVED.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv", q: "1VTQ" },
          { text: "PDB 1ASY chain R: no source annotation at all → SPECIES_UNRESOLVED.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/chain_review.tsv", q: "1ASY" }
        ] },
      { t: "Pair eligibility: same family, different sequences, different species, different PDB entries",
        what: "Both members verified natural and technically usable; exact seed rows; different ungapped sequences; different resolved species; different PDB entries.",
        how: ["Different sequences: two identical sequences give a trivial alignment and say nothing about the alignment of variable positions.", "Different species: the question is how Rfam aligns homologs that diverged; same-species chains are typically the same or nearly the same sequence.", "Different PDB entries: two copies of one molecule in one entry share the experiment, so their agreement is not an independent comparison."],
        why: "The pair should test Rfam's alignment of two genuinely different homologous RNAs, each with its own experimentally determined structure.",
        ex: [{ text: "Families with exact matches but no different-species pair possible, e.g. RF00027 let-7.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/family_status.tsv", q: "no_different_species_pair_possible" }] },
      { t: "One representative pair per sequence pair, chosen by a fixed ranking",
        what: "Many structures can share a sequence (e.g. dozens of ribosome entries). For each (family, unordered pair of distinct sequences) the combination ranked best is selected: highest worst-member observed fraction, then backbone completeness, then fewer members without a resolution (NMR), then better worst resolution, then stable ID.",
        how: ["Branch-and-bound: every combination whose upper-bound key could still beat the best verified combination is checked from its mmCIF before selection; combinations that cannot win are recorded as pruned_cannot_outrank_selected."],
        why: "Without one pair per sequence pair, sequences with many structures (ribosomes) would dominate the cohort by repetition. Ranking by completeness and resolution gives STAR3D the best coordinates available, and a fixed order means no choice depends on the result.",
        ex: [{ text: "RF00001, sequence pair aa8b2d2f|aed89d12: 8FMW_AB + 8HKU_A5S is selected with key (1.0, 1.0, 0, −2.86). 8FN2_B + 8HKU_A5S has the same coverage but its upper bound (1.0, 1.0, 0, −3.4) has worse resolution, so it is pruned.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/pair_candidates.tsv", q: "aa8b2d2f|aed89d12" }] },
      { t: "Fixed direction: query = smaller stable ID",
        what: "STAR3D is run once per pair. The query (RNA A) is the member whose stable ID '<RFAM>__<PDB>_<chain>__<start>-<end>' sorts first.",
        why: "STAR3D is not symmetric. Fixing the direction before running, by a rule unrelated to the result, avoids choosing the direction that looks better. The reverse direction (B→A) is analysed later only as a check.",
        ex: [{ text: "The direction field of every job.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/pairs_to_run.tsv", q: "RF00522" }] }
    ],
    checks: ["g2: every primary job meets all rules", "g5: the selected pair outranks all alternatives and their bounds"]
  },
  /* ------------------------------------------------------------------ STEP 2.6 */
  {
    id: "s26", group: "prep", num: "2.6", title: "Stage STAR3D inputs, residue crosswalk and frozen Rfam reference", tag: "Step 2 · s05 (staging)",
    summary: `For every selected chain a single-chain legacy-format PDB file is written that STAR3D can read, together with a reversible conversion table. A residue crosswalk links every seed nucleotide to its alignment column, its PDB residue and its staged STAR3D residue. Rfam's own correspondence for every pair is frozen column by column <b>before</b> STAR3D is run.`,
    scripts: [["repo:scripts/step2/s05_select_prepare.py", "(same stage; staged files rewritten only if missing or their source changed)"]],
    inputs: [["repo:outputs/02_structure_preparation/snapshots/step2_r8/pairs_to_run.tsv", "Selected pairs"], ["repo:outputs/01_inventory/family_tracks.jsonl.gz", "RF and SS_cons lines per family"]],
    outputs: [
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/inputs_star3d", "One <stem>.pdb per chain + <stem>.conversion.tsv (reversible residue/chain mapping) + file_manifest.tsv"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/residue_crosswalk.tsv.gz", "Seed column → ungapped position → label → author chain/number/insertion → staged residue"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/rfam_pair_reference.tsv.gz", "Rfam's correspondence per pair, column by column: residue_pair / query_only / target_only / both_gap"]
    ],
    stats: [["Staged chain files", "{{staged_files}}"], ["Crosswalk rows (nucleotides)", "{{crosswalk_rows}}"], ["Rfam reference rows (pair × column)", "{{reference_rows}}"]],
    tasks: [
      { t: "Write STAR3D-readable single-chain files",
        what: "Each chain interval is written in legacy fixed-column PDB format. A multi-character chain ID becomes the alias 'A', recorded in a conversion table; author numbers and insertion codes are kept; modified residues keep their name and HETATM record.",
        why: "STAR3D only reads legacy PDB files with one-character chain IDs. Large ribosome entries use chain IDs like 'B3' or 'A5S'. The conversion table makes every change reversible, so results map back to the deposited residue.",
        ex: [{ text: "PDB 4V8P chain B3 (Tetrahymena 5S rRNA) is staged as rf00001_4v8p_Bu3d_5_114.pdb with chain alias A.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/inputs_star3d/file_manifest.tsv", q: "4V8P" }] },
      { t: "Residue crosswalk",
        what: "One row per seed nucleotide: Rfam column, row character, ungapped position, PDB entity / label chain / label number, author chain / number / insertion code, parent base, observed?, staged file, staged chain and residue.",
        why: "Rfam speaks in alignment columns; STAR3D speaks in staged residue IDs; FR3D and BGSU speak in deposited unit IDs. The crosswalk is the single translation table that lets all three be compared without re-guessing any mapping.",
        ex: [{ text: "RF00522 6VUH chain A: Rfam column 6 → ungapped position 1 → author A:1 (C) → staged rf00522_6vuh_Au_1_33 A:1.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/residue_crosswalk.tsv.gz", q: "RF00522__6VUH_A" }] },
      { t: "Freeze Rfam's answer before STAR3D runs",
        what: "For every pair and every alignment column: RF class, both characters, both residues, whether each has coordinates, and the relation (residue_pair, query_only, target_only, both_gap).",
        why: "The comparison must not be able to influence the reference. Writing Rfam's correspondence to disk (with sha256) before STAR3D exists guarantees that Step 4 compares against exactly what Rfam says. STAR3D never sees it.",
        ex: [{ text: "Rfam reference rows for the RF00522 pair.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/rfam_pair_reference.tsv.gz", q: "RF00522" }] },
      { t: "Unobserved is not the same as a gap",
        what: "A seed nucleotide without coordinates is recorded as unobserved (no staged endpoint); a gap is a gap.",
        why: "If a missing residue were treated as a gap, a method could be scored as 'leaving it unaligned' when the structure simply has no coordinates there. Gate g4 checks the two stay distinct.",
        ex: [{ text: "Crosswalk rows with observed = no.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/residue_crosswalk.tsv.gz", q: "\tno\t" }] }
    ],
    checks: ["g3: staged files valid", "g4: every reference endpoint round-trips through STAR3D's reader rules", "g4: unobserved distinct from gap"]
  },
  /* ------------------------------------------------------------------ STEP 2.7 */
  {
    id: "s27", group: "prep", num: "2.7", title: "Export, acceptance gates and frozen snapshot", tag: "Step 2 · s06 + s07",
    summary: `Step 2 ends by giving every family an outcome, running ten acceptance gates, and freezing the selection as a read-only cohort snapshot with a sha256 manifest. Everything downstream reads only this snapshot (cohort <code>step2_r8</code>).`,
    scripts: [
      ["repo:scripts/step2/s06_export_validate.py", "(run by run_all.py)"],
      ["repo:scripts/step2/s07_snapshot.py", ".venv/bin/python scripts/step2/s07_snapshot.py snapshot"],
      ["repo:scripts/reconcile.py", ".venv/bin/python scripts/reconcile.py step2_final step2_r8   # which pairs can reuse a STAR3D run"]
    ],
    inputs: [["repo:outputs/02_structure_preparation/snapshots/step2_r8/pairs_to_run.tsv", "Selected pairs and all Step 2 tables"]],
    outputs: [
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/family_status.tsv", "Outcome of every one of the 4,227 families, with principal reasons"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/validation_report.md", "Ten acceptance gates"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/professor_summary.md", "One-page summary with a traceable example"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/SQARMA_Step_2_STAR3D_inputs.xlsx", "Workbook: Family_status, Structures, Chain_review, Pairs_to_run, Yield_by_family"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/snapshot_manifest.tsv", "sha256 of every snapshot file"],
      ["repo:outputs/02_structure_preparation/snapshots/step2_r8/SNAPSHOT.md", "What the snapshot contains"],
      ["stages:snapshot_comparison.tsv", "Pairs added / removed / replaced between snapshots"],
      ["repo:outputs/reconciliation/step2_final__to__step2_r8/pair_reconciliation.tsv", "R7 → R8: every pair, change and STAR3D reuse decision"],
      ["repo:outputs/reconciliation/step2_final__to__step2_r8/summary.json", "Reconciliation counts"]
    ],
    stats: [["Families with an outcome", "{{step1.families}}"], ["Families in cohort", "{{family_outcomes.eligible_pairs_selected}}"], ["Pairs", "{{pairs.n}}"], ["Chains", "{{pairs.chains}}"], ["Species", "{{pairs.species}}"]],
    tasks: [
      { t: "Ten acceptance gates",
        what: "g1 every family has one status; g2 every job meets all rules; g3 staged files valid; g4 reference endpoints round-trip and unobserved ≠ gap; g5 selection outranks alternatives; g6 tests pass; g7 workbook = TSVs; g8 Step 1 and earlier study files unchanged.",
        why: "Gates turn the policy into checks that fail loudly. A snapshot is written only when all pass.",
        ex: [{ text: "Validation report: 10/10 PASS, with an end-to-end trace of one pair.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/validation_report.md", q: "" }] },
      { t: "Freeze as a read-only snapshot",
        what: "pairs, crosswalk, reference, staged files and their hashes are copied into snapshots/<cohort>/ and made read-only; snapshot_manifest.tsv holds the sha256 of every file. scripts/verify.py re-checks all of them.",
        why: "STAR3D runs, comparisons and the paper must all refer to exactly the same inputs. A later rerun of Step 2 can never silently change them.",
        ex: [{ text: "The manifest.", file: "repo:outputs/02_structure_preparation/snapshots/step2_r8/snapshot_manifest.tsv", q: "" }] },
      { t: "Reconcile cohorts instead of rerunning everything",
        what: "When R8 added evidence, the new snapshot was compared with the old one pair by pair (identity = family + unordered pair of sequences). A pair reuses its STAR3D run only if direction, both staged-file hashes, STAR3D IDs/chains, package and parameters are identical.",
        why: "Rerunning all 570 alignments would add nothing if inputs are identical, but reusing a run whose input changed would be wrong. The identity check makes reuse safe.",
        ex: [{ text: "535 pairs unchanged and reused, 35 RF00001 pairs added and run.", file: "repo:outputs/reconciliation/step2_final__to__step2_r8/pair_reconciliation.tsv", q: "added" }] }
    ],
    checks: ["10/10 gates PASS", "Snapshot read-only, every file hashed", "29 Step 2 tests pass (pytest_results.txt)"]
  },
  /* ------------------------------------------------------------------ STEP 3 */
  {
    id: "s3", group: "prep", num: "3", title: "Run the original STAR3D on every pair", tag: "alignment",
    summary: `Each of the 570 pairs is aligned once by the unmodified STAR3D v1.2 (Preprocess, then <code>STAR3D.jar -o -p</code> at default parameters) in a fresh copy of the STAR3D folder. 540 runs ran natively on a Linux x86-64 batch host and 30 in the Docker image; every run records its full identity, and every returned file is hashed.`,
    scripts: [
      ["repo:scripts/step3/build_jobs.py", ".venv/bin/python scripts/step3/build_jobs.py step2_r8   # job manifest + transfer bundle"],
      ["repo:scripts/step3/step3_runner.py", "python3 step3_runner.py setup && python3 step3_runner.py run [--only <pair_id>]"],
      ["repo:scripts/step3/assemble_returned.py", ".venv/bin/python scripts/step3/assemble_returned.py step2_r8 step2_final <runs_dir>"]
    ],
    inputs: [["repo:outputs/02_structure_preparation/snapshots/step2_r8/pairs_to_run.tsv", "Frozen pairs"], ["repo:outputs/02_structure_preparation/snapshots/step2_r8/inputs_star3d", "Staged chain files"], ["repo:inputs/software", "STAR3D v1.2 tarball (sha256-checked)"]],
    outputs: [
      ["repo:outputs/03_star3d/step2_r8/step3_jobs.tsv", "One row per job: identity, inputs + sha256, direction, command"],
      ["repo:outputs/03_star3d/step2_r8/returned/runs", "Per pair: align.stdout/stderr, out/<pair>__forward.aln (mapping), .aln.pdb (superposition), result.json"],
      ["repo:outputs/03_star3d/step2_r8/returned/preprocess", "Per chain: STAR3D preprocessing (MC-Annotate .mca, .ct, pseudoknot-free .npk.ct)"],
      ["repo:outputs/03_star3d/step2_r8/returned/run_provenance.tsv", "Where each run executed, reused or new, identity check"],
      ["repo:outputs/03_star3d/step2_r8/returned/ledger.json", "Counts by status and source"],
      ["repo:outputs/03_star3d/step2_r8/returned/RETURN.sha256", "sha256 of every returned file"],
      ["repo:outputs/03_star3d/step2_r8/returned/tools_local.json", "Tool hashes and Java version of the Docker environment"]
    ],
    stats: [["Runs", "{{step3.runs}}"], ["Valid alignments", "{{step3.status.valid_alignment}}"], ["No alignment", "{{step3.status.no_alignment}}"], ["Identity = job", "{{step3.identity_ok}}"]],
    tasks: [
      { t: "Defaults, one forward run, no retries",
        what: "Parameters -r 4.0 -s 3 -g -5 -e -2 -m 3 -i 0, plus -o (output file) and -p (superposition). One run per pair in the fixed direction; nothing is retried and no parameter is changed per job.",
        why: "Tuning STAR3D per pair, or rerunning until a result looks better, would bias the comparison. Defaults are what a user of STAR3D would get.",
        ex: [{ text: "The exact command and parameters are stored in each run's identity.", file: "repo:outputs/03_star3d/step2_r8/returned/runs/RF00522__rf00522_6vuh_Au_1_33__vs__rf00522_7rex_Au_1_34/result.json", q: "" }] },
      { t: "A fresh STAR3D folder per run",
        what: "Each job runs in a private copy of the STAR3D source folder with only its two input files; preprocessing is cached per (input, chain, tool hashes).",
        why: "STAR3D writes intermediate files into its own folder. Sharing one folder between jobs could let one pair's files leak into another's run.",
        ex: [{ text: "Preprocessing of 6VUH chain A: MC-Annotate output (.mca), base-pair table (.ct) and pseudoknot-free table (.npk.ct).", file: "repo:outputs/03_star3d/step2_r8/returned/preprocess/rf00522_6vuh_au_1_33__A__990f56ed9ffd", q: "" }] },
      { t: "Read STAR3D's raw output",
        what: "STAR3D writes a header (parameters, aligned count, RMSD) and one mapping line per aligned nucleotide, 'A:<res> <-> A:<res>'. The runner parses it and checks the declared count equals the parsed count and the mapping is one-to-one.",
        why: "The comparison in Step 4 uses STAR3D's own mapping lines, with no reinterpretation. Parsing checks catch truncated output.",
        ex: [{ text: "RF00522 pair: 32 aligned nucleotides, RMSD 2.75 Å. A:1–A:7 map to B:1–B:7; from A:8 on, STAR3D maps A residue n to B residue n+2 (A:8 ↔ A:10).", file: "repo:outputs/03_star3d/step2_r8/returned/runs/RF00522__rf00522_6vuh_Au_1_33__vs__rf00522_7rex_Au_1_34/out/RF00522__rf00522_6vuh_Au_1_33__vs__rf00522_7rex_Au_1_34__forward.aln", q: "" }] },
      { t: "'No similar stacks' is a result, not a failure",
        what: "32 runs ended with STAR3D printing 'No similar stacks' (31 tRNA, 1 tmRNA). They are recorded as no_alignment and are not rerun.",
        why: "STAR3D aligns stacks first; if it finds none it cannot align. Retrying with other settings would change the method. These pairs are counted as attempted but not aligned (570 → 538).",
        ex: [{ text: "A tRNA pair with no alignment.", file: "repo:outputs/03_star3d/step2_r8/returned/runs/RF00005__rf00005_1qf6_Bu_1_73__vs__rf00005_9hm0_tl_1_73/align.stdout", q: "" }] },
      { t: "Same result natively and in Docker",
        what: "A QC rerun of the RF00522 pair in Docker reproduced the native result: the same 32 mappings and RMSD, with byte-identical preprocessing files.",
        why: "Runs came from two environments (540 native, 30 Docker). Showing they agree means the environment did not shape the result.",
        ex: [{ text: "Execution environment and identity check of every run.", file: "repo:outputs/03_star3d/step2_r8/returned/run_provenance.tsv", q: "" }] },
      { t: "Reuse only identical runs",
        what: "For R8, 535 runs from the earlier cohort were reused only after their recorded identity (direction, both input sha256, STAR3D jar sha256, parameters, command) equalled the new job's. 35 new pairs were run.",
        why: "This saves recomputation without risk: a run is reused only if it is provably the run the new job would have made.",
        ex: [{ text: "Ledger: 570 total; 538 valid, 32 no alignment; 535 reused, 35 new.", file: "repo:outputs/03_star3d/step2_r8/returned/ledger.json", q: "" }] }
    ],
    checks: ["570/570 runs: result identity = job identity", "RETURN.sha256 covers every returned file", "0 technical failures"]
  },
  /* ------------------------------------------------------------------ STEP 4 */
  {
    id: "s4", group: "analysis", num: "4", title: "Compare Rfam with STAR3D: the analysis-ready tables", tag: "analysis-ready",
    summary: `STAR3D's mappings are translated through the crosswalk and compared with the frozen Rfam reference, nucleotide by nucleotide. The output tables (one row per nucleotide, per correspondence, per pair, per disagreement region) are the analysis-ready data that every result is computed from. They are hashed before any motif data is read.`,
    scripts: [
      ["repo:scripts/step4/s41_compare.py", ".venv/bin/python scripts/step4/s41_compare.py step2_r8"],
      ["repo:scripts/step4/s42_motifs.py", ".venv/bin/python scripts/step4/s42_motifs.py step2_r8"],
      ["repo:scripts/step4/s43_diagnostics.py", ".venv/bin/python scripts/step4/s43_diagnostics.py step2_r8"],
      ["repo:scripts/step4/s44_bgsu_context.py", ".venv/bin/python scripts/step4/s44_bgsu_context.py step2_r8"],
      ["repo:scripts/step4/s45_overall.py", ".venv/bin/python scripts/step4/s45_overall.py step2_r8"],
      ["repo:scripts/step4/s46_statistics.py", ".venv/bin/python scripts/step4/s46_statistics.py step2_r8"],
      ["repo:scripts/step4/audit_interim.py", ".venv/bin/python scripts/step4/audit_interim.py step2_r8"]
    ],
    inputs: [["repo:outputs/02_structure_preparation/snapshots/step2_r8/residue_crosswalk.tsv.gz", "Crosswalk"], ["repo:outputs/02_structure_preparation/snapshots/step2_r8/rfam_pair_reference.tsv.gz", "Frozen Rfam reference"], ["repo:outputs/03_star3d/step2_r8/returned/runs", "STAR3D mappings"], ["repo:outputs/01_inventory/family_tracks.jsonl.gz", "RF and SS_cons"]],
    outputs: [
      ["repo:outputs/04_comparison/step2_r8/residue_comparisons.tsv.gz", "THE core table: one row per nucleotide per side per pair, with Rfam and STAR3D counterparts and the outcome"],
      ["repo:outputs/04_comparison/step2_r8/alignment_edges.tsv.gz", "Every Rfam and STAR3D correspondence (edge), raw and assessable"],
      ["repo:outputs/04_comparison/step2_r8/run_outcomes.tsv", "Per pair: STAR3D status, RMSD, Step 4 status"],
      ["repo:outputs/04_comparison/step2_r8/pair_scores.tsv", "Per aligned pair: shared / Rfam-only / STAR3D-only edges, recovery and agreement"],
      ["repo:outputs/04_comparison/step2_r8/side_scores.tsv", "Per pair and side: outcome counts"],
      ["repo:outputs/04_comparison/step2_r8/regions.tsv", "Disagreement regions: runs of consecutive different-partner nucleotides"],
      ["repo:outputs/04_comparison/step2_r8/region_members.tsv.gz", "Nucleotides of every region"],
      ["repo:outputs/04_comparison/step2_r8/freeze_before_motifs.json", "sha256 of every table above, written before motif data is read"],
      ["repo:outputs/04_comparison/step2_r8/overall/overall_metric.json", "Headline metric with definitions and consistency checks"],
      ["repo:outputs/04_comparison/step2_r8/overall/pair_overall.tsv", "Per-pair outcome counts"],
      ["repo:outputs/04_comparison/step2_r8/overall/family_overall.tsv", "Per-family outcome counts"],
      ["repo:outputs/04_comparison/step2_r8/diagnostics/disagreement_diagnostics.tsv.gz", "Every different-partner nucleotide: offset, near a seed gap, pattern"],
      ["repo:outputs/04_comparison/step2_r8/motif/disagreement_observations.tsv", "Motif evidence at each disagreement (BGSU loop, Motif Atlas group, Rfam motif)"],
      ["repo:outputs/04_comparison/step2_r8/motif/bgsu_loop_context.tsv.gz", "BGSU loop context of every assessable nucleotide"],
      ["repo:outputs/04_comparison/step2_r8/statistics/statistics.tsv", "Every rate with bootstrap CI, family-balanced rate, leave-one-family-out range"],
      ["repo:outputs/04_comparison/step2_r8/audit/audit.json", "Independent audit questions Q1–Q8"]
    ],
    stats: [["Aligned pairs", "{{step3.status.valid_alignment}}"], ["Families aligned", "{{step4.aligned_families}}"], ["Assessable RNA A nucleotides", "{{step4.overall.denominator}}"], ["Differences", "{{step4.overall.differences}}"], ["Difference rate", "{{step4.overall.rate|pct}}"]],
    tasks: [
      { t: "Two definitions of 'correspondence'",
        what: "Rfam: two residues correspond if their seed rows have a nucleotide in the same column. STAR3D: a raw mapping line, resolved through the crosswalk (staged chain + residue → deposited unit).",
        why: "Both are taken literally from each method's output; nothing is re-aligned or re-interpreted, so differences are differences between the methods, not artefacts of the comparison.",
        ex: [{ text: "Every edge with method, both units, columns and assessability.", file: "repo:outputs/04_comparison/step2_r8/alignment_edges.tsv.gz", q: "RF00522" }] },
      { t: "Five outcomes per nucleotide",
        what: "For each RNA A nucleotide: same_partner, different_partner, rfam_only (STAR3D leaves it unmapped), star3d_only (it faces a seed gap), neither.",
        why: "A single 'agreement %' would hide the kind of difference. Keeping five outcomes separate shows whether STAR3D moves residues, drops them, or aligns what Rfam leaves in a gap.",
        ex: [{ text: "All nucleotides of the RF00522 pair with their outcome.", file: "repo:outputs/04_comparison/step2_r8/residue_comparisons.tsv.gz", q: "RF00522__" }] },
      { t: "Assessable = coordinates on both sides",
        what: "A nucleotide is assessable when it and every counterpart it is mapped to have coordinates in the staged structures (defined from Step 2 only, never from either method's output).",
        why: "A residue missing from the structure cannot be compared structurally, and STAR3D cannot align what it cannot see. Counting such residues would penalise STAR3D for missing data.",
        ex: [{ text: "Overall metric: unassessable observations are counted separately ({{step4.overall.unassessable_total}}), and 'neither' ({{step4.overall.neither}}) is excluded because it is not a difference.", file: "repo:outputs/04_comparison/step2_r8/overall/overall_metric.json", q: "" }] },
      { t: "Freeze the comparison before reading motifs",
        what: "freeze_before_motifs.json stores the sha256 of every comparison table; s42 refuses to run unless they still match.",
        why: "Motif annotations (BGSU loops, Motif Atlas, Rfam motifs) are used to describe where disagreements happen. Freezing first guarantees that motif data cannot shape the comparison itself.",
        ex: [{ text: "The freeze record.", file: "repo:outputs/04_comparison/step2_r8/freeze_before_motifs.json", q: "" }] },
      { t: "Describe why correspondences differ",
        what: "For each different-partner nucleotide: the offset along RNA B, whether a seed gap is within ±2 columns, and a pattern (global misregistration, register shift at a gap, isolated shift, loop rearrangement, other).",
        why: "These are descriptive patterns, not causes, but they show whether disagreements look like small register shifts next to gaps (typical of sequence-alignment placement) or large rearrangements.",
        ex: [{ text: "Of {{step4.overall.different_partner}} different-partner nucleotides, {{step4.offsets.1}} are shifted by +1 and {{step4.offsets.-1}} by −1 position along RNA B; {{step4.patterns.register_shift_at_gap}} fall in register shifts next to a seed gap.", file: "repo:outputs/04_comparison/step2_r8/diagnostics/disagreement_diagnostics.tsv.gz", q: "" }] },
      { t: "Uncertainty that respects pairs and families",
        what: "95% percentile intervals from 2,000 bootstrap resamples of whole pairs (seed 20261125); family-balanced rates; leave-one-family-out ranges; Mantel–Haenszel stratified by family for hairpin vs non-hairpin.",
        why: "All nucleotides of one pair are decided by one STAR3D run, so they are not independent; tRNA and 5S rRNA dominate. Resampling nucleotides would give intervals that are far too narrow.",
        ex: [{ text: "Every rate with its interval and LOFO range.", file: "repo:outputs/04_comparison/step2_r8/statistics/statistics.tsv", q: "" }] }
    ],
    checks: ["Every A observation has exactly one outcome", "Outcome partition sums to the total", "Family rows sum to the total", "Edge sets consistent (overall_metric.json → checks)"]
  },
  /* ------------------------------------------------------------------ STEP 5 */
  {
    id: "s5", group: "analysis", num: "5", title: "Study database and results browser", tag: "database",
    summary: `All tables from Steps 2–6 are loaded into one SQLite database (<code>rfamalign3d.sqlite</code>), and a per-pair results browser is generated from it. Every number in the report and on the public browser is a query on that database. You can query it read-only on the <a href="#/sql">SQL page</a>.`,
    scripts: [
      ["repo:scripts/step5/build_step5.py", ".venv/bin/python scripts/step5/build_step5.py step2_r8"],
      ["repo:scripts/step5/build_app.py", ".venv/bin/python scripts/step5/build_app.py step2_r8"],
      ["repo:scripts/step5/serve.py", "python3 scripts/step5/serve.py outputs/05_results/step2_r8/app 8770"]
    ],
    inputs: [["repo:outputs/04_comparison/step2_r8/residue_comparisons.tsv.gz", "Step 4 tables"], ["repo:outputs/06_audit/step2_r8/interactions_long.tsv.gz", "Step 6 tables"]],
    outputs: [
      ["repo:outputs/05_results/step2_r8/rfamalign3d.sqlite", "SQLite database: every table, with a provenance table of source file sha256"],
      ["repo:outputs/05_results/step2_r8/app", "Interactive results browser (single page + one JSON record per pair)"],
      ["repo:outputs/05_results/step2_r8/results_report.md", "Results summary; every number is a query"],
      ["repo:outputs/05_results/step2_r8/headline.json", "Headline numbers"],
      ["repo:outputs/05_results/step2_r8/basepair_preservation.json", "First interaction analysis (superseded by Step 6, kept for provenance)"],
      ["repo:outputs/05_results/step2_r8/candidate_corrections.tsv", "First region verdicts (withdrawn in Step 6, kept for provenance)"]
    ],
    stats: [],
    tasks: [
      { t: "One database, every number a query",
        what: "build_step5.py loads each table with its source file and sha256 into the provenance table; the report and browser are generated from SQL queries.",
        why: "Typing numbers into a report invites copy errors. If every number comes from a query on hashed tables, the report cannot drift from the data.",
        ex: [{ text: "Try the SQL page: SELECT * FROM provenance.", file: "repo:outputs/05_results/step2_r8/results_report.md", q: "" }] },
      { t: "Superseded analyses are kept, not deleted",
        what: "s52 (base-pair preservation using MC-Annotate only) and s53 (region verdicts with a distance veto) were the first interaction analyses. The Step 6 audit replaced them.",
        why: "s53 counted unmapped Rfam endpoints as STAR3D gains and let a distance measured in STAR3D's own superposition veto interaction evidence. Keeping the files lets anyone see what changed and why (docs/DECISIONS.md A4–A5).",
        ex: [{ text: "The withdrawn 221 vs 111 region verdicts.", file: "repo:outputs/05_results/step2_r8/candidate_corrections.json", q: "" }] }
    ],
    checks: ["verify.py: 6/6 checks pass", "35 tests pass"]
  },
  /* ------------------------------------------------------------------ STEP 6 */
  {
    id: "s6", group: "analysis", num: "6", title: "Independent annotation, interaction evidence and the correction case", tag: "audit",
    summary: `The audit step: origin checks reconciled key by key, base pairs annotated independently with FR3D, interaction preservation measured under three explicit definitions on a common eligible set, disagreement regions tiered by two annotators, one row-level correction proposed for RF00001, every claim tabulated, and the noncanonical attribution computed.`,
    scripts: [
      ["repo:scripts/step6/s61_origin_reconciliation.py", ".venv/bin/python scripts/step6/s61_origin_reconciliation.py"],
      ["repo:scripts/step6/s62_fr3d_annotate.py", ".venv/bin/python scripts/step6/s62_fr3d_annotate.py"],
      ["repo:scripts/step6/s63_interactions_regions.py", ".venv/bin/python scripts/step6/s63_interactions_regions.py"],
      ["repo:scripts/step6/s64_correction_case.py", ".venv/bin/python scripts/step6/s64_correction_case.py"],
      ["repo:scripts/step6/s65_figures.py", ".venv/bin/python scripts/step6/s65_figures.py"],
      ["repo:scripts/step6/s66_claims.py", ".venv/bin/python scripts/step6/s66_claims.py"],
      ["repo:scripts/step6/s67_noncanonical_attribution.py", ".venv/bin/python scripts/step6/s67_noncanonical_attribution.py"],
      ["repo:scripts/step6/rules.py", "(pure rule functions, unit-tested in tests/test_step6.py)"]
    ],
    inputs: [["repo:outputs/04_comparison/step2_r8/residue_comparisons.tsv.gz", "Step 4 outcomes"], ["repo:outputs/05_results/step2_r8/app", "Per-pair records (MC-Annotate pairs, counterparts)"]],
    outputs: [
      ["repo:outputs/06_audit/step2_r8/origin_check_reconciliation.tsv", "Every origin check with R7/R8 state and disposition"],
      ["repo:outputs/06_audit/step2_r8/fr3d", "FR3D base pairs per PDB entry + sha256 manifest"],
      ["repo:outputs/06_audit/step2_r8/interactions_long.tsv.gz", "One row per source base pair × direction × annotator with both methods' outcomes"],
      ["repo:outputs/06_audit/step2_r8/interaction_preservation_by_family.tsv", "Preservation by annotator, direction, scope, type, family, with bootstrap intervals"],
      ["repo:outputs/06_audit/step2_r8/region_support_audit.tsv", "One row per disagreement region with interaction tiers"],
      ["repo:outputs/06_audit/step2_r8/correction_case", "RF00001 original and proposed Stockholm, diffs, patch check, column support"],
      ["repo:outputs/06_audit/step2_r8/noncanonical_attribution", "How many inconsistencies involve noncanonical base pairs (s67)"],
      ["repo:outputs/06_audit/step2_r8/figures", "Manuscript figures"],
      ["repo:outputs/06_audit/step2_r8/claim_evidence.tsv", "Every headline claim: value, denominator, definition, source, status"]
    ],
    stats: [],
    tasks: [
      { t: "An annotator that STAR3D does not use",
        what: "FR3D (fr3d-python, pinned commit 288f98c) annotates every cohort chain from the deposited mmCIF, first model. MC-Annotate results are kept as a second view.",
        why: "MC-Annotate's pairs are STAR3D's own scoring input: STAR3D's loop alignment rewards matching them (LoopAlign.multi_pairing_align). Judging STAR3D only by MC-Annotate pairs would partly measure STAR3D against itself.",
        ex: [{ text: "FR3D base pairs of one entry (6VUH).", file: "repo:outputs/06_audit/step2_r8/fr3d/6VUH_basepair.txt", q: "" }] },
      { t: "Preservation on a common eligible set, three definitions",
        what: "A source base pair (u, v) is mapped by each alignment to (t, w). It is compared only when both endpoints are mapped to residues with coordinates under both methods. Preserved: A any pair at t–w; B same Leontis–Westhof class in mapped order (headline); C same class and identical bases.",
        why: "The earlier analysis counted pairs that one method left unmapped as losses for that method, which mixes coverage with accuracy. A common set compares like with like; coverage is reported separately.",
        ex: [{ text: "Every source pair with both methods' outcomes.", file: "repo:outputs/06_audit/step2_r8/interactions_long.tsv.gz", q: "RF00522" }] },
      { t: "Sequence-level bootstrap",
        what: "In addition to resampling pairs, sequences (seed rows) are resampled, a pair weighted by the product of its two sequences' multiplicities.",
        why: "One sequence recurs in up to 18 pairs. Resampling pairs treats those pairs as independent. Resampling sequences showed that the pooled noncanonical difference is not robust (CI spans zero) and that the effect is family specific: 5S rRNA favours STAR3D, tRNA favours Rfam.",
        ex: [{ text: "Preservation rates with both intervals, by family.", file: "repo:outputs/06_audit/step2_r8/interaction_preservation_by_family.tsv", q: "RF00001" }] },
      { t: "A row-level correction candidate",
        what: "Seed-row segments that STAR3D shifts the same way against most partners point to the row, not to a pair. For the RF00001 mycobacterial rows each residue is moved to the column chosen by ≥ 2/3 of partners; the proposal is tested without STAR3D using FR3D pairs of the other 5S rows.",
        why: "A pairwise disagreement cannot justify editing a seed alignment, because the seed is shared by all rows. A consistent shift against most partners, tested with independent annotation, can.",
        ex: [{ text: "The proposed edit as a diff of the Stockholm file.", file: "repo:outputs/06_audit/step2_r8/correction_case/RF00001.seed.proposed_core.diff", q: "" }] },
      { t: "Every claim with its evidence",
        what: "claim_evidence.tsv lists each headline claim with value, denominator, definition, source file and verification status, including withdrawn claims.",
        why: "A reader (or reviewer) can check any sentence of the paper against the file that produced it.",
        ex: [{ text: "The claims table.", file: "repo:outputs/06_audit/step2_r8/claim_evidence.tsv", q: "" }] }
    ],
    checks: ["Rules in rules.py unit-tested (tests/test_step6.py)", "FR3D outputs hashed (fr3d_manifest.tsv)"]
  }
  ],
  glossary: [
    ["Seed alignment", "The small, curated multiple sequence alignment Rfam builds each family's covariance model from."],
    ["Seed row", "One sequence of a seed alignment, identified as <accession>/<start>-<end>."],
    ["Ambiguity code", "IUPAC letter for a base that is not known exactly: N = any, R = A/G, Y = C/U, M = A/C, W = A/U, K = G/U, S = C/G, H/V/D/B = one of three. Seed rows containing one are kept and flagged but never matched exactly."],
    ["Explicit link", "#=GR <row> <PDB>_<chain>_SS: Rfam's statement that a seed row corresponds to a PDB chain."],
    ["Candidate interval", "The part of a PDB chain that matches a whole seed row exactly; ID <RFAM>__<PDB>_<chain>__<start>-<end>."],
    ["Whole-chain match", "The full deposited chain sequence (not only the interval) found exactly in an independent sequence record."],
    ["Independent record", "Not PDB-derived, same species, and either ≥ 50 nt longer than the chain or older than the structure."],
    ["provisional_origin", "Origin not established (e.g. not found, CCA, unknown residues). Not used, never called engineered."],
    ["Pair", "Two chains of one family with different sequences, species and PDB entries; one per sequence pair."],
    ["RNA A / RNA B", "Query / target of a pair. Query = member with the lexicographically smaller stable ID."],
    ["Crosswalk", "Table linking Rfam column ↔ ungapped position ↔ PDB residue ↔ staged STAR3D residue."],
    ["Staged file", "Single-chain legacy PDB file written for STAR3D, with a reversible conversion table."],
    ["Correspondence (edge)", "Two residues aligned to each other (same Rfam column, or a STAR3D mapping line)."],
    ["Outcome", "same_partner, different_partner, rfam_only, star3d_only or neither, for each RNA A nucleotide."],
    ["Assessable", "The nucleotide and every counterpart it is mapped to have coordinates."],
    ["Difference rate", "(different + Rfam only + STAR3D only) / assessable mapped nucleotides, RNA A view."],
    ["Disagreement region", "A run of consecutive different-partner nucleotides."],
    ["LW class", "Leontis–Westhof base-pair class, e.g. cWW (canonical), tHS, cSH."],
    ["Canonical / G·U / noncanonical", "cWW A–U or G–C / cWW G–U / every other LW class and cWW between other bases."],
    ["Common eligible set", "Base pairs whose both endpoints are mapped to residues with coordinates under both methods."],
    ["R7 / R8", "Policy revisions: R7 closed Step 2 with 39 open checks (cohort step2_final); R8 resolved them (cohort step2_r8)."]
  ]
};
