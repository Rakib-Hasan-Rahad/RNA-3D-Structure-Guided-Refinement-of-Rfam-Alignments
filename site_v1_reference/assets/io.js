/* Per-step file explanations, live previews ("peek") and flowcharts.
   Each file: { p: path, d: one-line description, why: why this step needs it (plain words),
                use: [how this step uses it], peek: {k, ...}, read: how to read the preview, next: which later step uses an output }
   peek kinds: table {where|q, cols, n} · grep {q, after, n} · lines {n} · tar {member, n} · tarlist {n} · dir · img · xlsx
   A peek may name another file in `p` (e.g. one example file inside a folder). */
(function () {
const SNAP = "repo:outputs/02_structure_preparation/snapshots/step2_r8/";
const PAIR = "RF00522__rf00522_6vuh_Au_1_33__vs__rf00522_7rex_Au_1_34";
const RUN = "repo:outputs/03_star3d/step2_r8/returned/runs/" + PAIR;
const PRE = "repo:outputs/03_star3d/step2_r8/returned/preprocess/rf00522_6vuh_au_1_33__A__990f56ed9ffd/";
const F = {
  seed: { p: "repo:inputs/rfam/15.1/Rfam.seed.gz", d: "Rfam 15.1 seed alignments, Stockholm format, all 4,227 families",
    peek: { k: "ranges", p: "repo:outputs/01_inventory/RF00522_raw_record.sto", ranges: [[1, 5], [101, 67]] },
    read: "One family record (RF00522, PreQ1 riboswitch). <b>#=GF</b> lines describe the family. Each other line is one <b>seed row</b>: its ID (<code>accession/start-end</code>) then the aligned sequence; '-' and '.' are gaps, so letters in the same column are aligned to each other. <b>#=GR &lt;row&gt; &lt;PDB&gt;_&lt;chain&gt;_SS</b> lines link a row to a PDB chain (here 2L1V_A, 3FU2_A, 3K1V_A, 3GCA_A, …). Such lines are rare: 383 in the whole 1.4-million-line file, in 74 families. Search the file for <code>_SS </code> to find them; Step 1 lists them all in row_pdb_links.tsv. <b>#=GC SS_cons</b> is the consensus secondary structure (&lt; &gt; = paired) and <b>#=GC RF</b> the reference (consensus) columns. (Shown: the RF00522 record, byte-identical to its lines inside Rfam.seed.gz; ~95 lines of literature references skipped. In the full Rfam.seed.gz, unzipped, this record starts at line 98,232; seed row URS000080E020_32630/1-34 is line 98,370 and its PDB link <code>3FU2_A_SS</code> is line 98,371. PDB-link lines are highlighted.)" },
  readme: { p: "repo:inputs/rfam/15.1/README", d: "Rfam 15.1 release README",
    peek: { k: "grep", q: "contains 4227", after: 2, n: 1 }, read: "The release states its own family count. Step 1 must find exactly this many families." },
  rfampdb: { p: "repo:inputs/rfam/15.1/Rfam.pdb.gz", d: "Rfam's family → PDB chain mapping (no header)",
    peek: { k: "grep", q: "\t1yhq\t", n: 3 },
    read: "Columns: <code>rfam_acc  pdb_id  chain  pdb_start  pdb_end  bit_score  evalue  cm_start  cm_end  colour</code>. Here PDB 1YHQ chain 9 scores against RF00001 (5S rRNA). This is Rfam's model hit, not a statement about which seed row the chain is." },
  pdbfull: { p: "repo:inputs/rfam/15.1/database_files/pdb_full_region.txt.gz", d: "Second Rfam family → PDB mapping (with is_significant flag)",
    peek: { k: "grep", q: "\t1yhq\t", n: 3 }, read: "Same idea as Rfam.pdb.gz plus a last column <code>is_significant</code>. The two files are not identical, so their union is searched." },
  seqres: { p: "repo:inputs/pdb/pdb_seqres.txt.gz", d: "Deposited sequence of every PDB chain (FASTA)",
    peek: { k: "grep", q: ">6vuh_a ", after: 1, n: 1 },
    read: "Header <code>&gt;pdbid_chain mol:na length:N  name</code>, then the full deposited sequence, including residues that are not visible in the 3D model. Here 6VUH chain A is the 33-nt PreQ1 riboswitch." },
  taxdump: { p: "repo:inputs/ncbi_taxonomy/taxdump.tar.gz", d: "NCBI Taxonomy snapshot (names.dmp, nodes.dmp, merged.dmp, …)",
    peek: { k: "tar", member: "nodes.dmp", n: 8 },
    read: "<code>nodes.dmp</code>: <code>taxid | parent taxid | rank | …</code>. Walking up the parents from a strain's taxid reaches its <b>species</b>; <code>merged.dmp</code> redirects old taxids. This is how two structures are checked to come from different species." },
  star3d: { p: "repo:inputs/software/STAR3D_v1.2.tar.gz", d: "STAR3D v1.2 as published by its authors (not redistributed)",
    peek: { k: "tarlist", n: 25 }, read: "The original package: Java sources and jar, scoring tables, and the bundled Linux programs MC-Annotate and RemovePseudoknots that STAR3D calls during preprocessing." },
  config: { p: "repo:config.yaml", d: "Pinned sources (URL + sha256) and the fixed analysis policy",
    peek: { k: "lines", n: 60 }, read: "<code>sources</code>: every file to download with its sha256. <code>reference</code>, <code>dataset</code>, <code>star3d</code>, <code>fr3d</code>: the rules, written on 2026-11-13 before any data was looked at." },
  policy: { p: "repo:outputs/02_structure_preparation/step2_policy.yaml", d: "Frozen Step 2 rules (policy v2.0) and dated revisions R1–R8",
    peek: { k: "grep", q: "independent_record:", after: 3, n: 1 },
    read: "The origin rule as written in the policy: a record counts only if it is not from the PDB, is the same species, and is ≥ 50 nt longer than the chain or older than the structure." },
  seedrows: { p: "repo:outputs/01_inventory/seed_rows.jsonl.gz", d: "Every seed row as one JSON line (Step 1)",
    peek: { k: "grep", q: "\"seed_row_id\": \"urs000080e32e_119072/1-33\"", n: 1, json: true },
    read: "One seed row of RF00522: the gapped row exactly as in the alignment, the ungapped sequence that is searched in PDB chains, its sha256, and flags (T, lowercase, non-ACGU)." },
  tracks: { p: "repo:outputs/01_inventory/family_tracks.jsonl.gz", d: "Per-family column tracks (SS_cons, RF, …) and #=GF fields",
    peek: { k: "grep", q: "\"family\": \"rf00522\"", n: 1, json: true },
    read: "<code>SS_cons</code> (consensus structure) and <code>RF</code> (consensus columns) for RF00522, one character per alignment column. Later steps use them to label every column as paired/unpaired and consensus/insert." },
  links: { p: "repo:outputs/01_inventory/row_pdb_links.tsv", d: "Explicit seed-row → PDB-chain links (Step 1)",
    peek: { k: "table", where: "family:RF00522", cols: ["family", "seed_row_id", "pdb_id", "chain_id", "raw_tag", "ungapped_length"], n: 6 },
    read: "Each row: Rfam says this seed row <i>is</i> this PDB chain (#=GR tag). RF00522 has 8 such linked rows." },
  leads: { p: "repo:outputs/01_inventory/pdb_leads.tsv", d: "PDB mentions without a usable chain (Step 1)", peek: { k: "table", n: 5 },
    read: "Free-text PDB IDs from family comments, and one row tag without a chain. Step 2 searches every nucleic-acid chain of these entries instead of guessing one." },
  intervals: { p: "stages:candidate_intervals.tsv", d: "Chain intervals that match a whole seed row (s01)",
    peek: { k: "table", where: "candidate_id:RF00522__6VUH_A__1-33", cols: ["candidate_id", "pdb_id", "auth_chain", "seqres_start", "seqres_end", "screening_status", "seed_row_id", "deposited_length"], n: 2 },
    read: "Candidate <code>RF00522__6VUH_A__1-33</code>: residues 1–33 of 6VUH chain A are exactly seed row URS000080E32E_119072/1-33." },
  screening: { p: "stages:interval_screening.tsv", d: "Intervals with entity, organism, method, resolution (s02)",
    peek: { k: "table", where: "candidate_id:RF00522__6VUH_A__1-33", cols: ["candidate_id", "entity_id", "label_asym_id", "source_names", "src_method", "screen_species_name", "superkingdom", "method", "resolution", "screen_observed_fraction"], n: 2 },
    read: "Who the RNA comes from (<code>source_names</code>, <code>screen_species_name</code>), its kingdom (decides the search route in s03), and how complete the model is." },
  seqev: { p: SNAP + "sequence_evidence.tsv", d: "Origin outcome per (sequence, species) check (s03)",
    peek: { k: "table", q: "74587d4e", cols: ["species_name", "deposited_length", "outcome", "families", "n_candidates", "whole_chain_evidence", "routes"], n: 2 },
    read: "The 6VUH sequence in <i>Caldanaerobacter subterraneus</i>: whole chain found in the genome assembly NC_003869.1." },
  chainreview: { p: SNAP + "chain_review.tsv", d: "Decision and reason for every candidate interval (s05)",
    peek: { k: "table", q: "RF00522__", cols: ["candidate_id", "species_name", "decision", "reason", "technical_status", "observed_fraction", "resolution"], n: 8 },
    read: "Every RF00522 candidate with its decision. Only <code>verified_natural</code> chains that are technically usable can be in a pair." },
  pairs: { p: SNAP + "pairs_to_run.tsv", d: "The selected pairs with staged files and commands (s05)",
    peek: { k: "table", where: "family:RF00522", cols: ["pair_id", "query_pdb_chain", "target_pdb_chain", "query_species", "target_species", "query_file", "query_sha256", "step3_align"], n: 2 },
    read: "One row per pair to align: the two chains (query = RNA A, target = RNA B), their species, the staged files with checksums and the exact STAR3D command." },
  crosswalk: { p: SNAP + "residue_crosswalk.tsv.gz", d: "Seed column ↔ PDB residue ↔ staged STAR3D residue",
    peek: { k: "table", where: "candidate_id:RF00522__6VUH_A__1-33", cols: ["rfam_column", "row_char", "ungapped_position", "auth_chain", "auth_seq_num", "comp_id", "observed", "staged_file", "staged_resid"], n: 6 },
    read: "Read across a row: alignment column 6 holds the row's 1st nucleotide (C), which is author residue A:1 in the PDB and residue 1 in the staged file STAR3D reads." },
  reference: { p: SNAP + "rfam_pair_reference.tsv.gz", d: "Rfam's correspondence for each pair, column by column",
    peek: { k: "table", where: "pair_id:" + PAIR, cols: ["rfam_column", "rf_class", "query_char", "target_char", "query_residue", "target_residue", "query_has_coords", "target_has_coords"], n: 8 },
    read: "Column by column: which residue of RNA A Rfam aligns with which residue of RNA B. A '-' means a gap in that row." },
  staged: { p: SNAP + "inputs_star3d", d: "Single-chain PDB files STAR3D reads, with conversion tables",
    peek: { k: "lines", p: SNAP + "inputs_star3d/rf00522_6vuh_Au_1_33.pdb", n: 14 },
    read: "Legacy fixed-column PDB format: one ATOM line per atom with residue name, chain, residue number and x, y, z coordinates. Only the verified interval of one chain is kept." },
  aln: { p: RUN + "/out/" + PAIR + "__forward.aln", d: "STAR3D's raw output for one pair",
    peek: { k: "lines", n: 30 }, read: "Header with parameters, number of aligned nucleotides and RMSD; then one line per aligned pair of residues, <code>A:8&lt;-&gt;A:10</code> = residue 8 of RNA A is aligned to residue 10 of RNA B." },
  rescomp: { p: "repo:outputs/04_comparison/step2_r8/residue_comparisons.tsv.gz", d: "One row per nucleotide per side per pair (Step 4)",
    peek: { k: "table", where: "pair_id:" + PAIR, cols: ["side", "ungapped_position", "nucleotide", "rfam_column", "ss_context", "category", "rfam_partner", "star3d_partner"], n: 10 },
    read: "For each nucleotide: its partner under Rfam, its partner under STAR3D and the outcome. Rows 8–10 show STAR3D pairing them two positions further along RNA B (different_partner)." },
  mmcif: { p: "stages:examples/mmcif/6VUH.cif.gz", d: "Example deposited structure (mmCIF) for 6VUH",
    peek: { k: "grep", q: "_pdbx_poly_seq_scheme.hetero", after: 8, n: 1 },
    read: "<code>_pdbx_poly_seq_scheme</code> lists every residue of the deposited chain: label number, residue name, author number and whether it is observed. Later in the file, <code>_atom_site</code> holds the coordinates. (Example copy; the pipeline downloads each entry from RCSB once and checks its sha256.)" },
  pairjson: { p: "repo:outputs/05_results/step2_r8/app/data/pairs/" + PAIR + "/pair.json", d: "Per-pair record used by the browser and Step 6",
    peek: { k: "lines", n: 40 }, read: "Both RNAs' residues, each alignment's counterpart for every residue, C1′ distances in STAR3D's superposition and MC-Annotate base pairs." }
};
const T = (base, over) => Object.assign({}, base, over || {});

window.IO = {
  s0: {
    inputs: [
      T(F.config, { why: "It is both the shopping list and the rulebook. It says exactly which files to download, by URL and checksum, and which analysis rules apply. Without it, two runs could silently use different Rfam releases or different settings.", use: ["fetch_sources.py reads <code>sources</code> and downloads or copies each file, refusing any file whose sha256 differs.", "Every later script reads its rules from here (reference = seed only, natural sequences only, STAR3D defaults, FR3D commit)."] }),
      { p: "repo:env/Dockerfile.star3d", d: "Recipe for the STAR3D runtime image", why: "STAR3D is Java 8 software that calls two small Linux x86-64 programs. A Mac (or a newer Linux) cannot run them as they are, so we build a small Linux box with exactly the right Java.", use: ["<code>docker build</code> creates the image <code>star3d-runtime:1</code>.", "check_env.py runs a smoke test inside it."], peek: { k: "lines", n: 30 }, read: "Ubuntu 22.04 base, OpenJDK 8, forced to the linux/amd64 platform." },
      { p: "repo:requirements.txt", d: "Pinned Python packages", why: "The scripts need specific libraries: gemmi reads mmCIF structures, fr3d-python annotates base pairs, openpyxl writes the workbooks. Pinning versions keeps results identical on a rerun.", use: ["setup.sh installs them into the project's virtual environment; check_env.py checks each version."], peek: { k: "lines", n: 30 }, read: "One package per line with its exact version (FR3D pinned to a git commit)." }
    ],
    outputs: [
      T(F.seed, { why: "This is the object being evaluated: Rfam's curated seed alignments. Every 'Rfam correspondence' in the study comes from these rows.", next: "Step 1 parses it; Step 6 edits one family (RF00001) as a correction proposal." }),
      T(F.rfampdb, { why: "Tells us which PDB chains Rfam's models recognise for each family, even when the seed row itself has no PDB tag.", next: "Step 2.1 uses it to find candidate chains." }),
      T(F.pdbfull, { why: "A second, larger mapping file from the same Rfam release. Using both avoids missing chains listed in only one of them.", next: "Step 2.1." }),
      T(F.readme, { why: "Gives the official family count, used as an independent check that the parser did not lose families.", next: "Step 1 check." }),
      T(F.seqres, { why: "The full sequence of every chain in the PDB in one file. It makes it possible to search all structures for each seed row without downloading thousands of structure files first.", next: "Step 2.1 screening." }),
      T(F.taxdump, { why: "Structures name their organism by an NCBI taxon ID, often a strain. The taxonomy tree converts any taxon to its species, so we can require two different species in a pair.", next: "Steps 2.2 and 2.5." }),
      T(F.star3d, { why: "The structural aligner being compared with Rfam. The published version is used unchanged.", next: "Step 3." }),
      { p: "repo:logs/sources_manifest.tsv", d: "Record of every file obtained", peek: { k: "table", n: 6 }, read: "URL, local path, how it was obtained, size, sha256 and time for each pinned file.", next: "Proof of which bytes went in." },
      { p: "repo:logs/environment.md", d: "Environment check report", peek: { k: "lines", n: 40 }, read: "Every package, input checksum and the STAR3D smoke test, each PASS/FAIL." }
    ],
    flow: [["Read config.yaml", "URLs + sha256 of every source"], ["Download or copy each file", "temp file → verify sha256 → move into inputs/"], ["Build Docker image", "Ubuntu 22.04 + Java 8 for STAR3D"], ["Check environment", "packages, checksums, STAR3D smoke test"]],
    product: "Pinned raw data: Rfam 15.1 seed ({{step1.families}} families), Rfam→PDB mappings, PDB sequences, NCBI taxonomy, STAR3D v1.2"
  },
  s1: {
    inputs: [
      T(F.seed, { why: "The raw seed alignments are one large text file. To work with single rows (search them in PDB chains, read their columns later) they must first be split into clean, checkable records.", use: ["Each family record is read line by line; sequence rows, #=GR, #=GC and #=GF lines are separated.", "Each row's gaps are removed to get the sequence that will be searched in the PDB.", "<code>#=GR &lt;row&gt; &lt;PDB&gt;_&lt;chain&gt;_SS</code> lines become explicit links."] }),
      T(F.readme, { why: "A parser that silently skips a malformed family would shrink the study without anyone noticing. Comparing with the release's own count catches that.", use: ["Count of parsed families must equal 4,227 (gate in validation.json)."] })
    ],
    outputs: [
      { p: "repo:outputs/01_inventory/families.tsv", d: "One row per family", peek: { k: "table", where: "family:RF00522", n: 2 }, read: "RF00522: alignment width 70, 43 seed rows, 8 rows linked to PDB chains.", next: "Step 2 (family list, status)." },
      T(F.seedrows, { next: "Step 2.1: each ungapped row is searched in PDB chains." }),
      T(F.tracks, { next: "Steps 2.6 and 4: column classes (consensus/insert, paired/unpaired)." }),
      T(F.links, { next: "Step 2.1: first source of candidate chains." }),
      T(F.leads, { next: "Step 2.1: searched as candidates." }),
      { p: "repo:outputs/01_inventory/validation.json", d: "Integrity checks", peek: { k: "lines", n: 40 }, read: "Every check (true = passed) and release-wide counts such as the alphabet of all seed rows." },
      { p: "repo:outputs/01_inventory/rfam15.1_step1_inventory.xlsx", d: "Browsing workbook", peek: { k: "xlsx" }, read: "Same content as the TSVs, for opening in Excel." },
      { p: "repo:outputs/01_inventory/RF00522_raw_record.sto", d: "Raw RF00522 record", peek: { k: "lines", n: 25 }, read: "The family record exactly as in the release, used by the independent check." },
      { p: "repo:outputs/01_inventory/rf00522_independent_check.json", d: "Independent re-count", peek: { k: "lines", n: 30 }, read: "Counts from a separate, simple script, compared with the parser." }
    ],
    flow: [["Split Rfam.seed.gz into 4,227 family records", "checked against the README count"], ["Store every row: gapped, ungapped, sha256, flags", "{{step1.seed_rows}} rows"], ["Store column tracks per family", "SS_cons, RF, …"], ["Extract explicit #=GR row→chain links", "{{step1.links}} links in {{step1.families_with_link}} families"], ["Keep other PDB mentions as leads", "{{step1.leads}} leads"], ["Validate", "19/19 gates pass"]],
    product: "{{step1.seed_rows}} seed rows of {{step1.families}} families; {{step1.links}} explicit PDB links; {{step1.leads}} leads"
  },
  s21: {
    inputs: [
      T(F.links, { why: "These are the chains Rfam itself tags to seed rows: the most direct starting point.", use: ["The tagged chain becomes a candidate for its family."] }),
      T(F.leads, { why: "A family comment may name a structure without saying which chain. We must not lose it, but we must not guess either.", use: ["Every nucleic-acid chain of the named entry is screened."] }),
      T(F.rfampdb, { why: "Most seed rows that have a structure are <b>not</b> tagged. Rfam's model hits find those chains.", use: ["Each mapping row adds its chain as a candidate for that family (numbering in the file is not trusted; only the sequence match decides)."] }),
      T(F.pdbfull, { why: "Covers chains missing from Rfam.pdb.gz, so the union is complete.", use: ["Same as Rfam.pdb.gz; the is_significant flag is recorded."] }),
      T(F.seqres, { why: "To ask 'does this chain contain this seed row exactly?' we need each chain's full deposited sequence.", use: ["For each candidate chain, every seed row of its family is searched as an exact substring (modified residues as their parent base)."] }),
      T(F.seedrows, { why: "Provides the ungapped sequence of every seed row: the thing we search for.", use: ["Each row's ungapped sequence (upper case) is the search string."] })
    ],
    outputs: [
      { p: "stages:discovery_evidence.tsv", d: "Every evidence record", peek: { k: "table", q: "1YHQ\t9", n: 5 }, read: "Why a chain became a candidate: tag, lead or mapping file row.", next: "Audit trail." },
      { p: "stages:candidate_chains.tsv", d: "Every candidate chain and its screening result", peek: { k: "table", q: "1C2X", cols: ["family", "pdb_id", "auth_chain", "sources", "seqres_length", "seqres_name", "n_intervals", "screening"], n: 4 }, read: "1C2X chain C is a 5S rRNA, but no RF00001 seed row occurs in it exactly (one nucleotide differs), so <code>no_exact_seed_match</code>.", next: "Only exact matches continue." },
      T(F.intervals, { next: "Steps 2.2–2.5 review each interval." }),
      { p: "stages:family_discovery.tsv", d: "Discovery status of every family", peek: { k: "table", where: "family:RF00522", n: 2 }, read: "How many evidence records, candidate entries and exact-match chains each family has.", next: "Step 2.7 family outcome." }
    ],
    flow: [["Collect evidence for all 4,227 families", "{{stages.evidence_records}} records (tags, leads, mappings)"], ["List candidate chains", "{{stages.candidate_chains}} chains in {{stages.candidate_entries}} PDB entries"], ["Search every seed row exactly in each chain", "whole ungapped row, contiguous"], ["Group matches into intervals; decide the row", "{{stages.candidate_intervals}} intervals"]],
    product: "{{stages.candidate_intervals}} chain intervals that contain a whole seed row exactly"
  },
  s22: {
    inputs: [
      T(F.intervals, { why: "These are the only chains worth describing further: they contain a seed row exactly.", use: ["For each interval's PDB entry, metadata and the RNA's organism are looked up."] }),
      { p: "stages:examples/rcsb/6VUH_entry.json", d: "RCSB entry metadata (example: 6VUH)", why: "Method, resolution, dates and source organism are needed to rank structures and to know the species, without opening every structure file yet.", use: ["Queried from RCSB GraphQL for every candidate entry (cached); used for screening and ranking only, the mmCIF is checked later."], peek: { k: "lines", n: 45 }, read: "6VUH: X-ray, 1.999 Å, deposited 2020-02-15; the RNA entity's sequence and source organism." },
      { p: "stages:examples/rcsb/holdings_removed.json", d: "Obsolete (removed) PDB entries", why: "A removed entry may have been replaced by a different model; we record this and never swap in the replacement.", use: ["Status column of entry_metadata.tsv."], peek: { k: "lines", n: 20 }, read: "8Q4F was removed and replaced by 9MKK." },
      T(F.taxdump, { why: "Converts the organism's taxon ID (often a strain) to its species.", use: ["Species = the ancestor at rank 'species'; merged IDs followed; placeholder taxa (synthetic construct, metagenome) never count as a species."] })
    ],
    outputs: [
      { p: "stages:entry_metadata.tsv", d: "Metadata of every candidate entry", peek: { k: "table", where: "pdb_id:6VUH", n: 2 }, read: "Status, method, resolution, models and dates of 6VUH.", next: "Ranking in Step 2.5." },
      T(F.screening, { next: "Steps 2.3 (search route) and 2.5." }),
      { p: SNAP + "yield_by_family.tsv", d: "Possible different-species pairs per family", peek: { k: "table", where: "family:RF00522", n: 2 }, read: "How many distinct sequences and how many different-species sequence pairs RF00522 could give.", next: "Skip chains with no possible partner." },
      { p: "stages:possible_partner.json", d: "Can each candidate have a partner?", peek: { k: "lines", n: 12 }, read: "true = there is at least one other sequence of another species in the family." }
    ],
    flow: [["Look up each entry at RCSB", "{{stages.entry_metadata}} entries: method, resolution, status"], ["Find the RNA's organism", "entity source records, not the expression host"], ["Resolve species with NCBI taxonomy", "strain → species; placeholders unresolved"], ["Early yield check", "drop chains that can never be in a different-species pair"]],
    product: "Every interval annotated with species, method and resolution; chains without a possible partner set aside"
  },
  s23: {
    inputs: [
      T(F.screening, { why: "Says which sequence and which species to check, and the kingdom, which decides where to search (genome assembly for bacteria/archaea, BLAST otherwise).", use: ["Checks are grouped by (full deposited sequence, species), so each is searched once even if many chains share it."] }),
      T(F.policy, { why: "The origin rule must be fixed before searching, so the outcome cannot be tuned. In simple words: the chain counts as natural only if the same species' DNA or RNA record, made independently of the structure, contains the whole chain.", use: ["Each hit is accepted or rejected by these exact criteria (independent record, same species, whole chain, exact match)."] }),
      { p: "repo:cache/blast/4932_bfa537acff994510.xml", d: "Example NCBI BLAST result (yeast)", why: "BLAST is how candidate records are found for eukaryotes and viruses. It only proposes records; the decision is made by exact string search of each fetched record.", use: ["Every full-length 100% identical hit is re-fetched and checked exactly, then the independence rule is applied."], peek: { k: "grep", q: "<hit_def>", n: 6 },
        read: "The first hit is X00843, 'Yeast mitochondrial transfer RNA(f)-Met sequence', an old independent record (accepted). The second, 'Chain t … pdb|9HM0|t', is a copy of a PDB chain (rejected as pdb_derived_record)." }
    ],
    outputs: [
      T(F.seqev, { next: "Step 2.5 decides each chain's origin from this." }),
      { p: "repo:cache/origin", d: "Full evidence per check (JSON)", peek: { k: "lines", p: "repo:cache/origin/a531778a4504c81807d9_9986.json", n: 70 }, read: "Rabbit 5S rRNA: every exact whole-chain hit is listed with <code>independence_basis</code>. Here they are a 'PREDICTED' record of the same length made after the structure, and PDB chains, so none is independent and the outcome is <code>not_found</code>.", next: "Audit; Step 6.1 reconciliation." },
      { p: "repo:cache/blast", d: "BLAST XML and job IDs", peek: { k: "dir" }, read: "One XML per species batch, plus the NCBI job ID (rid.json) so a queued search can be resumed." },
      { p: "repo:outputs/06_audit/step2_r8/origin_check_reconciliation.tsv", d: "Every check with R7/R8 state (Step 6 audit)", peek: { k: "table", q: "a531778a", cols: ["species", "deposited_length", "ncbi_outcome_now", "supporting_records", "independence_basis", "disposition"], n: 4 }, read: "The same 119-nt 5S sequence: verified in human (X51545.1) and mouse (AC140552.3), not in rabbit." }
    ],
    flow: [["Group chains into checks", "{{origin.keys_current}} (sequence, species) checks"], ["Bacteria/Archaea: search genome assemblies locally", "exact match, both strands"], ["Others: BLAST in the species' records", "candidate records only"], ["Confirm each hit by exact string search", "fetched record ±60 nt"], ["Apply the independence rule", "not PDB; same species; ≥50 nt longer or older"], ["R8: finish stalled searches", "poll queued jobs; megablast for 5 species"]],
    product: "{{origin.outcomes.whole_chain_found}} of {{origin.keys_current}} checks with an independent whole-chain record"
  },
  s23b: {
    inputs: [{ p: "repo:outputs/02_structure_preparation/exact_local_exchange/pending_checks.tsv", d: "Checks still open, with the full sequence", why: "These were the checks NCBI BLAST had not finished. Searching them a second way, without BLAST, can resolve them and independently confirms the method.", use: ["For each check the full deposited sequence is searched exactly in the species' downloaded assemblies and transcripts."], peek: { k: "table", cols: ["check_id", "species_name", "kingdom", "families", "n_candidates", "deposited_sequence"], n: 5 }, read: "Check ID = first 20 characters of the sequence sha256 + species taxon; the sequence is searched as is (U→T)." }],
    outputs: [
      { p: "repo:outputs/02_structure_preparation/exact_local_exchange/import_ledger.tsv", d: "What each local result added", peek: { k: "table", n: 6 }, read: "Outcome of the local search, whether each hit was re-confirmed at NCBI, and whether it resolves the check.", next: "cache/origin_exact_local → Step 2.5." },
      { p: "repo:cache/origin_exact_local", d: "Re-confirmed local evidence", peek: { k: "dir" }, read: "Same format as cache/origin; kept side by side, never overwriting NCBI evidence." },
      { p: "repo:outputs/verification_archive", d: "Archive of the search run", peek: { k: "dir" }, read: "Logs, the script used, reference manifests and COLLECT.sha256." }
    ],
    flow: [["Export open checks", "pending_checks.tsv"], ["Download assemblies/transcripts per species", "versioned NCBI records"], ["Exact search of the full chain", "no BLAST"], ["Re-confirm each hit at NCBI", "same independence rule"], ["Import as extra evidence", "never overwrites NCBI evidence"]],
    product: "Open checks resolved by a second, BLAST-free route (e.g. tobacco 5S rRNA found in NC_134091.1)"
  },
  s24: {
    inputs: [
      T(F.screening, { why: "Lists which intervals of which entries must be checked in the real structure file.", use: ["For each entry, the mmCIF is parsed once and every interval in it is reviewed."] }),
      T(F.mmcif, { why: "The mmCIF is the primary record of a structure. The seed-row match was found on a derived sequence file, so it must be confirmed here; the file also says which residues have coordinates and what chemistry each residue is.", use: ["Confirm the interval sequence (with modified residues read as their parent base).", "First model, first conformer; record observed residues and the six backbone atoms STAR3D needs.", "Read source records and construct notes (mutation, engineered)."] }),
      { p: "repo:cache/ccd", d: "Chemical Component Dictionary entries for modified residues", why: "Many tRNAs contain modified nucleotides. To compare a modified chain with a seed row, we need the normal base each modification comes from, as declared by the wwPDB.", use: ["When the structure file does not declare the parent, it is taken from the CCD (revision R2)."], peek: { k: "lines", p: "repo:cache/ccd/23G.json", n: 10 }, read: "Component 23G is a modified G: parent = G." },
      { p: SNAP + "structures.tsv", d: "Every entry used, with mmCIF checksum", why: "Records exactly which version of each structure was used.", use: ["mmCIF sha256, revision and dates per entry."], peek: { k: "table", where: "pdb_id:6VUH", cols: ["pdb_id", "mmcif_sha256", "method", "resolution", "revision", "revision_date", "models", "title"], n: 2 }, read: "6VUH revision 1.4, one model, with the sha256 of the file that was parsed." }
    ],
    outputs: [
      { p: "stages:examples/mmcif_parsed/6VUH.json.gz", d: "Parsed summary of one entry (example)", peek: { k: "lines", n: 30 }, read: "Everything later stages need from the structure, cached so it is parsed only once.", next: "Step 2.5 chain review." },
      { p: "stages:wildcard_rescreen.tsv", d: "Chains re-screened with resolved parents", peek: { k: "table", n: 5, cols: ["candidate_id", "screening_status", "row_basis", "seed_row_id", "origin"] }, read: "Chains that matched only once modified residues were read as their parent base." },
      { p: "stages:validation_sample.tsv", d: "10 candidates re-checked on the mmCIF", peek: { k: "table", n: 10 }, read: "reproduced = True for all ten." }
    ],
    flow: [["Download and parse each mmCIF once", "first model, first conformer"], ["Resolve modified residues to parents", "entry → entity → gemmi → CCD"], ["Confirm the seed-row match on the mmCIF", "exact, whole row"], ["Check coordinates", "observed residues, 6 backbone atoms"], ["Technical status", "ready / coverage flags / unusable"]],
    product: "Seed-row matches confirmed on the structures; technical status of every chain"
  },
  s25: {
    inputs: [
      T(F.seqev, { why: "Gives the natural-origin outcome for each chain's sequence and species.", use: ["Turned into a decision per chain: verified_natural or provisional (with reason)."] }),
      T(F.screening, { why: "Provides species, coverage and resolution, needed for pair rules and ranking.", use: ["Different-species test and ranking keys."] }),
      T(F.policy, { peek: { k: "grep", q: "ranking:", after: 5, n: 1 }, read: "The ranking order, fixed before selection: completeness first, then resolution, then a stable ID.", why: "Pair rules and the ranking must be fixed in advance so the choice of structures cannot depend on the result.", use: ["Eligibility: same family; both natural and usable; different sequences, species and PDB entries.", "Ranking of all structure combinations for each sequence pair."] }),
      { p: "repo:cache/review", d: "Cached chain review per candidate", why: "Collects, for one chain, every fact from s02–s04 in one place so the decision can be made and re-made quickly.", use: ["One JSON per candidate; invalidated when its evidence changes."], peek: { k: "lines", p: "repo:cache/review/RF00522__6VUH_A__1-33.json", n: 40 }, read: "6VUH chain A: interval 1–33, all observed, 32 of 33 residues with all six backbone atoms, PreQ1 riboswitch, natural source." }
    ],
    outputs: [
      T(F.chainreview, { next: "Pairs are formed from the verified, usable chains." }),
      { p: SNAP + "pair_candidates.tsv", d: "Every structure combination considered", peek: { k: "table", q: "74587d4e|ece479b5", n: 6, cols: ["seq_pair", "combo", "status", "key", "upper_bound"] }, read: "For the RF00522 sequence pair, 30 structure combinations exist; 6VUH_A + 7REX_A ranks first and is selected, the rest cannot outrank it.", next: "Audit of the selection." },
      T(F.pairs, { next: "Steps 2.6 and 3." }),
      { p: SNAP + "selection_state.json", d: "Selection progress per family", peek: { k: "lines", n: 25 }, read: "Pairs selected and pending sequence pairs per family." }
    ],
    flow: [["Decide each chain", "{{chain_review.rows}} intervals → {{chain_review.decisions.verified_natural}} verified natural"], ["Form eligible pairs", "same family; different sequence, species, entry"], ["One pair per sequence pair", "{{funnel.pairs.0.1}} combinations ranked"], ["Branch-and-bound selection", "check every combination that could still win"], ["Fix direction", "query = smaller stable ID"]],
    product: "{{pairs.n}} selected pairs ({{pairs.chains}} chains, {{pairs.species}} species)"
  },
  s26: {
    inputs: [
      T(F.pairs, { why: "Lists exactly which chains must be prepared for STAR3D.", use: ["Each chain of each pair is staged once (138 files)."] }),
      T(F.mmcif, { why: "The staged files are written from the verified coordinates in the mmCIF.", use: ["The verified interval of the chain is written to a legacy PDB file; chain IDs longer than one character get the alias 'A'."] }),
      T(F.tracks, { why: "To describe each alignment column (consensus or insert; paired or unpaired in SS_cons) in the reference and crosswalk.", use: ["RF and SS_cons characters are copied onto every column."] }),
      T(F.seedrows, { why: "The gapped seed rows define Rfam's correspondence: two residues in the same column are aligned.", use: ["Both rows of each pair are walked column by column to build the frozen Rfam reference."] })
    ],
    outputs: [
      T(F.staged, { next: "Step 3: STAR3D reads these files." }),
      { p: SNAP + "inputs_star3d/rf00522_6vuh_Au_1_33.conversion.tsv", d: "Conversion table of one staged file", peek: { k: "table", n: 5 }, read: "How each staged residue maps back to the deposited chain (chain alias, author number, insertion code)." },
      T(F.crosswalk, { next: "Step 4 translates STAR3D output through it." }),
      T(F.reference, { next: "Step 4 compares STAR3D against it." })
    ],
    flow: [["Write single-chain PDB files", "{{staged_files}} files, reversible conversion tables"], ["Build the residue crosswalk", "{{crosswalk_rows}} nucleotides"], ["Freeze Rfam's correspondence per pair", "{{reference_rows}} pair × column rows"], ["Round-trip check", "every staged residue read back as STAR3D would"]],
    product: "{{staged_files}} STAR3D-ready files, a {{crosswalk_rows}}-row crosswalk and the frozen Rfam reference"
  },
  s27: {
    inputs: [
      T(F.pairs, { why: "The selection that must be checked and frozen.", use: ["Every pair is checked against all rules (gates)."] }),
      T(F.chainreview, { why: "Needed to give every family an outcome and to check the selection.", use: ["Family outcome = summary of its chains' decisions."] }),
      { p: "repo:outputs/02_structure_preparation/snapshots/step2_final/pairs_to_run.tsv", d: "Previous cohort (R7)", why: "When the cohort was updated (R8), comparing with the previous one shows which pairs are new and which STAR3D runs can be reused.", use: ["reconcile.py matches pairs by family + sequence pair."], peek: { k: "table", n: 3, cols: ["pair_id", "family", "query_pdb_chain", "target_pdb_chain"] }, read: "The 535 pairs of the earlier cohort." }
    ],
    outputs: [
      { p: SNAP + "family_status.tsv", d: "Outcome of all 4,227 families", peek: { k: "table", where: "family:RF00522", cols: ["family", "family_id", "outcome", "candidate_chains", "verified_natural", "pairs_to_run", "principal_reasons"], n: 2 }, read: "RF00522: eligible pairs selected (1 pair).", next: "Funnel and paper." },
      { p: SNAP + "validation_report.md", d: "Ten acceptance gates", peek: { k: "lines", n: 20 }, read: "Every gate PASS." },
      { p: SNAP + "snapshot_manifest.tsv", d: "sha256 of every snapshot file", peek: { k: "table", n: 5 }, read: "Every frozen file with its checksum; verify.py re-checks them.", next: "Steps 3–6 read only this snapshot." },
      { p: "repo:outputs/reconciliation/step2_final__to__step2_r8/pair_reconciliation.tsv", d: "R7 → R8 pair comparison", peek: { k: "table", n: 5 }, read: "Each pair: added / unchanged and whether its STAR3D run can be reused." },
      { p: SNAP + "SQARMA_Step_2_STAR3D_inputs.xlsx", d: "Step 2 workbook", peek: { k: "xlsx" }, read: "Family_status, Structures, Chain_review, Pairs_to_run, Yield_by_family." }
    ],
    flow: [["Family outcome for all 4,227", "6 outcome classes"], ["Ten acceptance gates", "10/10 PASS"], ["Freeze snapshot step2_r8", "read-only + sha256 manifest"], ["Reconcile with previous cohort", "535 unchanged, 35 added"]],
    product: "Frozen cohort step2_r8: {{pairs.n}} pairs, {{pairs.chains}} chains, {{family_outcomes.eligible_pairs_selected}} families"
  },
  s3: {
    inputs: [
      T(F.pairs, { why: "Defines every job: the two files, the direction and the exact command.", use: ["build_jobs.py turns each row into one job in step3_jobs.tsv and packs the files into a bundle."] }),
      T(F.staged, { why: "STAR3D can only read these single-chain legacy PDB files.", use: ["Copied into each job's private STAR3D folder; checksums verified before running."] }),
      T(F.star3d, { why: "The aligner itself, unchanged.", use: ["Unpacked once as a read-only template; each job gets a fresh copy."] })
    ],
    outputs: [
      { p: "repo:outputs/03_star3d/step2_r8/step3_jobs.tsv", d: "One row per job", peek: { k: "table", where: "pair_id:" + PAIR, cols: ["pair_id", "direction", "a_file", "a_sha256", "b_file", "b_sha256"], n: 2 }, read: "The RF00522 job: direction A→B and both input checksums.", next: "Run identity check." },
      T(F.aln, { next: "Step 4 reads every mapping line." }),
      { p: RUN + "/result.json", d: "Run record (identity, outputs, parse check)", peek: { k: "lines", n: 45 }, read: "The exact command, input checksums, STAR3D jar checksum, status and the parse check (declared 32 = parsed 32, one-to-one)." },
      { p: PRE + "STAR3D_struct_info/rf00522_6vuh_au_1_33.mca", d: "MC-Annotate output from STAR3D preprocessing", peek: { k: "grep", q: "base-pairs", after: 10, n: 1 }, read: "Base pairs MC-Annotate finds in 6VUH chain A. STAR3D uses these to score its alignment, which is why Step 6 adds the independent annotator FR3D." },
      { p: "repo:outputs/03_star3d/step2_r8/returned/run_provenance.tsv", d: "Where each run executed", peek: { k: "table", n: 5 }, read: "Reused or new, native Linux or Docker, identity check." },
      { p: "repo:outputs/03_star3d/step2_r8/returned/ledger.json", d: "Run counts", peek: { k: "lines", n: 15 }, read: "570 runs: 538 valid alignments, 32 no alignment." }
    ],
    flow: [["Build job list + bundle", "{{step3.runs}} jobs"], ["Per job: fresh STAR3D folder", "inputs verified by sha256"], ["Preprocess each chain", "MC-Annotate, base-pair tables"], ["Align (defaults, one forward run)", "mapping + RMSD + superposition"], ["Parse and check output", "declared = parsed, one-to-one"], ["Assemble returns", "reuse only identical runs; RETURN.sha256"]],
    product: "{{step3.status.valid_alignment}} STAR3D alignments ({{step3.status.no_alignment}} pairs: no similar stacks)"
  },
  s4: {
    inputs: [
      T(F.aln, { why: "STAR3D's answer: which residue of RNA A it aligns to which residue of RNA B.", use: ["Each mapping line becomes one STAR3D correspondence."] }),
      T(F.crosswalk, { why: "STAR3D talks in staged residue numbers, Rfam in alignment columns. The crosswalk translates both into the same residue IDs.", use: ["Staged residue → deposited unit ID; seed column → unit ID."] }),
      T(F.reference, { why: "Rfam's answer for the same pair, frozen before STAR3D ran.", use: ["Each residue pair sharing a column becomes one Rfam correspondence."] }),
      T(F.tracks, { why: "To report where differences happen (consensus or insert columns, paired or unpaired).", use: ["Column context attached to every nucleotide."] }),
      { p: "repo:cache/bgsu", d: "BGSU RNA 3D Hub loops and Motif Atlas 4.16", why: "Describes whether a nucleotide sits in a hairpin, internal loop or junction, read only after the comparison is frozen.", use: ["s42/s44: loop context of each nucleotide and disagreement."], peek: { k: "lines", p: "repo:cache/bgsu/loops/loops_1YHQ.csv", n: 4 }, read: "Each loop of 1YHQ with its nucleotides as unit IDs (PDB|model|chain|base|number)." }
    ],
    outputs: [
      T(F.rescomp, { next: "Every headline number; Step 5 database; Step 6." }),
      { p: "repo:outputs/04_comparison/step2_r8/pair_scores.tsv", d: "Per-pair scores", peek: { k: "table", where: "pair_id:" + PAIR, cols: ["pair_id", "rfam_edges", "star3d_edges", "shared_edges", "rfam_recovery", "star3d_agreement"], n: 2 }, read: "16 of 32 correspondences shared in the RF00522 pair." },
      { p: "repo:outputs/04_comparison/step2_r8/regions.tsv", d: "Disagreement regions", peek: { k: "table", where: "pair_id:" + PAIR, n: 4 }, read: "Runs of consecutive nucleotides that the two methods pair differently." },
      { p: "repo:outputs/04_comparison/step2_r8/overall/overall_metric.json", d: "Headline metric with checks", peek: { k: "lines", n: 30 }, read: "8,996 of 48,399 assessable nucleotides differ (18.6%); all consistency checks true." },
      { p: "repo:outputs/04_comparison/step2_r8/statistics/statistics.tsv", d: "Rates with uncertainty", peek: { k: "table", n: 5 }, read: "Each rate with its pair-bootstrap interval, family-balanced rate and leave-one-family-out range." }
    ],
    flow: [["Translate STAR3D lines via crosswalk", "→ residue IDs"], ["Read Rfam correspondences from frozen reference", "→ residue IDs"], ["Classify every nucleotide", "same / different / Rfam only / STAR3D only / neither"], ["Keep assessable only", "coordinates on both sides"], ["Freeze tables (sha256)", "before motifs are read"], ["Describe and quantify", "regions, offsets, motifs, bootstrap"]],
    product: "Analysis-ready: {{step4.residue_rows}} nucleotide rows for {{step3.status.valid_alignment}} pairs in {{step4.aligned_families}} families; {{step4.overall.differences}} of {{step4.overall.denominator}} assessable nucleotides differ"
  },
  s5: {
    inputs: [
      T(F.rescomp, { why: "The comparison tables are what every number is computed from; loading them into one database means every number is a query.", use: ["Loaded as table residue_comparisons, with its file sha256 in provenance."] }),
      { p: "repo:outputs/06_audit/step2_r8/interactions_long.tsv.gz", d: "Step 6 interaction table", why: "The audited interaction results must be in the same database as everything else.", use: ["Loaded as table interactions."], peek: { k: "table", where: "pair_id:" + PAIR, cols: ["annotator", "direction", "u1", "u2", "source_class", "type", "rfam_class", "star3d_class"], n: 6 }, read: "Each source base pair and whether each alignment maps it onto the same class." }
    ],
    outputs: [
      { p: "repo:outputs/05_results/step2_r8/rfamalign3d.sqlite", d: "Study database", peek: { k: "sql", q: "SELECT table_name, rows FROM provenance ORDER BY rows DESC LIMIT 10" }, read: "The provenance table lists every loaded table with its source file and row count. Use the SQL page for any query.", next: "Report, browser, paper." },
      T(F.pairjson, { next: "Browser pages and Step 6." }),
      { p: "repo:outputs/05_results/step2_r8/results_report.md", d: "Results summary", peek: { k: "lines", n: 20 }, read: "Every number in it is a database query." }
    ],
    flow: [["Load every table + sha256", "one SQLite file"], ["Generate per-pair records", "pair.json, aln, structures"], ["Build report and browser", "numbers from SQL"]],
    product: "One database (rfamalign3d.sqlite) and an interactive results browser"
  },
  s6: {
    inputs: [
      T(F.rescomp, { why: "Tells, for every nucleotide, how each method aligned it: needed to ask whether its base pairs are kept.", use: ["Endpoint states and outcomes of each base pair's two nucleotides."] }),
      T(F.pairjson, { why: "Holds both alignments' counterparts and the MC-Annotate pairs for each pair.", use: ["Source pairs (MC-Annotate) and mapping of each endpoint."] }),
      T(F.mmcif, { why: "FR3D annotates base pairs from the deposited structure itself, independently of STAR3D.", use: ["s62 runs FR3D (commit 288f98c) on every cohort entry, first model."] }),
      T(F.seed, { peek: { k: "ranges", p: "repo:outputs/06_audit/step2_r8/correction_case/RF00001.seed.original.sto", ranges: [[3, 3], [75, 6], [770, 1]] }, read: "The RF00001 (5S rRNA) seed, around the two mycobacterial rows X75601.1/91-203 (<i>M. tuberculosis</i>) and X55251.1/3-116 (<i>M. smegmatis</i>) that the correction proposal re-aligns, and the SS_cons line.", why: "The correction case edits two rows of the RF00001 seed and must leave everything else identical.", use: ["s64 writes the original and proposed RF00001 Stockholm files and their diff."] })
    ],
    outputs: [
      { p: "repo:outputs/06_audit/step2_r8/fr3d/6VUH_basepair.txt", d: "FR3D base pairs (example 6VUH)", peek: { k: "lines", n: 12 }, read: "Unit ID, Leontis–Westhof class (cWW = canonical Watson–Crick edge pair), partner unit ID.", next: "Interaction preservation." },
      { p: "repo:outputs/06_audit/step2_r8/interaction_preservation_by_family.tsv", d: "Preservation by family", peek: { k: "table", q: "FR3D", n: 5 }, read: "For each annotator, direction, scope, type and family: kept by Rfam vs by STAR3D, with intervals." },
      { p: "repo:outputs/06_audit/step2_r8/correction_case/RF00001.seed.proposed_core.diff", d: "Proposed RF00001 edit", peek: { k: "lines", n: 12 }, read: "Two mycobacterial rows moved; red = original, green = proposed." },
      { p: "repo:outputs/06_audit/step2_r8/claim_evidence.tsv", d: "Claim → evidence", peek: { k: "table", n: 5, cols: ["claim", "value", "denominator", "status"] }, read: "Each claim with its number, denominator and status." },
      { p: "repo:outputs/06_audit/step2_r8/figures/fig1_workflow.png", d: "Figure 1", peek: { k: "img" }, read: "Workflow and data selection figure, drawn from the pipeline outputs." }
    ],
    flow: [["Reconcile origin checks", "{{origin.keys_ever}} checks ever cached"], ["Annotate with FR3D", "independent of STAR3D"], ["Base-pair preservation", "common eligible set, 3 definitions"], ["Region tiers", "two annotators"], ["Correction proposal RF00001", "tested without STAR3D"], ["Claims table + noncanonical attribution", "every claim with its source"]],
    product: "Independent evidence: FR3D base pairs, interaction preservation, region tiers, the RF00001 correction case and the claims table"
  }
};
window.IO_FINAL = "Final analysis-ready dataset: the nucleotide comparison table (residue_comparisons) for {{step3.status.valid_alignment}} aligned pairs in {{step4.aligned_families}} families, with the interaction evidence of Step 6, all in rfamalign3d.sqlite";
})();
