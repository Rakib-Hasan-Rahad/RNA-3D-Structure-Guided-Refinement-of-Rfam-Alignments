# RfamAlign3D methodology site (local)

An interactive walk-through of the whole RfamAlign3D workflow. It starts from the pinned raw inputs (Rfam 15.1 seed,
PDB, NCBI) and ends at the STAR3D alignments, the analysis-ready comparison tables and the audit. For every step the
site shows the input and output files, which you can open and search, the script and command, and each task. Each task
has three parts: what was done, why it was done that way, and a real example from the data.

## Start

```bash
python3 serve.py            # opens http://127.0.0.1:8790/  (or double-click start.command)
```

You need Python 3 and nothing else (standard library only). The server binds to 127.0.0.1 and reads the project read-only.

## What is here

| Path | Content |
|---|---|
| `index.html`, `assets/` | The site. `assets/content.js` holds the narrative (steps, tasks, justifications, examples). `assets/app.js` holds the viewer, the pair tracer, the explorer and the SQL console |
| `serve.py` | Local server. It serves the site and the files of `../RfamAlign3D` (read-only), plus a small JSON API for previews (tables with search, column filter and paging; text and gz files; xlsx sheets; read-only SQL) |
| `build_site.py` | Recomputes `data/facts.json` (every number shown), `data/pairs.json` (pair tracer) and `data/files.json` (size, rows and columns of every linked file). It exits with 1 if a linked file is missing |
| `data/step2_stages/` | Intermediate Step 2 tables (s01/s02 discovery, screening, entry metadata and so on). The cleaned repository keeps only the frozen snapshot, so these were copied here from the original working folder |

## Rebuild after the project changes

```bash
python3 build_site.py                     # --repo <path> if the repository is elsewhere
```

The numbers in the narrative come from `data/facts.json` and are written as `{{...}}` placeholders, so a rebuild
updates them. Example rows quoted in the text, such as PDB IDs and record accessions, come from the data and can be
opened with each example's **Show in data** button.

## Notes

- This folder is outside the git repository and is not published.
- Large release archives (raw STAR3D runs, BLAST XML, pinned inputs) must be unpacked in the repository for those
  folders to open (see the site's *Reproduce* page).
- The pair tracer links to the results browser on port 8770 (`scripts/step5/serve.py`) and to the public browser.
