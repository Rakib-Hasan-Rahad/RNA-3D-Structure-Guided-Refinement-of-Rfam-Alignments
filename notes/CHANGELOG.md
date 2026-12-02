# Changelog

- 2026-11-13: environment scaffold created (config v1). No data steps run.
- 2026-11-13: Step 1 inventory (scripts/step1_inventory.py, parser step1-inventory 1.0.0). Free-text lead rule excludes number+lowercase tokens (e.g. 22nt) after review found 4 false positives.
- 2026-12-02: version 2.0.0 (Rfam3DRealign): revised selection (wild type from Rfam, no genome search; no modified or unobserved residue in the region; IUPAC and seed-row assignment rules), disagreement counted on correspondences of both RNAs (differing / (consistent + differing)), STAR3D default parameters as main results with minimum stack size 2 as a supplement, whole pipeline rerun from scratch, results browser for both parameter sets with the methodology site, correction example. See docs/DECISIONS_v2.md and PLAN.md.
