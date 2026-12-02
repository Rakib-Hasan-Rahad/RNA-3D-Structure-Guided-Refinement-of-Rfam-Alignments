Supplementary analysis for the professor: all selected pairs aligned with STAR3D minimum stack size 2 (option -s 2; all
other parameters default), requested on 1 December 2026. The main results of the project use STAR3D default parameters
(minimum stack size 3): outputs_realign/r3 and r4, the figures and both websites.
r3_aln/          STAR3D alignments (.aln, .aln.pdb) with -s 2
r3_jobs.tsv      job list (alignment = run_min_stack_2)
run_records/     runner script, tool versions, parameters and per-job status: fresh_20261202 (every pair, from-scratch
                 run of 2 Dec 2026; STAR3D preprocessing repeated as well); earlier_runs/ (1-2 Dec runs, identical results)
r4/              comparison outputs computed with the unchanged project scripts (recompute.py)
comparison_with_default.txt   default vs stack size 2, overall and by family
STAR3D preprocessing (MC-Annotate) is the same in both analyses (it does not depend on -s): outputs_realign/r3/returned.
