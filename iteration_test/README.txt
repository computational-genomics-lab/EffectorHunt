EffectorHunt iteration test (2026-10-06)

Question: if each model is iterated until a round finds nothing new, are the extra sequences real effectors?

Copy this folder to the server (run in the LOCAL MobaXterm tab):
  scp -r /drives/d/MethodX_effectorHunt/EffectorHunt_untill_now/Two_loop/bmc/iteration_test sutripa@10.0.0.239:~/EffectorHunt/

Then on the server:
  cd ~/EffectorHunt/iteration_test
  bash run_iteration_tests.sh bench                    # benchmark, 5 models x guards on/off
  bash run_iteration_tests.sh find                     # locate the P. sorghi ORF FASTA
  python3 make_corroborate.py <master.tsv>             # list columns
  python3 make_corroborate.py <master.tsv> --cols <SignalP,EffectorP,motif cols> > psorghi_corroborate.ids
  PSORGHI_ORFS=<orfs.faa> CORROB=psorghi_corroborate.ids nohup bash run_iteration_tests.sh genome > genome.log 2>&1 &

Results: ~/eh_runs/iterate_test_<date>/RESULTS_bench.md and RESULTS_genome.md (one row per run, verdict),
plus report.md / rounds.tsv / recruits.tsv per run.

Pass criteria (fixed before running): C1 recall gain McNemar p<0.05; C2 no decoys added;
C3 added hits at least as precise as round 1; C4 added genome recruits not less corroborated than
round 1 (Fisher); C5 converges before 30 rounds. All must pass at both scales to make iteration default.

Needs HMMER 3.x on PATH. STREME (MEME suite) optional: enables the new-motif-per-round check.
Tested on synthetic data with HMMER 3.4; not yet run on the server.
