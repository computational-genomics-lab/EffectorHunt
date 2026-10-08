EffectorHunt iteration test (run 2026-10-06; manuscript section "Iterative recruitment does not improve the models")

Question: if each shipped model is rebuilt from its own hits until a round finds nothing new,
are the extra sequences real effectors? Answer: no model passed; every shipped model stays
single-pass, and `--iterate` stays off by default.

Arms (all with HMMER only, independent of the --iterate implementation):
  guards_on   rebuild from the previous round's hits at E <= 1e-10, default guards
  guards_off  the same without guards
  inflate     rebuild from every hit found so far ("iterate until no new hits")
Scales: the 4,332-sequence benchmark (data/benchmark/), all 1,882,961 P. sorghi ORFs, and a
held-out test for WY (iterate on the 129 H. arabidopsidis effectors, test on 83 P. viticola).

Pass criteria, fixed before running: C1 recall gain McNemar p < 0.05; C2 no decoys added;
C3 added hits at least as precise as round 1; C4 added genome hits not less corroborated than
round 1 (Fisher); C5 converges before 30 rounds.

Results (raw tables: ~/eh_runs/iterate_test_20261006/RESULTS_bench.md, RESULTS_genome.md on the server)
  benchmark  WY guarded +2/212 (p = 0.50); other models +0. WY inflate 66 -> 120/212, 0 decoys,
             4 background - in-sample, rebuilt on the benchmark itself.
  held-out   WY iterated on H. arabidopsidis: +20 within that set (p = 1.9e-6) but 5/83 P. viticola
             against 10/83 for the shipped model (p = 0.125): no transfer.
  genome     hits added by the guarded loops: 6/36 corroborated (16.7%) vs 220/376 (58.5%) for
             round 1, one-sided Fisher p = 1.0e-6. PF16810 inflate: 126 -> 33,526 hits in 30 rounds,
             not converged, 2.2% of added hits corroborated (random ORF: 1.5%).
  Corroborated = signal peptide, EffectorP call or motif rule (psorghi_corroborate.ids).

Run on the server, from this folder:
  cd ~/EffectorHunt/analyses/iteration_test
  POS=~/EffectorHunt/data/benchmark/positives212.faa \
  DECOY=~/EffectorHunt/data/benchmark/decoys212.faa \
  BG=~/EffectorHunt/data/benchmark/bg.negative.faa \
    bash run_iteration_tests.sh bench                         # all arms; ARMS=inflate for one arm
  bash holdout_wy.sh                                          # WY held-out test
  bash run_iteration_tests.sh find                            # locate the P. sorghi ORF FASTA
  PSORGHI_ORFS=<orfs.faa> CORROB=psorghi_corroborate.ids \
    nohup bash run_iteration_tests.sh genome > genome.log 2>&1 &
  python3 make_corroborate.py <master.tsv> --cols <SignalP,EffectorP,motif cols>   # rebuilds the .ids list

Needs HMMER 3.x on PATH (tested with 3.4). STREME (MEME suite) is optional and was not installed
for the reported run, so the new-motif-per-round check did not run.
Outputs go to ~/eh_runs/iterate_test_<date>/ (report.md, rounds.tsv, recruits.tsv per run).
