# Superseded models (not shipped, not registered)

`WY_domain_pre_retrain.hmm` is the WY model used before 2026-09-28. Its training
set contained *H. arabidopsidis* and *P. viticola* sequences - the two benchmark
species - so it was replaced by `models/WY_domain.hmm` (928 sequences, 11 species,
both benchmark species excluded; see `scripts/retrain_wy_clean.sh`).

It is kept only so that the harness checks in `scripts/dbsize_rescale.py`,
`scripts/recompute_after_wy.py` and `scripts/retrain_wy_clean.sh` can reproduce
the numbers reported before the retrain (Table 2: 159/212) before trusting the
new ones (155/212). Do not use it for prediction.
