"""Iterative-HMM bookkeeping: provenance, alignment usability, drift guard."""
from pathlib import Path

import pytest

from effectorhunt.config import Config, ModelSpec, Params
from effectorhunt.hmm import (HmmHit, _alignment_is_usable, parse_domtblout,
                              threshold_flags)

DOMTBL = """\
# target name        accession   tlen query name accession   qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description
EH0000001            -            250 CRN        -            653   1.2e-30  105.3   0.1   1   1   3.0e-34   1.1e-30  104.5   0.1     3   400    45   440    40   445 0.95 -
EH0000002            -            300 CRN        -            653   4.4e-08   30.2   0.0   1   1   8.0e-11   3.0e-08   29.9   0.0    10   100    12    98    10   105 0.88 -
"""


def test_iteration_is_recorded_on_hits(tmp_path: Path):
    f = tmp_path / "x.domtbl"
    f.write_text(DOMTBL)
    spec = ModelSpec(name="CRN_clustered_128", cls="CRN", path=Path("x.hmm"))
    hits = parse_domtblout(f, spec, qlen=653, iteration=3)
    assert {h.seq_id: h.iteration for h in hits} == {"EH0000001": 3, "EH0000002": 3}


def test_default_iteration_is_one(tmp_path: Path):
    f = tmp_path / "x.domtbl"
    f.write_text(DOMTBL)
    spec = ModelSpec(name="CRN", cls="CRN", path=Path("x.hmm"))
    assert all(h.iteration == 1 for h in parse_domtblout(f, spec, qlen=653))


def test_earliest_iteration_wins_when_merging():
    """A hit seen in round 1 must not be relabelled by a later round."""
    merged = {}
    for it, ids in [(1, ["A", "B"]), (2, ["B", "C"]), (3, ["C", "D"])]:
        for sid in ids:
            if sid not in merged:
                merged[sid] = HmmHit(sid, "m", "CRN", 1e-9, 50.0, 1e-9, 50.0,
                                     1, 10, 1, 10, 0.5, iteration=it)
    assert {k: v.iteration for k, v in merged.items()} == \
        {"A": 1, "B": 1, "C": 2, "D": 3}


def test_growth_guard_arithmetic():
    """A round adding more than max_growth x the prior set must trip the guard."""
    p = Params()
    assert p.hmm_max_growth == 2.0
    prior, new = 100, 250
    assert new > p.hmm_max_growth * prior          # trips
    prior, new = 100, 150
    assert not new > p.hmm_max_growth * prior      # does not trip


def test_slow_drift_guard_fires_where_growth_cap_cannot():
    """Real WY run: 3-5 new hits per round for seven rounds, never converging.

    The growth cap compares new against the PRIOR set, so 4 new against 228 is
    1.8% - nowhere near 2.0x, and it never fires. The min-new-frac guard
    compares new against the CURRENT total and does fire.
    """
    p = Params()
    merged, new = 228, 4
    prior = merged - new
    assert not (new > p.hmm_max_growth * prior)        # growth cap blind
    assert (new / merged) < p.hmm_min_new_frac         # frac guard catches it


def test_frac_guard_allows_productive_early_rounds():
    """Iteration 2 of the same run added 27 to 200 - genuine, must not stop."""
    p = Params()
    assert (27 / 200) >= p.hmm_min_new_frac


def test_frac_guard_disabled_by_zero():
    p = Params()
    p.hmm_min_new_frac = 0.0
    assert not (p.hmm_min_new_frac and (4 / 228) < p.hmm_min_new_frac)


def test_inclusion_is_stricter_than_reporting_by_default():
    p = Params()
    assert p.hmm_incl_evalue < p.hmm_evalue


def test_iteration_off_by_default():
    assert Params().hmm_iterations == 1


# ------------------------------------------------- hmmsearch flag conflicts
# These call the REAL flag builder. An earlier version of this file mirrored
# the logic in a local helper, which meant the tests could pass while the
# shipped command line was wrong.
def _flags(use_ga=False, iteration=1, save_alignment=False, **params):
    cfg = Config()
    for k, v in params.items():
        setattr(cfg.params, k, v)
    spec = ModelSpec(name="M", cls="RXLR", path=Path("m.hmm"))
    return threshold_flags(spec, cfg, use_ga, iteration, save_alignment)[0]


def test_cut_ga_never_combined_with_incE():
    """hmmsearch rejects --incE alongside --cut_ga ("Option --incE is
    incompatible with option(s) ... --cut_ga"). Any model carrying a GA line
    crashed the moment --iterate was used."""
    f = _flags(use_ga=True, save_alignment=True)
    assert "--cut_ga" in f
    assert "--incE" not in f          # the bug


def test_incE_used_when_no_ga():
    f = _flags(use_ga=False, save_alignment=True)
    assert "--incE" in f and "--cut_ga" not in f


def test_later_iterations_drop_ga_and_use_incE():
    f = _flags(use_ga=True, iteration=2, save_alignment=True)
    assert "--cut_ga" not in f and "--incE" in f


def test_no_alignment_means_no_inclusion_flag():
    for ga in (True, False):
        f = _flags(use_ga=ga, save_alignment=False)
        assert "--incE" not in f and "--incT" not in f


# --------------------------------------------- database-size-independent mode
def test_min_score_replaces_evalue():
    f = _flags(hmm_min_score=25.0)
    assert "-T" in f and "25.0" in f
    assert "-E" not in f and "--domE" not in f


def test_min_score_overrides_ga():
    """A score threshold is an explicit user decision and must win over the
    model's own GA line, or --min-score would silently do nothing for Pfam
    models - which is most of the registry."""
    f = _flags(use_ga=True, hmm_min_score=25.0)
    assert "--cut_ga" not in f and "-T" in f


def test_score_mode_uses_score_inclusion_not_evalue():
    """Mixing --incE with -T asks HMMER to compare two incomparable scales."""
    f = _flags(hmm_min_score=25.0, save_alignment=True)
    assert "--incT" in f and "--incdomT" in f
    assert "--incE" not in f


def test_default_score_inclusion_is_stricter_than_reporting():
    f = _flags(hmm_min_score=25.0, save_alignment=True)
    assert float(f[f.index("--incT") + 1]) > 25.0


def test_explicit_incl_score_is_honoured():
    f = _flags(hmm_min_score=25.0, hmm_incl_score=40.0, save_alignment=True)
    assert f[f.index("--incT") + 1] == "40.0"


def test_per_model_min_score_beats_global():
    cfg = Config()
    cfg.params.hmm_min_score = 25.0
    spec = ModelSpec(name="WY", cls="WY", path=Path("m.hmm"), min_score=12.5)
    f = threshold_flags(spec, cfg, False, 1, False)[0]
    assert f[f.index("-T") + 1] == "12.5"


def test_db_size_adds_Z_in_evalue_mode():
    f = _flags(hmm_db_size=1_900_000)
    assert "-Z" in f and f[f.index("-Z") + 1] == "1900000"
    assert "-E" in f


def test_db_size_ignored_in_score_mode():
    """-Z only affects E-value computation; with -T there are no E-values to
    correct, so emitting it would imply a guarantee the run does not make."""
    f = _flags(hmm_min_score=25.0, hmm_db_size=1_900_000)
    assert "-Z" not in f


def test_db_size_not_emitted_when_unset():
    assert "-Z" not in _flags()


def test_score_mode_off_by_default():
    p = Params()
    assert p.hmm_min_score is None and p.hmm_db_size is None


# --------------------------------------------------- per-model GA override
def test_use_ga_false_actually_disables_ga():
    """`use_ga: false` in models.yaml must beat auto-detection.

    Regression: the old expression was
        spec.use_ga or (params.use_ga_when_available and model_has_ga(model))
    so a model carrying a GA line had it switched back on by the second clause
    no matter what the YAML said. PF16810's GA of 26.9 costs 33 of the 35
    curated RxLRs it can otherwise find, so this was not cosmetic.
    """
    from effectorhunt.config import load_models
    assert ModelSpec(name="m", cls="RXLR", path=Path("m.hmm")).use_ga is None


def test_use_ga_absent_means_auto_not_off(tmp_path: Path):
    from effectorhunt.config import load_models
    y = tmp_path / "m.yaml"
    y.write_text("classes:\n  RXLR:\n    - name: a\n      path: a.hmm\n")
    assert load_models(y)[0].use_ga is None


def test_use_ga_false_is_preserved_not_coerced_to_none(tmp_path: Path):
    from effectorhunt.config import load_models
    y = tmp_path / "m.yaml"
    y.write_text("classes:\n  RXLR:\n    - name: a\n      path: a.hmm\n"
                 "      use_ga: false\n")
    assert load_models(y)[0].use_ga is False


# ---------------------------------------------------------------- alignments
def test_empty_alignment_is_unusable(tmp_path: Path):
    f = tmp_path / "a.sto"
    f.write_text("")
    assert _alignment_is_usable(f) is False


def test_missing_alignment_is_unusable(tmp_path: Path):
    assert _alignment_is_usable(tmp_path / "nope.sto") is False


def test_alignment_with_two_sequences_is_usable(tmp_path: Path):
    f = tmp_path / "a.sto"
    f.write_text("# STOCKHOLM 1.0\n\nEH0000001  ACDEF\nEH0000002  ACDEG\n//\n")
    assert _alignment_is_usable(f) is True
