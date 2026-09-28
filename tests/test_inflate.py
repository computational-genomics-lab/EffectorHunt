"""Unit tests for the shared inflation loop's guard policies.

These are pure functions over a Round, so unlike tests/test_twoloop.py they
need no external tools and run everywhere. They exist because the two loops
now share one implementation: the ONLY thing that may differ between library
preparation and per-genome discovery is the policy pinned here.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from effectorhunt.twoloop.inflate import (DISCOVERY, GUARDS, LIBRARY, STOP,
                                          Guards, Round)


def mkround(**kw):
    base = dict(iteration=1, n_members=100, n_clusters=5, n_profiles=5, n_hits=200,
                n_decoy_hits=0, gate_rate=1.0, n_calls_total=200, n_calls_new=200,
                n_recruits=10, n_decoy_recruits=0, growth=0.1)
    base.update(kw)
    return Round(**base)


LIB = GUARDS[LIBRARY]
DIS = GUARDS[DISCOVERY]


# ---------------------------------------------------------------- shared
def test_both_stop_on_a_recruited_decoy_before_anything_else():
    """A decoy that would have been recruited outranks every other verdict:
    it means the profiles hit sequence carrying no signal at all."""
    r = mkround(n_decoy_recruits=1, n_recruits=0, growth=99.0)
    assert LIB(r, Guards(growth_cap=1.0), 3) == STOP["decoy"]
    assert DIS(r, Guards(), 3) == STOP["decoy_rollback"]


def test_both_run_on_when_nothing_trips():
    g = Guards(max_iterations=10, growth_cap=1.0, min_gate_rate=0.5)
    assert LIB(mkround(), g, 1) is None
    assert DIS(mkround(), g, 1) is None


def test_both_stop_at_max_iterations():
    g = Guards(max_iterations=4)
    assert LIB(mkround(), g, 4) == STOP["max_iters"]
    assert DIS(mkround(), g, 4) == STOP["max_iters"]


# ---------------------------------------------------------------- library
def test_library_growth_cap():
    r = mkround(n_recruits=300, growth=3.0)
    assert LIB(r, Guards(growth_cap=1.0), 2) == STOP["growth"]
    assert LIB(r, Guards(growth_cap=None), 2) is None      # disabled by default


def test_library_gate_rate_floor():
    r = mkround(gate_rate=0.4)
    assert LIB(r, Guards(min_gate_rate=0.8), 2) == STOP["gate"]
    assert LIB(r, Guards(min_gate_rate=None), 2) is None


def test_library_converges_on_no_new_recruits():
    assert LIB(mkround(n_recruits=0), Guards(), 3) == STOP["converged_new"]


# ---------------------------------------------------------------- discovery
def test_discovery_distinguishes_a_decoy_at_iteration_one():
    """Iteration 1 uses the frozen library alone, so a decoy there is a
    threshold problem, not profile drift - a different diagnosis."""
    r = mkround(n_decoy_recruits=1)
    assert DIS(r, Guards(), 1) == STOP["decoy_iter1"]
    assert DIS(r, Guards(), 2) == STOP["decoy_rollback"]


def test_discovery_single_pass_short_circuits():
    assert DIS(mkround(), Guards(single_pass=True), 1) == STOP["single_pass"]


def test_discovery_converges_on_no_new_recruits():
    assert DIS(mkround(n_recruits=0), Guards(), 3) == STOP["converged_recruits"]


def test_discovery_growth_cap_is_available_and_off_by_default():
    """The cap discovery historically lacked. Off unless models.yaml sets it,
    so enabling it is a config change, not a code change."""
    r = mkround(n_recruits=400, growth=4.0)
    assert DIS(r, Guards(), 2) is None
    assert DIS(r, Guards(growth_cap=1.0), 2) == STOP["growth"]


def test_discovery_growth_cap_cannot_fire_on_the_first_round():
    """At iteration 1 nothing has been recruited yet, so `growth` is 0.0 by
    construction and the first legitimate round from the frozen library is
    never mistaken for drift."""
    r = mkround(n_members=0, n_recruits=500, growth=0.0)
    assert DIS(r, Guards(growth_cap=1.0), 1) is None


# ---------------------------------------------------------------- contract
def test_stop_reasons_that_mean_convergence_are_spelled_consistently():
    """`InflateResult.converged` and both report writers key off this prefix."""
    for k in ("converged_new", "converged_recruits", "converged_cluster",
              "converged_signature"):
        assert STOP[k].startswith("converged")
    for k in ("decoy", "decoy_iter1", "decoy_rollback", "growth", "gate",
              "max_iters", "single_pass", "no_cluster"):
        assert not STOP[k].startswith("converged")


# --- decoy cleavage inheritance (0.8.0) ------------------------------------
def test_decoy_inherits_its_parents_cleavage_site():
    """Shuffling destroys the signal peptide, so SignalP would call nothing on a
    decoy. Without inheritance every anchored class would report zero decoy
    recruits and the drift guard would die silently."""
    from effectorhunt.twoloop.inflate import DECOY_PREFIX, _cs
    cs = {"seqA": 21}
    assert _cs(cs, "seqA") == 21
    assert _cs(cs, DECOY_PREFIX + "seqA") == 21
    assert _cs(cs, "seqB") is None
    assert _cs(None, "seqA") is None
