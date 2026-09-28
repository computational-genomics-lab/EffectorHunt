"""Motif engine: anchoring, chaining, and the 0.7.x compatibility contract.

Tool-free. Every sequence here is hand-positioned so the expected answer is
arithmetic, not judgement.
"""
import pytest

from effectorhunt.twoloop.motifs import (motif_column, motif_label, motif_match,
                                         motif_needs_cleavage, motif_ok)

# 20-residue "signal peptide", then a spacer, then RVLR.
#  positions: 1..20 SP, 21..30 spacer, RVLR starts at 31.
SP = "MRLLLAAVLAAAVASSAAAA"          # 20
SEQ_CS20_R31 = SP + "GGGGGGGGGG" + "RVLR" + "AAAADEEERAAAA"
#                                  ^31-34        dEER-ish at 39


# ---------------------------------------------------------------- old form
def test_old_form_window_is_unchanged():
    """A 0.7.x rule must mean exactly what it meant, or frozen libraries stop
    being reproducible from their manifests."""
    rule = {"regex": "R.LR", "window": [1, 60]}
    assert motif_ok(SEQ_CS20_R31, rule) is True
    assert motif_ok(SEQ_CS20_R31, {"regex": "R.LR", "window": [1, 30]}) is False


def test_old_form_ignores_a_cleavage_site_it_never_asked_for():
    rule = {"regex": "R.LR", "window": [1, 30]}
    assert motif_ok(SEQ_CS20_R31, rule, 20) is False


def test_no_rule_is_no_gate():
    assert motif_ok("AAAA", None) is True
    assert motif_ok("AAAA", []) is True
    assert motif_column("AAAA", None) == "NA"


def test_null_window_means_anywhere():
    assert motif_ok("A" * 500 + "RVLR", {"regex": "R.LR", "window": None}) is True


# ---------------------------------------------------------------- anchoring
ANCHORED = {"regex": "R.LR", "anchor": "cleavage", "within": 40,
            "require_anchor": True}


def test_cleavage_anchor_measures_from_the_cleavage_site():
    # RVLR starts at 31; cs=20 gives the window 21..60 -> inside.
    assert motif_ok(SEQ_CS20_R31, ANCHORED, 20) is True
    # cs=5 gives 6..45 -> still inside; cs=1 gives 2..41 -> inside.
    assert motif_ok(SEQ_CS20_R31, ANCHORED, 1) is True


def test_cleavage_anchor_rejects_a_motif_outside_the_window():
    far = SP + "G" * 100 + "RVLR"
    assert motif_ok(far, ANCHORED, 20) is False


def test_cleavage_anchor_rejects_a_motif_inside_the_signal_peptide():
    """An R.LR in the signal peptide itself is not an RxLR. This is the
    specificity a plain window from residue 1 cannot deliver."""
    inside = "MARVLRAAAAAAAAAAAAAA" + "G" * 10 + "AAAA"
    assert motif_ok(inside, {"regex": "R.LR", "window": [1, 60]}) is True
    assert motif_ok(inside, ANCHORED, 20) is False


def test_require_anchor_true_means_no_cleavage_site_no_match():
    assert motif_ok(SEQ_CS20_R31, ANCHORED, None) is False


def test_require_anchor_false_falls_back_to_the_window():
    rule = {"regex": "R.LR", "anchor": "cleavage", "within": 40,
            "window": [1, 60], "require_anchor": False}
    assert motif_ok(SEQ_CS20_R31, rule, None) is True
    assert motif_ok(SEQ_CS20_R31, {**rule, "window": [1, 10]}, None) is False


def test_require_anchor_false_with_no_window_still_cannot_match():
    rule = {"regex": "R.LR", "anchor": "cleavage", "within": 40}
    assert motif_ok(SEQ_CS20_R31, rule, None) is False


def test_cleavage_anchor_without_within_is_a_config_error():
    with pytest.raises(ValueError, match="needs 'within'"):
        motif_ok(SEQ_CS20_R31, {"regex": "R.LR", "anchor": "cleavage"}, 20)


# ---------------------------------------------------------------- chaining
CHAIN = [
    {"name": "RxLR", "regex": "R.LR", "anchor": "cleavage", "within": 40,
     "require_anchor": True},
    {"name": "dEER", "regex": "[DE][DE][DE]R", "anchor": "after:RxLR",
     "within": 100, "required": False},
]


def test_chain_reports_the_optional_element_without_gating_on_it():
    found = motif_match(SEQ_CS20_R31, CHAIN, 20)
    assert found["RxLR"] == (31, 34)
    assert found["dEER"] is not None
    assert motif_column(SEQ_CS20_R31, CHAIN, 20) == "yes(+dEER)"


def test_chain_gate_ignores_a_missing_optional_element():
    no_deer = SP + "G" * 10 + "RVLR" + "A" * 30
    assert motif_ok(no_deer, CHAIN, 20) is True
    assert motif_column(no_deer, CHAIN, 20) == "yes"


def test_a_required_element_that_misses_fails_the_gate():
    chain = [dict(CHAIN[0]), {**CHAIN[1], "required": True}]
    no_deer = SP + "G" * 10 + "RVLR" + "A" * 30
    assert motif_ok(no_deer, chain, 20) is False
    assert motif_column(no_deer, chain, 20) == "no"


def test_after_anchor_measures_from_the_end_of_the_previous_match():
    """RxLR ends at 34, so within: 3 covers 35..37 only."""
    seq = SP + "G" * 10 + "RVLR" + "EEER" + "A" * 20   # EEER starts at 35
    tight = [CHAIN[0], {**CHAIN[1], "within": 3, "required": True}]
    assert motif_ok(seq, tight, 20) is True
    too_tight = [CHAIN[0], {**CHAIN[1], "within": 0, "required": True}]
    assert motif_ok(seq, too_tight, 20) is False


def test_after_anchor_cannot_match_when_its_target_did_not():
    """No RxLR means no anchor for dEER, even though EEER is present."""
    seq = SP + "G" * 10 + "AAAA" + "EEER" + "A" * 20
    found = motif_match(seq, CHAIN, 20)
    assert found["RxLR"] is None and found["dEER"] is None


def test_the_chain_is_ordered_not_merely_co_occurring():
    """dEER BEFORE the RxLR must not satisfy an after: element."""
    seq = SP + "EEER" + "G" * 6 + "RVLR" + "A" * 20
    chain = [CHAIN[0], {**CHAIN[1], "required": True}]
    assert motif_ok(seq, chain, 20) is False


def test_duplicate_names_are_rejected():
    with pytest.raises(ValueError, match="duplicate"):
        motif_ok("AAAA", [{"name": "x", "regex": "A"}, {"name": "x", "regex": "A"}])


def test_unknown_anchor_is_rejected():
    with pytest.raises(ValueError, match="unknown anchor"):
        motif_ok("AAAA", {"regex": "A", "anchor": "midpoint"})


def test_element_without_a_regex_is_rejected():
    with pytest.raises(ValueError, match="no 'regex'"):
        motif_ok("AAAA", [{"name": "x", "window": [1, 10]}])


def test_chain_key_is_accepted_as_a_yaml_convenience():
    assert motif_ok(SEQ_CS20_R31, {"chain": CHAIN}, 20) is True


# ------------------------------------------------------- needs_cleavage/label
def test_needs_cleavage_detects_an_anchored_element_anywhere_in_the_chain():
    assert motif_needs_cleavage(CHAIN) is True
    assert motif_needs_cleavage({"regex": "R.LR", "window": [1, 60]}) is False
    assert motif_needs_cleavage(None) is False


def test_label_is_readable_and_names_the_optional_element():
    lab = motif_label(CHAIN)
    assert "within 40 aa after the SP cleavage site" in lab
    assert "after RxLR" in lab
    assert "optional" in lab
    assert motif_label(None) == "none"


# ---------------------------------------------------------------- cs offset
def test_negative_offset_admits_a_motif_that_straddles_the_cleavage_site():
    """A motif starting 3 residues BEFORE the predicted site. offset 0 rejects
    it; offset -5 accepts it. This is the configuration that a `within` sweep
    can never reach, however wide it goes."""
    seq = "MRLLLAAVLAAAVASS" + "RVLR" + "A" * 60      # SP is 16, RVLR at 17
    strict = {"regex": "R.LR", "anchor": "cleavage", "within": 200,
              "require_anchor": True}
    assert motif_ok(seq, strict, 20) is False          # starts at 17, cs 20
    assert motif_ok(seq, {**strict, "offset": -5}, 20) is True
    assert motif_ok(seq, {**strict, "offset": -2}, 20) is False


def test_offset_cannot_open_the_window_before_residue_one():
    seq = "RVLR" + "A" * 60
    rule = {"regex": "R.LR", "anchor": "cleavage", "within": 50,
            "require_anchor": True, "offset": -50}
    assert motif_ok(seq, rule, 2) is True


def test_offset_is_reported_in_the_label():
    lab = motif_label({"regex": "R.LR", "anchor": "cleavage", "within": 40,
                       "offset": -10})
    assert "10 aa before the site" in lab


# ------------------------------------------------- gate vs reported rule
def test_gate_and_reported_rules_are_independent():
    """The reported rule is wider than the gate on purpose. A sequence the gate
    rejects must still be reportable, or the whole point of the second column
    is lost - and a sequence the gate accepts must not be silently downgraded."""
    gate = {"regex": "R.LR", "anchor": "cleavage", "within": 40,
            "require_anchor": True}
    report = {"name": "RXLR_LIKE", "regex": "[RQGHKN].LR", "anchor": "cleavage",
              "within": 100, "require_anchor": True}
    # QVLR: matches the degenerate pattern only, and sits at +70.
    seq = SP + "G" * 49 + "QVLR" + "A" * 30
    assert motif_ok(seq, gate, 20) is False
    assert motif_ok(seq, report, 20) is True
    assert motif_column(seq, gate, 20) == "no"
    assert motif_column(seq, report, 20) == "yes"


def test_reported_rule_absent_reads_NA_not_no():
    """'NA' and 'no' mean different things: no rule configured versus a rule
    that was evaluated and failed. Collapsing them would make a class with no
    reported rule look like one whose every sequence failed it."""
    assert motif_column("AAAA", None) == "NA"
    assert motif_column(SP + "A" * 40, {"regex": "R.LR", "window": [1, 60]}) == "no"
