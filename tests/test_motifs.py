"""Motif engine tests: anchoring, class rules, CLI parsing, user-defined motifs."""
from pathlib import Path

import pytest

from effectorhunt.motifs import (ClassRule, MotifRegistry, MotifSpec,
                                 add_cli_class_rule, classify, load_registry,
                                 parse_cli_motifs, scan)

YAML = """\
motifs:
  - name: RxLR
    pattern: "R.LR"
    anchor: cleavage
    start: 0
    end: 40
    class: RXLR
  - name: EER
    pattern: "[ED][ED][KR]"
    anchor: after:RxLR
    within: 60
    class: RXLR
  - name: LFLAK
    pattern: "L.LFLAK|LFLAK"
    anchor: n_term
    start: 0
    end: 100
    class: CRN
  - name: HVLVxxP
    pattern: "HVLV..P"
    anchor: anywhere
    class: CRN
  - name: KDEL
    pattern: "[KH]DEL$"
    anchor: c_term
    end: 8
classes:
  RXLR:
    require_all: [RxLR]
    require_any: [EER]
    forbid: [KDEL]
  CRN:
    require_all: [LFLAK]
    require_any: [HVLVxxP]
"""


@pytest.fixture()
def reg(tmp_path: Path) -> MotifRegistry:
    f = tmp_path / "motifs.yaml"
    f.write_text(YAML)
    return load_registry(f)


# ------------------------------------------------------------------ loading
def test_registry_loads(reg):
    assert reg.names == ["RxLR", "EER", "LFLAK", "HVLVxxP", "KDEL"]
    assert reg.classes() == ["CRN", "RXLR"]


def test_undefined_motif_in_rule_is_rejected(tmp_path: Path):
    f = tmp_path / "bad.yaml"
    f.write_text('motifs:\n  - name: A\n    pattern: "A"\n'
                 'classes:\n  X:\n    require_all: [Nope]\n')
    with pytest.raises(ValueError, match="undefined motif"):
        load_registry(f)


def test_bad_regex_is_rejected():
    with pytest.raises(ValueError, match="bad regex"):
        MotifSpec(name="X", pattern="[unclosed")


def test_after_anchor_to_missing_motif_is_rejected(tmp_path: Path):
    f = tmp_path / "bad.yaml"
    f.write_text('motifs:\n  - name: B\n    pattern: "B"\n    anchor: after:A\n')
    with pytest.raises(ValueError, match="anchored after"):
        load_registry(f)


# ---------------------------------------------------------------- anchoring
def test_cleavage_anchor_uses_signalp_site(reg):
    seq = "M" * 20 + "RSLR" + "A" * 4 + "EER" + "G" * 50
    hits = scan(seq, reg, cleavage_site=21)
    assert hits["RxLR"].found and hits["RxLR"].position == 21
    assert hits["EER"].found


def test_cleavage_anchor_window_excludes_distant_match(reg):
    """R.LR 200 residues downstream must not count."""
    seq = "M" * 20 + "A" * 200 + "RSLR" + "EER"
    assert scan(seq, reg, cleavage_site=21)["RxLR"].found is False


def test_cleavage_anchor_falls_back_when_no_site(reg):
    seq = "M" * 5 + "RSLR" + "A" * 3 + "EER" + "G" * 20
    hits = scan(seq, reg, cleavage_site=None)
    assert hits["RxLR"].found is True


def test_after_anchor_respects_within(reg):
    """EER beyond `within` residues of the RxLR must not match."""
    near = "M" * 20 + "RSLR" + "A" * 10 + "EER" + "G" * 20
    far = "M" * 20 + "RSLR" + "A" * 200 + "EER"
    assert scan(near, reg, 21)["EER"].found is True
    assert scan(far, reg, 21)["EER"].found is False


def test_c_term_anchor(reg):
    assert scan("M" * 50 + "KDEL", reg)["KDEL"].found is True
    assert scan("KDEL" + "M" * 50, reg)["KDEL"].found is False


def test_anywhere_anchor(reg):
    assert scan("G" * 300 + "HVLVQQP", reg)["HVLVxxP"].found is True


def test_position_is_one_based(reg):
    seq = "AAAA" + "HVLVQQP"
    assert scan(seq, reg)["HVLVxxP"].position == 5


# -------------------------------------------------------------- class rules
def test_rxlr_class_requires_both_motifs(reg):
    both = "M" * 20 + "RSLR" + "AA" + "EER" + "G" * 30
    only_rxlr = "M" * 20 + "RSLR" + "G" * 100
    assert "RXLR" in classify(scan(both, reg, 21), reg)
    assert "RXLR" not in classify(scan(only_rxlr, reg, 21), reg)


def test_forbid_blocks_the_class(reg):
    seq = "M" * 20 + "RSLR" + "AA" + "EER" + "G" * 30 + "KDEL"
    hits = scan(seq, reg, 21)
    assert hits["RxLR"].found and hits["EER"].found and hits["KDEL"].found
    assert "RXLR" not in classify(hits, reg)


def test_crn_class(reg):
    seq = "MA" + "LYLFLAK" + "G" * 60 + "HVLVQQP" + "G" * 20
    assert "CRN" in classify(scan(seq, reg), reg)


def test_empty_rule_never_fires():
    reg = MotifRegistry([MotifSpec("A", "A")], {"X": ClassRule("X")})
    assert classify(scan("AAA", reg), reg) == []


# --------------------------------------------------------------- CLI motifs
def test_parse_cli_motif_full_spec():
    reg = MotifRegistry()
    parse_cli_motifs(["LxAR=L.AR@cleavage:0-40#MYCLASS"], reg)
    s = reg.specs[0]
    assert (s.name, s.pattern, s.anchor, s.start, s.end, s.cls) == \
        ("LxAR", "L.AR", "cleavage", 0, 40, "MYCLASS")


def test_parse_cli_motif_minimal():
    reg = MotifRegistry()
    parse_cli_motifs(["NLS=KR.KR"], reg)
    assert reg.specs[0].anchor == "anywhere"
    assert reg.specs[0].cls is None


def test_cli_class_rule_all_and_any():
    reg = MotifRegistry()
    parse_cli_motifs(["A=AAA", "B=BBB", "C=CCC"], reg)
    add_cli_class_rule(["X=A+B|C"], reg)
    r = reg.rules["X"]
    assert r.require_all == ["A"] and set(r.require_any) == {"B", "C"}


def test_user_defined_class_end_to_end():
    reg = MotifRegistry()
    parse_cli_motifs(["LxAR=L.AR@cleavage:0-40#MYCLASS",
                      "DEER2=[DE][DE][KR]@after:LxAR:0-60#MYCLASS"], reg)
    add_cli_class_rule(["MYCLASS=LxAR+DEER2"], reg)
    seq = "M" * 20 + "LQAR" + "AA" + "EEK" + "G" * 30
    assert "MYCLASS" in classify(scan(seq, reg, 21), reg)
    assert "MYCLASS" not in classify(scan("G" * 100, reg, 21), reg)


def test_cli_rule_referencing_unknown_motif_is_rejected():
    reg = MotifRegistry()
    with pytest.raises(ValueError, match="undefined motif"):
        add_cli_class_rule(["X=NotDefined"], reg)


# ------------------------------------------------------------- class subset
def test_for_classes_keeps_dependencies_and_generic_motifs(reg):
    sub = reg.for_classes(["RXLR"])
    assert "RxLR" in sub.names and "EER" in sub.names   # EER via require_any
    assert "KDEL" in sub.names                          # generic, no class
    assert "LFLAK" not in sub.names                     # CRN only
    assert sub.classes() == ["RXLR"]


# ------------------------------------------- require_anchor / require_sp
REQ_YAML = """\
motifs:
  - name: RxLR
    pattern: "R.LR"
    anchor: cleavage
    start: 0
    end: 40
    class: RXLR
    require_anchor: true
  - name: EER
    pattern: "[ED][ED][KR]"
    anchor: after:RxLR
    within: 60
    class: RXLR
classes:
  RXLR:
    require_all: [RxLR]
    require_any: [EER]
    require_sp: true
"""


@pytest.fixture()
def strict_reg(tmp_path: Path) -> MotifRegistry:
    f = tmp_path / "m.yaml"
    f.write_text(REQ_YAML)
    return load_registry(f)


def test_require_anchor_blocks_match_without_cleavage_site(strict_reg):
    """The exact false positive seen on real data: RxLR on a non-secreted ORF."""
    seq = "M" * 5 + "RSLR" + "AA" + "EER" + "G" * 30
    assert scan(seq, strict_reg, cleavage_site=None)["RxLR"].found is False
    assert scan(seq, strict_reg, cleavage_site=6)["RxLR"].found is True


def test_require_sp_blocks_class_without_signal_peptide(strict_reg):
    seq = "M" * 20 + "RSLR" + "AA" + "EER" + "G" * 30
    hits = scan(seq, strict_reg, cleavage_site=21)
    assert hits["RxLR"].found and hits["EER"].found
    assert classify(hits, strict_reg, has_sp=True) == ["RXLR"]
    assert classify(hits, strict_reg, has_sp=False) == []


def test_require_sp_permits_unknown_sp_status(strict_reg):
    """--sp-tool none means has_sp is unknown, not negative."""
    seq = "M" * 20 + "RSLR" + "AA" + "EER" + "G" * 30
    hits = scan(seq, strict_reg, cleavage_site=21)
    assert classify(hits, strict_reg, has_sp=None) == ["RXLR"]


def test_require_anchor_defaults_off(reg):
    """Existing motifs without require_anchor keep the fallback window."""
    seq = "M" * 5 + "RSLR" + "AA" + "EER" + "G" * 30
    assert scan(seq, reg, cleavage_site=None)["RxLR"].found is True


# ------------------------------------------------------------ require_hmm
HMM_YAML = """\
motifs:
  - name: LFLAK
    pattern: "L.L[FY]LA[KR]|L[FY]LA[KR]"
    anchor: n_term
    start: 0
    end: 100
    class: CRN
  - name: HVLVxxP
    pattern: "HVLV..P"
    anchor: anywhere
    class: CRN
classes:
  CRN:
    require_any: [LFLAK, HVLVxxP]
    require_hmm: true
"""


@pytest.fixture()
def hmm_reg(tmp_path: Path) -> MotifRegistry:
    f = tmp_path / "m.yaml"
    f.write_text(HMM_YAML)
    return load_registry(f)


def test_require_hmm_blocks_motif_only_call(hmm_reg):
    """The 694-vs-30 bug: a short motif must not assign a class on its own."""
    seq = "MA" + "LYLAK" + "G" * 60 + "HVLVQQP" + "G" * 20
    hits = scan(seq, hmm_reg)
    assert hits["LFLAK"].found and hits["HVLVxxP"].found
    assert classify(hits, hmm_reg, hmm_classes=set()) == []
    assert classify(hits, hmm_reg, hmm_classes=None) == []


def test_require_hmm_allows_corroboration(hmm_reg):
    seq = "MA" + "LYLAK" + "G" * 60 + "HVLVQQP" + "G" * 20
    hits = scan(seq, hmm_reg)
    assert classify(hits, hmm_reg, hmm_classes={"CRN"}) == ["CRN"]


def test_require_hmm_ignores_other_classes_hmm(hmm_reg):
    """An HMM hit for a DIFFERENT class must not unlock this one."""
    seq = "MA" + "LYLAK" + "G" * 60 + "HVLVQQP" + "G" * 20
    hits = scan(seq, hmm_reg)
    assert classify(hits, hmm_reg, hmm_classes={"RXLR", "WY"}) == []


def test_require_hmm_still_needs_motifs(hmm_reg):
    """An HMM hit alone does not satisfy the motif rule."""
    hits = scan("G" * 200, hmm_reg)
    assert classify(hits, hmm_reg, hmm_classes={"CRN"}) == []


def test_relaxed_lflak_matches_variants(hmm_reg):
    for variant in ("LYLAK", "LFLAR", "LYLAR", "LFLAK"):
        seq = "MA" + variant + "G" * 100
        assert scan(seq, hmm_reg)["LFLAK"].found, variant


def test_lflak_matches_real_crn_n_termini():
    """Regression: real CRN N-termini that earlier patterns rejected.

    LKLWLAK  - consensus of Pfam PF20147 (position 4 = W)
    LQLFLAK  - consensus of the in-house CRN models
    LELFLAW  - CM047588.1_11225, 421 aa, 99% model coverage, E=8.7e-58
    LQLFLAW  - CM047588.1_87144, 420 aa, 99% model coverage, E=1.1e-57
    """
    import re
    rx = re.compile("L.L[FYW]LA[KRW]|L[FYW]LA[KRW]")
    for motif in ("LKLWLAK", "LQLFLAK", "LELFLAW", "LQLFLAW", "LFLAK", "LYLAR"):
        assert rx.search(motif), motif

    strict = re.compile("L.LFLAK|LFLAK")
    assert not strict.search("LELFLAW")     # why the strict column reads N
    assert not strict.search("LKLWLAK")


def test_circular_anchor_detected():
    reg = MotifRegistry([MotifSpec("A", "A", anchor="after:B"),
                         MotifSpec("B", "B", anchor="after:A")])
    with pytest.raises(ValueError, match="circular"):
        scan("AB", reg)
