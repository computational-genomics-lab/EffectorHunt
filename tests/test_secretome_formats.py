"""Secretome parsers against AUTHENTIC tool output formats.

SignalP 5.0 and TMHMM 2.0 are licence-gated and cannot be shipped or installed
in CI, so `tests/fixtures/` holds files written to their real output formats -
two comment lines and five tab-separated columns for SignalP 5 short format,
`PredHel=`/`Topology=` for TMHMM 2 short format, `#`-commented blocks for
DeepTMHMM gff3. EffectorP 3.0 is freely redistributable and its fixture is
REAL output, produced by running EffectorP 3.0 on its own `Effectors.fasta`.

These tests pin the biology, not just the parsing:

  secreted = signal peptide AND NOT transmembrane helix outside that peptide

with the three cases that actually decide whether the filter is right -
a helix inside the signal peptide, a helix after it, and non-classical
secretion signals - each asserted separately. No external tools needed.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
FIX = Path(__file__).resolve().parent / "fixtures"

from effectorhunt.twoloop.secretome import (annotate, effectorp_positive,
                                            parse_deeptmhmm_gff, parse_effectorp3,
                                            parse_signalp5, parse_tmhmm_short)

EUK = FIX / "signalp5_euk_summary.signalp5"
GRAM = FIX / "signalp5_gramneg_summary.signalp5"
TMHMM = FIX / "tmhmm2_short.tmhmm"
DEEP = FIX / "deeptmhmm.gff3"
EFP = FIX / "effectorp3_real_output.txt"


# ------------------------------------------------------------------ SignalP 5
def test_signalp5_reads_cleavage_site_and_skips_both_header_lines():
    sp = parse_signalp5(EUK)
    assert sp["sp_clean"] == 21 and sp["sp_tm_real"] == 22
    assert not any(k.startswith("#") for k in sp)


def test_signalp5_other_is_no_signal_peptide():
    sp = parse_signalp5(EUK)
    assert sp["no_sp_no_tm"] is None and sp["no_sp_tm"] is None


def test_signalp5_sp_without_a_reported_cleavage_site_still_counts_as_secreted():
    """A low-confidence SP call can carry no `CS pos:` field. It is still a
    signal peptide; cleavage falls back to 0 so the TM slack is measured from
    the N-terminus rather than the call being silently dropped."""
    assert parse_signalp5(EUK)["sp_nocs"] == 0


def test_tat_and_lipo_are_not_classical_secretion():
    """SignalP 5 distinguishes Sec/SPI from Tat/SPI and Sec/SPII. Only the
    first is the classical pathway effectors travel, so the others must not
    become `secreted`, even though the extra columns shift `CS Position`."""
    sp = parse_signalp5(GRAM)
    assert sp["classical"] == 24
    assert sp["tat_sp"] is None and sp["lipo_sp"] is None and sp["other"] is None


# ------------------------------------------------------------------ TMHMM 2
def test_tmhmm_ignores_a_helix_that_is_the_signal_peptide():
    """TMHMM routinely calls the SP h-region a transmembrane helix. Counting it
    would delete most true secreted proteins - this is the single most
    consequential line in the secretome filter."""
    sp = parse_signalp5(EUK)
    assert parse_tmhmm_short(TMHMM, sp)["sp_tm_in_sp"] == 0
    # ... and without SignalP to anchor it, the same protein looks membrane-bound
    assert parse_tmhmm_short(TMHMM, {})["sp_tm_in_sp"] == 1


def test_tmhmm_counts_a_genuine_helix_after_the_signal_peptide():
    sp = parse_signalp5(EUK)
    assert parse_tmhmm_short(TMHMM, sp)["sp_tm_real"] == 1        # 5-24 ignored, 150-172 kept


def test_tmhmm_counts_every_helix_when_there_is_no_signal_peptide():
    sp = parse_signalp5(EUK)
    assert parse_tmhmm_short(TMHMM, sp)["no_sp_tm"] == 3
    assert parse_tmhmm_short(TMHMM, sp)["no_sp_no_tm"] == 0


def test_deeptmhmm_gff_agrees_with_tmhmm_on_the_same_topologies():
    sp = parse_signalp5(EUK)
    a = parse_tmhmm_short(TMHMM, sp)
    b = parse_deeptmhmm_gff(DEEP, sp)
    for k in b:
        assert a[k] == b[k], k


# ------------------------------------------------------------------ verdict
def test_secreted_is_signal_peptide_and_no_helix_outside_it():
    ids = ["sp_clean", "sp_tm_in_sp", "sp_tm_real", "sp_nocs", "no_sp_no_tm", "no_sp_tm"]
    a = annotate(ids, signalp_out=EUK, tm_out=TMHMM)
    assert [a[i]["secreted"] for i in ids] == ["yes", "yes", "no", "yes", "no", "no"]


def test_secreted_is_never_guessed_without_the_tools():
    a = annotate(["sp_clean"], signalp_out=EUK)          # no TM predictor
    assert a["sp_clean"]["secreted"] == "NA"
    a = annotate(["sp_clean"], tm_out=TMHMM)             # no SP predictor
    assert a["sp_clean"]["secreted"] == "NA"


# ------------------------------------------------------------------ EffectorP 3
def test_effectorp3_real_output_parses():
    """Fixture is genuine EffectorP 3.0 output (its own Effectors.fasta).
    IDs are taken as the FASTA first token, matching how the ORF set is keyed."""
    e = parse_effectorp3(EFP)
    assert e["AVR3a"] == "Cytoplasmic effector"      # P. infestans, cytoplasmic
    assert e["INF1"] == "Apoplastic effector"        # P. infestans, apoplastic
    assert e["Zinc"] == "Non-effector"
    assert "# Identifier" not in e and len(e) == 9


def test_effectorp_positive_handles_every_real_prediction_string():
    for s in ("Cytoplasmic effector", "Apoplastic effector",
              "Cytoplasmic/apoplastic effector", "Apoplastic/cytoplasmic effector"):
        assert effectorp_positive(s)
    for s in ("Non-effector", "NA", ""):
        assert not effectorp_positive(s)


def test_effectorp_annotates_but_never_removes():
    """EffectorP is a flag on the row, not a filter: a Non-effector call must
    still produce an annotation rather than dropping the sequence."""
    a = annotate(["AVR3a", "Zinc"], signalp_out=EUK, tm_out=TMHMM, effectorp_out=EFP)
    assert set(a) == {"AVR3a", "Zinc"}
    assert a["AVR3a"]["effectorp"] == "Cytoplasmic effector"
    assert a["Zinc"]["effectorp"] == "Non-effector"
