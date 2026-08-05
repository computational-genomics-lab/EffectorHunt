"""Parser tests. These run without SignalP / TMHMM / EffectorP / HMMER installed."""
from pathlib import Path

import pytest

from effectorhunt.config import ModelSpec
from effectorhunt.hmm import parse_domtblout
from effectorhunt.orf import parse_getorf_header
from effectorhunt.predictors import (deeptmhmm_sp_calls, parse_deeptmhmm_3line,
                                     parse_effectorp3, parse_phobius_short,
                                     parse_signalp_short, parse_tmhmm_short)
from effectorhunt.utils import Record, read_fasta, remap_ids, write_fasta


# ----------------------------------------------------------------- SignalP
SIGNALP5 = """\
# SignalP-5.0\tOrganism: eukarya\tTimestamp: 20240101
# ID\tPrediction\tSP(Sec/SPI)\tOTHER\tCS Position
EH0000001\tSP(Sec/SPI)\t0.9312\t0.0688\tCS pos: 21-22. Pr: 0.8123
EH0000002\tOTHER\t0.0021\t0.9979\t
"""


def test_parse_signalp5(tmp_path: Path):
    f = tmp_path / "sp.txt"
    f.write_text(SIGNALP5)
    r = parse_signalp_short(f)
    assert r["EH0000001"].has_sp is True
    assert r["EH0000001"].cs_position == 22
    assert r["EH0000001"].sp_score == pytest.approx(0.9312)
    assert r["EH0000002"].has_sp is False
    assert r["EH0000002"].cs_position is None


SIGNALP6 = """\
# SignalP-6.0
# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tLIPO(Sec/SPII)\tCS Position
EH0000003\tSP(Sec/SPI)\t0.02\t0.98\t0.00\tCS pos: 18-19. Pr: 0.77
"""


MARGINAL = """\
# SignalP-5.0\tOrganism: eukarya\tTimestamp: 20240101
# ID\tPrediction\tSP(Sec/SPI)\tOTHER\tCS Position
EH0000010\tOTHER\t0.3800\t0.6200\t
EH0000011\tOTHER\t0.0400\t0.9600\t
"""


def test_sp_prob_captured_for_marginal_calls(tmp_path: Path):
    """SignalP says OTHER, but the SP probability distinguishes 0.38 from 0.04.

    Measured on curated positives, some known RxLR effectors fall just below
    SignalP's cutoff; without sp_prob there is no way to tell those from
    sequences with no signal peptide at all.
    """
    f = tmp_path / "sp.txt"
    f.write_text(MARGINAL)
    r = parse_signalp_short(f)
    assert r["EH0000010"].has_sp is False
    assert r["EH0000010"].sp_prob == pytest.approx(0.38)
    assert r["EH0000011"].sp_prob == pytest.approx(0.04)
    # a 0.3 threshold separates them
    assert r["EH0000010"].sp_prob >= 0.3
    assert r["EH0000011"].sp_prob < 0.3


def test_sp_prob_sums_all_sp_classes(tmp_path: Path):
    f = tmp_path / "sp6.txt"
    f.write_text("# SignalP-6.0\n"
                 "# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tLIPO(Sec/SPII)\tCS Position\n"
                 "EH1\tOTHER\t0.55\t0.30\t0.15\t\n")
    r = parse_signalp_short(f, "signalp6")
    assert r["EH1"].sp_prob == pytest.approx(0.45)   # 0.30 + 0.15


def test_parse_signalp6_column_order(tmp_path: Path):
    """SignalP 6 puts OTHER before SP; the score must still be picked correctly."""
    f = tmp_path / "sp6.txt"
    f.write_text(SIGNALP6)
    r = parse_signalp_short(f, "signalp6")
    assert r["EH0000003"].has_sp is True
    assert r["EH0000003"].sp_score == pytest.approx(0.98)
    assert r["EH0000003"].cs_position == 19


# ------------------------------------------------------------------- TMHMM
TMHMM = """\
EH0000001\tlen=250\tExpAA=0.50\tFirst60=0.10\tPredHel=0\tTopology=o
EH0000002\tlen=310\tExpAA=45.2\tFirst60=21.3\tPredHel=2\tTopology=o12-34i150-172o
"""


def test_parse_tmhmm(tmp_path: Path):
    f = tmp_path / "tm.short"
    f.write_text(TMHMM)
    r = parse_tmhmm_short(f)
    assert r["EH0000001"].n_helices == 0
    assert r["EH0000002"].n_helices == 2
    assert r["EH0000002"].helix_starts == [12, 150]
    assert r["EH0000002"].exp_aa == pytest.approx(45.2)


def test_tm_helix_in_signal_peptide_is_ignored(tmp_path: Path):
    """The whole point of tm_ignore_first_n: a helix at aa 12 is the SP."""
    f = tmp_path / "tm.short"
    f.write_text("EH1\tlen=200\tExpAA=20\tFirst60=19\tPredHel=1\tTopology=o5-27i\n")
    r = parse_tmhmm_short(f)
    outside = [s for s in r["EH1"].helix_starts if s > 60]
    assert r["EH1"].n_helices == 1
    assert outside == []


# --------------------------------------------------------------- DeepTMHMM
DEEP = """\
>EH0000001 | SP
MKVLAAALLA
SSSSSSSSSS
>EH0000002 | SP+TM
MKVLAAALLAGGGGGG
SSSSSSMMMMMMOOOO
>EH0000003 | GLOB
MKVLAA
IIIIII
"""


def test_parse_deeptmhmm(tmp_path: Path):
    f = tmp_path / "predicted_topologies.3line"
    f.write_text(DEEP)
    tm = parse_deeptmhmm_3line(f)
    sp = deeptmhmm_sp_calls(f)
    assert tm["EH0000001"].n_helices == 0
    assert tm["EH0000002"].n_helices == 1
    assert tm["EH0000002"].helix_starts == [7]
    assert sp["EH0000001"].has_sp is True
    assert sp["EH0000001"].cs_position == 11
    assert sp["EH0000003"].has_sp is False


# ----------------------------------------------------------------- Phobius
PHOBIUS = """\
SEQENCE ID                     TM SP PREDICTION
EH0000001                       0  Y n5-15c20/21o
EH0000002                       3  0 i7-26o38-56i80-99o
"""


def test_parse_phobius(tmp_path: Path):
    f = tmp_path / "ph.short"
    f.write_text(PHOBIUS)
    sp, tm = parse_phobius_short(f)
    assert sp["EH0000001"].has_sp is True
    assert sp["EH0000001"].cs_position == 21
    assert tm["EH0000002"].n_helices == 3
    assert sp["EH0000002"].has_sp is False


# --------------------------------------------------------------- EffectorP
EFFECTORP = """\
-------------------------------------------------
Identifier\tCytoplasmic effector\tApoplastic effector\tNon-effector
EH0000001\tY (0.812)\t-\t-
EH0000002\t-\tY (0.640)\t-
EH0000003\tY (0.550)\tY (0.510)\t-
EH0000004\t-\t-\tY (0.900)
-------------------------------------------------
Number of predicted effectors: 3
"""


def test_parse_effectorp3(tmp_path: Path):
    f = tmp_path / "ep.tsv"
    f.write_text(EFFECTORP)
    r = parse_effectorp3(f)
    assert len(r) == 4
    assert r["EH0000001"].call == "Cytoplasmic" and r["EH0000001"].is_effector
    assert r["EH0000002"].call == "Apoplastic"
    assert r["EH0000003"].call == "Both"
    assert r["EH0000004"].is_effector is False
    assert r["EH0000001"].cytoplasmic == pytest.approx(0.812)


# -------------------------------------------------------------- domtblout
DOMTBL = """\
# target name        accession   tlen query name accession   qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description
EH0000001            -            250 RXLR       PF16810.9    141   1.2e-20   72.1   0.1   1   1   3.0e-24   1.1e-20   71.9   0.1     3   120    45   165    40   170 0.95 -
EH0000001            -            250 RXLR       PF16810.9    141   1.2e-20   72.1   0.1   2   2   9.0e-04   2.0e-01   10.0   0.0     5    40   200   233   195   240 0.60 -
EH0000002            -            300 RXLR       PF16810.9    141   4.4e-08   30.2   0.0   1   1   8.0e-11   3.0e-08   29.9   0.0    10   100    12    98    10   105 0.88 -
"""


def test_parse_domtblout_keeps_best_domain(tmp_path: Path):
    f = tmp_path / "x.domtbl"
    f.write_text(DOMTBL)
    spec = ModelSpec(name="RXLR_PF16810", cls="RXLR", path=Path("x.hmm"))
    hits = parse_domtblout(f, spec, qlen=141)
    assert len(hits) == 2                       # one row per sequence
    h = {x.seq_id: x for x in hits}["EH0000001"]
    assert h.dom_score == pytest.approx(71.9)   # the better of the two domains
    assert h.hmm_from == 3 and h.hmm_to == 120
    assert h.coverage == pytest.approx((120 - 3 + 1) / 141, abs=1e-4)
    assert h.cls == "RXLR"


# -------------------------------------------------------------- getorf hdr
def test_parse_colon_style_orf_header():
    """Six-frame ORF sets from other pipelines, e.g. Wood et al. 2020.

    >Supercontig_1_ORF11_fr5 Supercontig_1:6927468..6927740
    Frames 1-3 are forward, 4-6 reverse.
    """
    fwd = Record("Supercontig_1_ORF11_fr2", "Supercontig_1:6927468..6927740", "M")
    rev = Record("Supercontig_1_ORF11_fr5", "Supercontig_1:6927468..6927740", "M")
    hyp = Record("Hya-arab-scaffold_3088_ORF245_fr2", "scaffold_3088:53..313", "M")

    a = parse_getorf_header(fwd)
    assert a["contig"] == "Supercontig_1"
    assert a["orf_start"] == 6927468 and a["orf_end"] == 6927740
    assert a["strand"] == "+"

    assert parse_getorf_header(rev)["strand"] == "-"      # frame 5 => reverse

    c = parse_getorf_header(hyp)
    assert c["contig"] == "scaffold_3088"
    assert c["orf_start"] == 53 and c["orf_end"] == 313


def test_parse_getorf_header():
    fwd = Record("contig_1_12", "[233 - 601] some annotation", "M")
    rev = Record("contig_1_13", "[900 - 500] (REVERSE SENSE)", "M")
    a = parse_getorf_header(fwd)
    b = parse_getorf_header(rev)
    assert a["contig"] == "contig_1" and a["strand"] == "+"
    assert a["orf_start"] == 233 and a["orf_end"] == 601
    assert b["strand"] == "-"
    assert b["orf_start"] == 500 and b["orf_end"] == 900


# ------------------------------------------------------------------- fasta
def test_remap_ids_roundtrip(tmp_path: Path):
    src = tmp_path / "in.faa"
    write_fasta(src, [
        Record("a_very_long_getorf_identifier_1", "[1 - 90]", "MKVLA*"),
        Record("a_very_long_getorf_identifier_2", "[91 - 200]", "MGGQW"),
    ])
    out, mp = tmp_path / "out.faa", tmp_path / "map.tsv"
    mapping = remap_ids(src, out, mp)
    recs = list(read_fasta(out))
    assert [r.id for r in recs] == ["EH0000001", "EH0000002"]
    assert recs[0].seq == "MKVLA"          # trailing stop stripped
    assert mapping["EH0000001"].startswith("a_very_long_getorf_identifier_1")
    assert mp.read_text().count("\n") == 3  # header + 2 rows
