"""Tests for the model-training module (no CD-HIT / MAFFT / HMMER needed)."""
from pathlib import Path

import pytest

from effectorhunt.buildmodel import parse_clstr, parse_tblout

CLSTR = """\
>Cluster 0
0\t512aa, >PITG_04099... *
1\t498aa, >PITG_04100... at 94.12%
2\t505aa, >PITG_04101... at 91.03%
>Cluster 1
0\t233aa, >PITG_22764... *
>Cluster 2
0\t410aa, >avr3a_like_1... *
1\t408aa, >avr3a_like_2... at 97.55%
"""


def test_parse_clstr():
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "c.clstr"
        f.write_text(CLSTR)
        c = parse_clstr(f)
    assert set(c) == {"0", "1", "2"}
    assert c["0"] == ["PITG_04099", "PITG_04100", "PITG_04101"]
    assert c["1"] == ["PITG_22764"]
    assert c["2"] == ["avr3a_like_1", "avr3a_like_2"]


def test_min_cluster_size_filter():
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "c.clstr"
        f.write_text(CLSTR)
        c = parse_clstr(f)
    kept = {k: v for k, v in c.items() if len(v) >= 3}
    assert list(kept) == ["0"]


TBLOUT = """\
#                                                               --- full sequence ---- --- best 1 domain ----
# target name        accession  query name  accession    E-value  score  bias   E-value  score  bias   exp reg clu  ov env dom rep inc description
EH0000001            -          CRN_c0      -          1.2e-30   105.3   0.1   2.1e-30  104.5   0.1   1.0   1   0   0   1   1   1   1 -
EH0000002            -          CRN_c0      -          3.0e-04    18.2   0.0   6.0e-04   17.3   0.0   1.1   1   0   0   1   1   1   1 -
EH0000003            -          CRN_c0      -          8.0e-12    45.0   0.0   9.0e-12   44.7   0.0   1.0   1   0   0   1   1   1   1 -
"""


def test_parse_tblout_applies_evalue_cutoff():
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "x.tbl"
        f.write_text(TBLOUT)
        strict = parse_tblout(f, 1e-5)
        loose = parse_tblout(f, 10.0)
    assert set(strict) == {"EH0000001", "EH0000003"}   # 3e-04 excluded
    assert set(loose) == {"EH0000001", "EH0000002", "EH0000003"}
    assert strict["EH0000001"] == pytest.approx(1.2e-30)


def test_parse_tblout_ignores_comment_and_short_lines():
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "x.tbl"
        f.write_text("# header only\nshort line\n")
        assert parse_tblout(f, 10.0) == {}


def test_parse_tblout_keeps_best_evalue_per_target():
    import tempfile
    rows = TBLOUT + ("EH0000001            -          CRN_c1      -          "
                     "5.0e-40   150.0   0.1   5.0e-40  149.0   0.1   1.0   1   0   0   1   1   1   1 -\n")
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "x.tbl"
        f.write_text(rows)
        hits = parse_tblout(f, 1e-5)
    assert hits["EH0000001"] == pytest.approx(5.0e-40)
