"""Oversized ORFs must be dropped before they reach HMMER.

Regression: a P. infestans run spent 8 hours in SignalP and TMHMM, then died
at the final step with

    Fatal exception (source file p7_pipeline.c, line 714):
    Target sequence length > 100K, over comparison pipeline limit.

HMMER does not skip an oversized target - it aborts the entire search and
returns non-zero, so nothing is classified. One artefactual ORF destroys the
whole run at the last possible moment.

Such ORFs are not proteins. Long runs of N in an assembly translate to X,
which is not a stop codon, so getorf emits a single open reading frame
spanning the gap.
"""
from pathlib import Path

from effectorhunt.utils import HMMER_MAX_TARGET_AA, remap_ids


def _write(p: Path, records):
    with open(p, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


def test_oversized_sequence_is_dropped(tmp_path: Path):
    src = tmp_path / "in.faa"
    _write(src, [("ok", "M" * 500), ("huge", "X" * (HMMER_MAX_TARGET_AA + 1))])
    m = remap_ids(src, tmp_path / "out.faa", tmp_path / "map.tsv")
    assert len(m) == 1
    assert "huge" not in (tmp_path / "out.faa").read_text()


def test_sequence_at_the_limit_is_kept(tmp_path: Path):
    """The limit is 'over', so exactly 100,000 must survive."""
    src = tmp_path / "in.faa"
    _write(src, [("edge", "M" * HMMER_MAX_TARGET_AA)])
    assert len(remap_ids(src, tmp_path / "out.faa", tmp_path / "map.tsv")) == 1


def test_ids_stay_contiguous_after_a_drop(tmp_path: Path):
    """Dropping must not leave a gap in the EH numbering, or the id_map and
    the FASTA disagree and every downstream join is off by one."""
    src = tmp_path / "in.faa"
    _write(src, [("a", "M" * 100),
                 ("huge", "X" * (HMMER_MAX_TARGET_AA + 10)),
                 ("b", "M" * 100)])
    m = remap_ids(src, tmp_path / "out.faa", tmp_path / "map.tsv")
    assert sorted(m) == ["EH0000001", "EH0000002"]
    rows = (tmp_path / "map.tsv").read_text().strip().split("\n")[1:]
    assert [r.split("\t")[0] for r in rows] == ["EH0000001", "EH0000002"]


def test_guard_can_be_disabled(tmp_path: Path):
    src = tmp_path / "in.faa"
    _write(src, [("huge", "X" * (HMMER_MAX_TARGET_AA + 1))])
    assert len(remap_ids(src, tmp_path / "out.faa", tmp_path / "map.tsv",
                         max_aa=0)) == 1


def test_normal_orfs_are_untouched(tmp_path: Path):
    src = tmp_path / "in.faa"
    _write(src, [(f"orf{i}", "MKV" * 50) for i in range(20)])
    assert len(remap_ids(src, tmp_path / "out.faa", tmp_path / "map.tsv")) == 20
