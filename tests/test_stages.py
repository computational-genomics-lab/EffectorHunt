"""Stage-manifest and call-persistence tests. No external binaries needed."""
from pathlib import Path

import pytest

from effectorhunt.config import Params
from effectorhunt.pipeline import (coords_from_id_map, load_ep, load_sp, load_tm,
                                   save_ep, save_sp, save_tm)
from effectorhunt.predictors import EPResult, SPResult, TMResult
from effectorhunt.stages import (CLASSIFY, EFFECTORS, SECRETOME, Manifest,
                                 StageError, describe, diff_params, is_current,
                                 require, stage_params)


# ------------------------------------------------------------------ manifest
def test_manifest_roundtrip(tmp_path: Path):
    m = Manifest(stage=SECRETOME, genome="g.fna",
                 params={"minsize": 90}, artefacts={"secretome": "x.faa"},
                 counts={"orfs": 1234})
    m.save(tmp_path)
    assert Manifest.path_for(tmp_path, SECRETOME).name == "stage1_secretome.json"
    back = Manifest.load(tmp_path, SECRETOME)
    assert back.genome == "g.fna"
    assert back.counts["orfs"] == 1234
    assert back.created  # timestamp filled in on save


def test_manifest_load_missing_returns_none(tmp_path: Path):
    assert Manifest.load(tmp_path, EFFECTORS) is None


def test_manifest_corrupt_json_is_not_fatal(tmp_path: Path):
    Manifest.path_for(tmp_path, SECRETOME).write_text("{not json")
    assert Manifest.load(tmp_path, SECRETOME) is None


def test_artefact_missing_file_raises_with_fix(tmp_path: Path):
    m = Manifest(stage=SECRETOME, genome="g", artefacts={"secretome": str(tmp_path / "nope.faa")})
    with pytest.raises(StageError) as e:
        m.artefact("secretome")
    assert "--force" in str(e.value)


# -------------------------------------------------------------- param diffing
def test_stage_params_are_scoped_to_their_stage():
    p = Params()
    s1 = stage_params(p, SECRETOME)
    s3 = stage_params(p, CLASSIFY)
    assert "sp_tool" in s1 and "hmm_evalue" not in s1
    assert "hmm_evalue" in s3 and "sp_tool" not in s3


def test_changing_evalue_does_not_invalidate_stage1(tmp_path: Path):
    """The whole point of staging: a new --evalue must not redo SignalP."""
    p = Params()
    Manifest(stage=SECRETOME, genome="g", params=stage_params(p, SECRETOME),
             artefacts={}).save(tmp_path)
    p.hmm_evalue = 1e-20
    assert is_current(tmp_path, SECRETOME, p) is True


def test_changing_sp_tool_does_invalidate_stage1(tmp_path: Path):
    p = Params()
    Manifest(stage=SECRETOME, genome="g", params=stage_params(p, SECRETOME),
             artefacts={}).save(tmp_path)
    p.sp_tool = "deeptmhmm"
    assert is_current(tmp_path, SECRETOME, p) is False


def test_is_current_false_when_artefact_deleted(tmp_path: Path):
    p = Params()
    Manifest(stage=SECRETOME, genome="g", params=stage_params(p, SECRETOME),
             artefacts={"secretome": str(tmp_path / "gone.faa")}).save(tmp_path)
    assert is_current(tmp_path, SECRETOME, p) is False


def test_diff_params_lists_changes():
    d = diff_params({"a": 1, "b": 2}, {"a": 1, "b": 3})
    assert d == ["b: 2 -> 3"]


def test_require_missing_stage_explains_how_to_fix(tmp_path: Path):
    with pytest.raises(StageError) as e:
        require(tmp_path, SECRETOME)
    assert "effectorhunt secretome" in str(e.value)


def test_require_warns_but_proceeds_on_param_drift(tmp_path: Path, caplog):
    p = Params()
    Manifest(stage=SECRETOME, genome="g", params=stage_params(p, SECRETOME),
             artefacts={}).save(tmp_path)
    p.sp_tool = "phobius"
    m = require(tmp_path, SECRETOME, p)          # warns, does not raise
    assert m is not None
    with pytest.raises(StageError):
        require(tmp_path, SECRETOME, p, strict_params=True)


def test_describe_reports_all_three_stages(tmp_path: Path):
    Manifest(stage=SECRETOME, genome="g", artefacts={}, counts={"orfs": 5}).save(tmp_path)
    lines = describe(tmp_path)
    assert len(lines) == 3
    assert "secretome" in lines[0] and "OK" in lines[0]
    assert "not run" in lines[1] and "not run" in lines[2]


# ------------------------------------------------------- call persistence
def test_sp_calls_roundtrip(tmp_path: Path):
    calls = {
        "EH0000001": SPResult(has_sp=True, sp_type="SP(Sec/SPI)", cs_position=22,
                              sp_score=0.93, tool="signalp5"),
        "EH0000002": SPResult(has_sp=False, sp_type="OTHER", tool="signalp5"),
    }
    f = tmp_path / "sp.tsv"
    save_sp(f, calls)
    back = load_sp(f)
    assert back["EH0000001"].has_sp is True
    assert back["EH0000001"].cs_position == 22
    assert back["EH0000001"].sp_score == pytest.approx(0.93)
    assert back["EH0000002"].has_sp is False
    assert back["EH0000002"].cs_position is None


def test_tm_calls_roundtrip_preserves_helix_starts(tmp_path: Path):
    calls = {"EH1": TMResult(n_helices=2, topology="o12-34i150-172o", exp_aa=45.2,
                             first60=21.3, tool="tmhmm2", helix_starts=[12, 150]),
             "EH2": TMResult(n_helices=0, topology="o", tool="tmhmm2")}
    f = tmp_path / "tm.tsv"
    save_tm(f, calls)
    back = load_tm(f)
    assert back["EH1"].helix_starts == [12, 150]
    assert back["EH1"].n_helices == 2
    assert back["EH2"].helix_starts == []


def test_ep_calls_roundtrip(tmp_path: Path):
    calls = {"EH1": EPResult(is_effector=True, call="Cytoplasmic", cytoplasmic=0.81),
             "EH2": EPResult(is_effector=False, call="Non-effector", non_effector=0.9)}
    f = tmp_path / "ep.tsv"
    save_ep(f, calls)
    back = load_ep(f)
    assert back["EH1"].is_effector is True
    assert back["EH1"].cytoplasmic == pytest.approx(0.81)
    assert back["EH2"].is_effector is False
    assert back["EH2"].apoplastic is None


# -------------------------------------------------------- chunk resume
def test_done_marker_short_circuits_completeness_check(tmp_path: Path):
    """A tool that omits some inputs must not cause an infinite redo on resume."""
    from effectorhunt.predictors import _chunk_complete, _mark_done

    chunk = tmp_path / "chunk.faa"
    chunk.write_text(">a\nMK\n>b\nMK\n>c\nMK\n")
    out = tmp_path / "out.tsv"
    out.write_text("x")

    # parser returns fewer results than inputs -> looks incomplete
    assert _chunk_complete(out, chunk, lambda p: {"a": 1, "b": 2}) is False
    # ...but tolerance, or an explicit done marker, resolves it
    assert _chunk_complete(out, chunk, lambda p: {"a": 1, "b": 2},
                           tolerance=0.66) is True
    _mark_done(out)
    assert _chunk_complete(out, chunk, lambda p: {}) is True


def test_missing_or_empty_output_is_incomplete(tmp_path: Path):
    from effectorhunt.predictors import _chunk_complete

    chunk = tmp_path / "chunk.faa"
    chunk.write_text(">a\nMK\n")
    assert _chunk_complete(tmp_path / "nope.tsv", chunk, lambda p: {"a": 1}) is False
    empty = tmp_path / "empty.tsv"
    empty.write_text("")
    assert _chunk_complete(empty, chunk, lambda p: {"a": 1}) is False


def test_coords_rebuilt_from_id_map(tmp_path: Path):
    f = tmp_path / "id_map.tsv"
    f.write_text(
        "internal_id\toriginal_id\toriginal_description\tlength_aa\n"
        "EH0000001\tcontig_1_12\t[233 - 601] annotation\t122\n"
        "EH0000002\tcontig_1_13\t[900 - 500] (REVERSE SENSE)\t133\n")
    c = coords_from_id_map(f)
    assert c["contig_1_12"]["contig"] == "contig_1"
    assert c["contig_1_12"]["strand"] == "+"
    assert c["contig_1_13"]["strand"] == "-"
    assert c["contig_1_13"]["orf_start"] == 500
