"""A moved run directory must resume: manifests record absolute paths."""
import shutil
from pathlib import Path
from effectorhunt.stages import Manifest


def test_artefact_follows_a_moved_run_directory(tmp_path):
    old = tmp_path / "old_home" / "sample"
    (old / "intermediate" / "02_signalp").mkdir(parents=True)
    (old / "all_orfs.faa").write_text(">a\nM\n")
    (old / "intermediate" / "02_signalp" / "sp.txt").write_text("x\n")
    m = Manifest(stage="secretome", genome="g",
                 artefacts={"all_orfs": str(old / "all_orfs.faa"),
                            "sp": str(old / "intermediate" / "02_signalp" / "sp.txt")})
    m.save(old)

    new = tmp_path / "deposit" / "sample"
    shutil.move(str(old), str(new))            # the old absolute paths are now gone

    loaded = Manifest.load(new, "secretome")
    assert loaded.artefact("all_orfs") == new / "all_orfs.faa"
    assert loaded.artefact("sp") == new / "intermediate" / "02_signalp" / "sp.txt"


def test_missing_everywhere_still_fails(tmp_path):
    d = tmp_path / "s"; d.mkdir()
    m = Manifest(stage="secretome", genome="g", artefacts={"all_orfs": "/nowhere/all_orfs.faa"})
    m.save(d)
    loaded = Manifest.load(d, "secretome")
    try:
        loaded.artefact("all_orfs")
    except Exception as e:
        assert "gone" in str(e)
    else:
        raise AssertionError("a genuinely missing artefact must still raise")
