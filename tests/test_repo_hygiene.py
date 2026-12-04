"""Guard against committing large data files into the repository.

Why this file exists: on 4 December 2026 a `git add data/testdata/real/`
swept the 80 MB P. sojae source assembly into a commit and pushed it. A git
object is permanent once it is pushed, so every later clone pays for it -- and
the file was never needed, because data/testdata/real/psojae_region.json
records the accession and md5 of the assembly the example region was cut from.
The region is reproducible from that record; the assembly is not repository
content.

The test pins the large files the repository legitimately carries. A new large
file fails here rather than in someone's clone. If you genuinely need to add
one, add its path to ALLOWED_LARGE in the same commit, so the decision is
visible in the diff and in review.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent

MAX_TRACKED_BYTES = 2 * 1024 * 1024

# Large files the repository carries on purpose, with the reason.
ALLOWED_LARGE = {
    # WY provenance: the published supplementary motif-category table
    "data/provenance/wy/20200805_Supplemental_motif_category_table.csv",
    # RxLR provenance: the 128-genome RXLR sequence set the models derive from
    "data/provenance/rxlr/128_Phytopthora_RXLR.fa",
    # WY validation: the Stockholm alignment used to build the WY model
    "data/validation/wy/wy_r3.sto",
}


def tracked_files() -> list[str]:
    r = subprocess.run(["git", "ls-files", "-z"], cwd=REPO,
                       capture_output=True)
    if r.returncode != 0:
        pytest.skip("not a git checkout")
    return [p for p in r.stdout.decode("utf8", "replace").split("\0") if p]


def test_no_unexpected_large_files_are_tracked():
    oversized = {}
    for rel in tracked_files():
        p = REPO / rel
        if not p.is_file():
            continue          # deleted in the worktree, or a submodule
        size = p.stat().st_size
        if size > MAX_TRACKED_BYTES:
            oversized[rel] = size

    unexpected = {k: v for k, v in sorted(oversized.items())
                  if k not in ALLOWED_LARGE}
    if unexpected:
        lines = "\n".join(f"    {v / 1024 / 1024:7.1f} MB  {k}"
                          for k, v in unexpected.items())
        pytest.fail(
            f"tracked file(s) over {MAX_TRACKED_BYTES // 1024 // 1024} MB "
            f"that are not in ALLOWED_LARGE:\n{lines}\n\n"
            "A source genome assembly does not belong in the repository: it is "
            "public, it is large, and data/testdata/real/*.json already records "
            "its accession and md5 so the example region stays reproducible. "
            "Move it outside the repository (data/testdata/real/*_genomic.fna "
            "and GCA_*/GCF_* are gitignored). If this file really does belong "
            "here, add its path to ALLOWED_LARGE in tests/test_repo_hygiene.py "
            "in the same commit.")


def test_the_source_assembly_is_not_tracked():
    """The specific mistake, named, so the message is unambiguous."""
    offenders = [p for p in tracked_files()
                 if p.startswith("data/testdata/real/")
                 and (p.endswith("_genomic.fna")
                      or Path(p).name.startswith(("GCA_", "GCF_")))]
    assert not offenders, (
        f"the source assembly is tracked: {offenders}. Remove it from the "
        f"index (git rm --cached) and keep only the extracted region and its "
        f"provenance json.")


def test_region_files_are_not_accidentally_ignored():
    """The ignore rules for assemblies must not also hide the region itself."""
    wanted = ["data/testdata/real/psojae_region.fna",
              "data/testdata/real/psojae_region.json"]
    r = subprocess.run(["git", "check-ignore"] + wanted, cwd=REPO,
                       capture_output=True, text=True)
    # exit 0 means at least one path IS ignored; 1 means none are
    assert r.returncode != 0, (
        f"the example region is gitignored, so a clone would not get it:\n"
        f"{r.stdout}")
