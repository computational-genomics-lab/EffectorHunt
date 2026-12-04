"""The bundled test genome must stay intact, and stay consistent with
data/testdata/expected.json.

These tests need no external tool: they check the shipped files against each
other and against the generator. The end-to-end check that does need SignalP,
TMHMM, EffectorP and HMMER is scripts/selftest.sh, which cannot run in CI.

Why this file exists: expected.json encodes exact HMM class memberships for
nine specific sequences. If someone edits test_genome.fna, swaps a planted
protein, or regenerates with a different seed, the self-test starts failing on
a real installation for a reason that has nothing to do with that
installation. These tests catch that here instead.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
TD = REPO / "data" / "testdata"

GENOME = TD / "test_genome.fna"
PROTEINS = TD / "test_proteins.faa"
EXPECTED = TD / "expected.json"
LAYOUT = TD / "layout.json"
GENERATOR = TD / "make_test_genome.py"

CODON = dict(zip(
    "ACDEFGHIKLMNPQRSTVWY",
    ["GCT", "TGT", "GAT", "GAA", "TTT", "GGT", "CAT", "ATT", "AAA", "CTG",
     "ATG", "AAT", "CCG", "CAG", "CGT", "AGC", "ACC", "GTG", "TGG", "TAT"]))


def read_fasta(path: Path) -> list[tuple[str, str]]:
    name, seq, out = None, [], []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                out.append((name, "".join(seq)))
            name, seq = line[1:].strip(), []
        elif line.strip():
            seq.append(line.strip())
    if name is not None:
        out.append((name, "".join(seq)))
    return out


@pytest.fixture(scope="module")
def expected() -> dict:
    return json.loads(EXPECTED.read_text())


@pytest.fixture(scope="module")
def proteins() -> dict[str, str]:
    return {h.split()[0]: s for h, s in read_fasta(PROTEINS)}


def test_all_files_shipped():
    for p in (GENOME, PROTEINS, EXPECTED, LAYOUT, GENERATOR):
        assert p.exists(), f"{p.relative_to(REPO)} is missing"


def test_genome_is_nucleotide_and_two_contigs():
    recs = read_fasta(GENOME)
    assert len(recs) == 2, f"expected 2 contigs, got {len(recs)}"
    for name, seq in recs:
        assert set(seq) <= set("ACGT"), f"{name} has non-ACGT characters"
        assert len(seq) > 3000, f"{name} is suspiciously short"


def test_expected_matches_the_shipped_protein_set(expected, proteins):
    per = expected["hard"]["per_protein"]
    assert set(per) == set(proteins), (
        "expected.json and test_proteins.faa disagree about the planted set: "
        f"only in expected.json: {sorted(set(per) - set(proteins))}; "
        f"only in the FASTA: {sorted(set(proteins) - set(per))}")
    assert expected["hard"]["n_planted_proteins"] == len(proteins)


def test_every_planted_protein_is_present_in_the_genome(proteins):
    """Reverse-translate each protein and look for it in the contigs.

    This is the property the self-test's byte-exact recovery check relies on.
    If it fails here, the genome and the protein file have drifted apart.
    """
    contigs = [s for _, s in read_fasta(GENOME)]
    joined = "\n".join(contigs)

    def revcomp(s: str) -> str:
        return s[::-1].translate(str.maketrans("ACGT", "TGCA"))

    for name, prot in proteins.items():
        dna = "".join(CODON[a] for a in prot)
        assert dna in joined or revcomp(dna) in joined, (
            f"{name} is not present in test_genome.fna on either strand")


def test_planted_coding_blocks_are_preceded_by_an_in_frame_stop(proteins):
    """getorf -find 1 must start the ORF at our ATG, not further upstream."""
    contigs = [s for _, s in read_fasta(GENOME)]
    joined = "\n".join(contigs)

    def revcomp(s: str) -> str:
        return s[::-1].translate(str.maketrans("ACGT", "TGCA"))

    for name, prot in proteins.items():
        dna = "".join(CODON[a] for a in prot)
        for hay, needle in ((joined, dna), (joined, revcomp(dna))):
            i = hay.find(needle)
            if i < 0:
                continue
            if needle == dna:
                upstream = hay[i - 3:i]
            else:
                upstream = revcomp(hay[i + len(needle):i + len(needle) + 3])
            assert upstream in ("TAA", "TAG", "TGA"), (
                f"{name}: expected an in-frame stop immediately upstream of the "
                f"start codon, found {upstream!r}")
            break


def test_proteins_are_back_translatable_and_start_with_M(proteins):
    for name, prot in proteins.items():
        assert prot.startswith("M"), f"{name} does not start with M"
        assert "*" not in prot, f"{name} contains a stop character"
        bad = set(prot) - set(CODON)
        assert not bad, f"{name} has residues that cannot be back-translated: {bad}"


def test_hmm_class_totals_agree_with_the_per_protein_expectations(expected):
    per = expected["hard"]["per_protein"]
    totals: dict[str, int] = {}
    for spec in per.values():
        for cls in spec["hmm_classes"]:
            totals[cls] = totals.get(cls, 0) + 1
    assert totals == expected["hard"]["hmm_class_totals"], (
        "hmm_class_totals does not equal the sum of per_protein hmm_classes. "
        "Since the filler DNA is expected to yield no hits, these must match.")
    assert expected["hard"]["unplanted_orfs_with_any_hmm_hit"] == 0


def test_negative_controls_expect_no_class(expected):
    controls = [n for n, s in expected["hard"]["per_protein"].items()
                if s["is_negative_control"]]
    assert len(controls) >= 2, "at least two negative controls are expected"
    for n in controls:
        assert not expected["hard"]["per_protein"][n]["hmm_classes"], (
            f"{n} is a negative control but expects HMM classes")


def test_lflak_expectations_match_the_motif_regex(expected, proteins):
    """The LxLFLAK expectation is asserted hard by the self-test, so the
    reference positions in expected.json must agree with the shipped pattern."""
    pattern = re.compile("L.L[FYW]LA[KRW]|L[FYW]LA[KRW]")
    for name, spec in expected["hard"]["per_protein"].items():
        found = [m.start() for m in pattern.finditer(proteins[name][:100])]
        assert found == spec["motif_LFLAK_pos"], (
            f"{name}: expected.json says LxLFLAK at {spec['motif_LFLAK_pos']}, "
            f"the pattern finds {found}")


def test_requested_classes_are_all_registered(expected):
    yaml = pytest.importorskip("yaml")
    models = yaml.safe_load((REPO / "config" / "models.yaml").read_text()) or {}
    motifs = yaml.safe_load((REPO / "config" / "motifs.yaml").read_text()) or {}
    known = {"EFFECTORS"} | set((models.get("classes") or {}).keys())
    for m in motifs.get("motifs") or []:
        if m.get("class"):
            known.add(m["class"])
    # motif-only classes (RXLR_NOEER, RXLR_W100, ...) are declared in the
    # class-rule block rather than on an individual motif. Same collection
    # logic as scripts/check_readme.py.
    for key in ("classes", "class_rules", "rules"):
        v = motifs.get(key)
        if isinstance(v, dict):
            known |= set(v.keys())
        elif isinstance(v, list):
            known |= {r.get("name") or r.get("class")
                      for r in v if isinstance(r, dict)}
    missing = [c for c in expected["classes_to_request"] if c not in known]
    assert not missing, f"the self-test requests unregistered class(es): {missing}"


def test_generator_reproduces_the_shipped_files(tmp_path):
    """The seeded generator must still produce exactly what is committed."""
    r = subprocess.run([sys.executable, str(GENERATOR), str(tmp_path)],
                       capture_output=True, text=True)
    assert r.returncode == 0, f"generator failed: {r.stderr[-2000:]}"
    for fn in ("test_genome.fna", "test_proteins.faa", "layout.json"):
        assert (tmp_path / fn).read_text() == (TD / fn).read_text(), (
            f"{fn} regenerated differently from the committed copy - either the "
            f"generator or the committed file has changed")


# --------------------------------------------------------------------------
# make_real_example.py: the region it cuts must not end in the middle of an
# anchored effector gene. The window maximiser on its own will do exactly
# that whenever the densest cluster sits at a window edge, which is how the
# first P. sojae region came out with seven anchors 400 bp from its end.

REAL_GENERATOR = TD / "make_real_example.py"
ANCHOR_FAA = REPO / "data" / "validation" / "crn_haas2009" / "crn_pos_PsG.faa"
REAL_CHECK = REPO / "scripts" / "check_real_example.py"
REAL_REGION = TD / "real" / "psojae_region.fna"


def test_real_example_matches_its_expected_output():
    """getorf + the shipped HMMs on the committed P. sojae region.

    Needs EMBOSS and HMMER but no licensed tool, so it runs on a real
    installation and skips in CI rather than failing there.
    """
    import shutil
    if not REAL_REGION.exists():
        pytest.skip("real example region not present in this checkout")
    for tool in ("getorf", "hmmsearch"):
        if not shutil.which(tool):
            pytest.skip(f"{tool} not on PATH")
    r = subprocess.run([sys.executable, str(REAL_CHECK)],
                       capture_output=True, text=True)
    assert r.returncode == 0, (
        f"the real example no longer matches expected_real.json:\n"
        f"{r.stdout[-3000:]}\n{r.stderr[-1000:]}")


def test_real_example_keeps_flanking_dna_around_every_anchor(tmp_path):
    if not ANCHOR_FAA.exists():
        pytest.skip("curated anchor file not present in this checkout")
    import random

    window, pad = 20_000, 2_000
    prots = [(n, s.strip().rstrip("*")) for n, s in read_fasta(ANCHOR_FAA)]
    seeds = []
    for name, seq in prots:
        if len(seq) < 48:
            continue
        i = int(len(seq) * 0.45)
        s = seq[i:i + 24]
        if len(s) == 24 and set(s) <= set(CODON):
            seeds.append((name, "".join(CODON[c] for c in s)))
        if len(seeds) == 4:
            break
    assert len(seeds) == 4, "not enough clean anchor seeds to build the case"

    # One anchor at 10,000, then three packed just inside pos + window - 2,000,
    # i.e. right against the edge of the window the maximiser will choose.
    rng = random.Random(7)
    scaf = [rng.choice("ACGT") for _ in range(60_000)]
    for (_n, cds), at in zip(seeds, (10_000, 27_500, 27_620, 27_740)):
        scaf[at:at + len(cds)] = list(cds)
    genome = tmp_path / "standin.fna"
    genome.write_text(">NW_test.1 stand-in\n" + "\n".join(
        "".join(scaf[i:i + 70]) for i in range(0, len(scaf), 70)) + "\n")

    out = tmp_path / "real"
    r = subprocess.run([sys.executable, str(REAL_GENERATOR), str(genome),
                        str(out), "--window", str(window), "--pad", str(pad)],
                       capture_output=True, text=True)
    assert r.returncode == 0, f"extractor failed: {r.stderr[-2000:]}"

    prov = json.loads((out / "psojae_region.json").read_text())
    offsets = prov["curated_proteins_in_region"]
    assert len(offsets) >= 2, f"expected several anchors, got {offsets}"
    assert prov["anchors_near_edge"] == [], (
        f"anchors left against a region edge: {prov['anchors_near_edge']}")

    start, end = prov["region_start_1based"] - 1, prov["region_end"]
    length = prov["region_length"]
    for name, off in offsets.items():
        if start > 0:
            assert off >= pad, f"{name} is only {off} bp from the region start"
        if end < prov["scaffold_length"]:
            assert length - off >= pad, (
                f"{name} is only {length - off} bp from the region end")

    assert 1 <= prov["n_loci"] <= prov["n_curated_proteins"]

    seq = "".join(l.strip() for l in (out / "psojae_region.fna").read_text()
                  .splitlines() if not l.startswith(">"))
    assert len(seq) == length
    import hashlib
    assert hashlib.md5(seq.encode()).hexdigest() == prov["region_md5"]
