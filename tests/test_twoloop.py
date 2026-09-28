"""End-to-end SOFTWARE tests on synthetic families (needs hmmer, cd-hit, mafft, getorf).
These prove the loops behave as specified; they are not biological validation."""
import json, shutil, subprocess, sys
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
TOOLS = ["hmmsearch", "hmmbuild", "cd-hit", "mafft", "getorf"]
pytestmark = pytest.mark.skipif(any(shutil.which(t) is None for t in TOOLS), reason="tools missing")

YAML = """defaults: {{calibration_shuffles: 3, max_expected_fp: 0, discovery_decoy_seed: 202}}
classes:
  RXLR:
    library: lib/SYN.hmmlib
    manifest: lib/SYN.manifest.json
    motif: {{regex: "R.LR", window: [1, 100]}}
    iterate: true
    max_iterations: 10
    min_cluster_size: 3
    cdhit_c: {c}
    bitscore: null
    build: {{seeds: seeds.faa, pool: pool.faa, evalue: 1.0e-5, cdhit_c: 0.9,
            min_cluster_size: 3, max_iterations: 20, growth_cap: {cap}}}
"""


def cli(*a):
    return subprocess.run([sys.executable, "-m", "effectorhunt.twoloop", *map(str, a)],
                          cwd=ROOT, capture_output=True, text=True)


@pytest.fixture(scope="module")
def syn(tmp_path_factory):
    d = tmp_path_factory.mktemp("syn")
    subprocess.run([sys.executable, ROOT / "tests/make_synthetic.py", d], check=True)
    return d


def _build(d, cap):
    (d / "models.yaml").write_text(YAML.format(c=0.4, cap=cap))
    shutil.rmtree(d / "lib", ignore_errors=True)
    r = cli("build", "--models", d / "models.yaml", "--cls", "RXLR", "--outdir", d / "lib",
            "--name", "SYN", "--threads", 2)
    return r, (json.loads((d / "lib/SYN.report.json").read_text()) if r.returncode == 0 else None)


def test_growth_cap_stops_and_does_not_merge(syn):
    r, rep = _build(syn, 1.0)
    assert r.returncode == 0, r.stderr
    assert rep["stop_reason"] == "growth above cap"
    assert len(rep["iterations"]) == 1


def test_build_converges_merges_and_freezes(syn):
    r, rep = _build(syn, 10.0)
    assert r.returncode == 0, r.stderr
    assert rep["stop_reason"].startswith("converged")
    its = rep["iterations"]
    assert its[-1]["confirmed_new"] == 0
    assert all(b["seeds"] >= a["seeds"] for a, b in zip(its, its[1:]))   # merged, never replaced
    assert cli("verify", "--manifest", syn / "lib/SYN.manifest.json").returncode == 0


def test_discover_iterative_vs_single_and_frozen_untouched(syn):
    before = (syn / "lib/SYN.hmmlib").read_bytes()
    for flag, name in (([], "it"), (["--single-pass"], "sp")):
        r = cli("discover", syn / "target.faa", "--models", syn / "models.yaml",
                "--outdir", syn / name, "--threads", 2, *flag)
        assert r.returncode == 0, r.stderr
    assert (syn / "lib/SYN.hmmlib").read_bytes() == before
    s_it = json.loads((syn / "it/summary.json").read_text())["classes"]["RXLR"]
    s_sp = json.loads((syn / "sp/summary.json").read_text())["classes"]["RXLR"]
    assert s_sp["stop_reason"].startswith("single pass")
    assert s_it["threshold_bits"] > 0          # calibration never silently disables T
    assert s_it["n_calls"] >= s_sp["n_calls"]
    hdr = (syn / "it/results_final.tsv").read_text().splitlines()[0].split("\t")
    for col in ("recruit_iteration", "secreted", "effectorp", "motif"):
        assert col in hdr
    # motif-less family members are CALLED (gate off) but never RECRUITED
    calls = (syn / "it/RXLR.faa").read_text()
    assert "nomotif" in calls
    for rec in (syn / "it/work/RXLR").glob("recruits_iter*.faa"):
        assert "nomotif" not in rec.read_text()


def test_genome_input_via_getorf(syn):
    r = cli("discover", syn / "genome.fna", "--models", syn / "models.yaml",
            "--outdir", syn / "g", "--threads", 2)
    assert r.returncode == 0, r.stderr
    sys.path.insert(0, str(ROOT))
    from effectorhunt.twoloop.seqio import read_fasta
    tgt, calls = read_fasta(syn / "target.faa"), read_fasta(syn / "g/RXLR.faa")
    emb = (syn / "genome_truth.ids").read_text().split()
    assert sum(any(tgt[e] in c for c in calls.values()) for e in emb) == len(emb)


def test_secretome_logic(tmp_path):
    from effectorhunt.twoloop.secretome import annotate
    (tmp_path / "sp").write_text("# SignalP-5.0\n# ID\tPrediction\tSP\tTAT\tLIPO\tOTHER\tCS\n"
                                 "a\tSP(Sec/SPI)\t0.9\t0\t0\t0.1\tCS pos: 20-21. VSA-QD. Pr: 0.8\n"
                                 "b\tSP(Sec/SPI)\t0.9\t0\t0\t0.1\tCS pos: 22-23. A-A. Pr: 0.7\n"
                                 "c\tOTHER\t0.01\t0\t0\t0.99\t\n")
    (tmp_path / "tm").write_text("a\tlen=200\tExpAA=20\tFirst60=19\tPredHel=1\tTopology=i5-24o\n"
                                 "b\tlen=300\tExpAA=40\tFirst60=19\tPredHel=2\tTopology=i5-24o150-172i\n"
                                 "c\tlen=100\tExpAA=0\tFirst60=0\tPredHel=0\tTopology=o\n")
    a = annotate(["a", "b", "c"], signalp_out=tmp_path / "sp", tm_out=tmp_path / "tm")
    assert a["a"]["secreted"] == "yes"   # helix inside the SP is ignored
    assert a["b"]["secreted"] == "no"    # real TM helix after the SP
    assert a["c"]["secreted"] == "no"
    assert annotate(["a"])["a"]["secreted"] == "NA"   # never guessed without tools


def test_mcnemar(tmp_path):
    from effectorhunt.twoloop.bench import mcnemar
    (tmp_path / "t").write_text("\n".join(f"s{i}" for i in range(20)))
    (tmp_path / "a").write_text("\n".join(f"s{i}" for i in range(15)))
    (tmp_path / "b").write_text("\n".join(f"s{i}" for i in range(5)))
    r = mcnemar(tmp_path / "a", tmp_path / "b", tmp_path / "t")
    assert r["only_a"] == 10 and r["only_b"] == 0 and r["p_exact_two_sided"] < 0.01
