"""Panel (a): offline iterative library build, run once per class.

The loop itself lives in `inflate.py` and is shared with panel (b). This module
is the library-side adapter: it assembles the search database, sets the guard
policy, and turns the loop's rounds into the frozen artefact
(`.hmmlib` + `.manifest.json` + `.report.json` + `.train.faa`).

Recruitment rule, enforced in `inflate.inflate()`:

    confirmed new hit = (E <= evalue) AND class motif AND NOT already a seed

Guard policy, enforced by `inflate._library_guards`:

    continue = new hits > 0 AND NOT decoy recruited AND NOT growth above cap
               AND NOT max iterations reached  [AND NOT gate rate < floor]

Seeds are MERGED (never replaced). A round that trips a guard is reported but
NOT merged, so the frozen library is always the last clean profile set.
"""
import datetime as dt
import json
import os
import shutil
import stat
from pathlib import Path

from . import __version__
from .inflate import LIBRARY, Guards, Layout, inflate
from .motifs import motif_label, motif_needs_cleavage
from .secretome import parse_signalp5
from .seqio import read_fasta, write_fasta
from .tools import count_profiles, sha256, shuffle_fasta


def _probe_versions():
    """External tools whose version changes a built library. Never raises."""
    try:
        from ..versions import probe
        return probe(["mafft", "cd-hit", "hmmbuild", "hmmsearch", "signalp"])
    except Exception:
        return {}


DEFAULTS = dict(cdhit_c=0.9, min_cluster_size=3, evalue=1e-5, max_iterations=20,
                growth_cap=1.0, min_gate_rate=None, aligner="mafft", decoy_seed=101)


def _layout(work: Path, name: str) -> Layout:
    """Round N searches profiles trained at the end of round N-1, so the
    library loop names them for the round that will use them (`rebuild_index`
    below is `n -> n + 1`). `iter1/` therefore holds the bootstrap profiles."""
    d = lambda i: work / f"iter{i}"
    return Layout(
        search_lib=lambda i: d(i) / "search.hmm",
        search_tbl=lambda i: d(i) / "hits.tbl",
        members_faa=lambda i: d(i) / "seeds.faa",
        cdhit_dir=lambda i: d(i) / "cdhit",
        hmm_dir=lambda i: d(i) / "hmm",
        profile_name=lambda i, c: f"{name}_i{i}_c{c}",
        working_prefix="",          # no frozen library on this side
    )


def build_library(cls: str, seeds_faa: Path, pool_faa: Path, outdir: Path, name: str,
                  motif=None, threads: int = 8, training_species=None,
                  signalp_out=None, **params):
    """signalp_out: SignalP 5.0 short output covering the pool AND the seeds.
    Required if the class motif has a cleavage anchor; the build refuses to run
    without it rather than silently gating on nothing. Supply a cached run - the
    pool does not change between builds, so SignalP is paid for once."""
    p = {**DEFAULTS, **{k: v for k, v in params.items() if v is not None}}
    outdir = Path(outdir)
    work = outdir / f"{name}.build"
    work.mkdir(parents=True, exist_ok=True)

    seeds = read_fasta(seeds_faa)
    pool = read_fasta(pool_faa)
    # search space = pool + seeds not in pool + one composition-matched decoy copy
    db = work / "search_db.faa"
    decoy = work / "decoy.faa"
    real = dict(pool)
    real.update({k: v for k, v in seeds.items() if k not in real})
    write_fasta(work / "real.faa", real.items())
    shuffle_fasta(work / "real.faa", decoy, seed=p["decoy_seed"])
    with open(db, "w") as out:
        out.write((work / "real.faa").read_text())
        out.write(decoy.read_text())
    all_seqs = {**real, **read_fasta(decoy)}

    # --- cleavage sites, for cleavage-anchored motif rules ------------------
    cleavage = None
    if motif_needs_cleavage(motif):
        if not signalp_out:
            raise RuntimeError(
                f"class {cls}: the motif rule is cleavage-anchored "
                f"({motif_label(motif)}) but no --signalp-out was given. Run "
                f"SignalP 5.0 over the pool once and pass its *_summary.signalp5; "
                f"building without it would gate on an anchor that is never "
                f"resolved and silently recruit the wrong sequences.")
        cleavage = {k: v for k, v in parse_signalp5(signalp_out).items() if v is not None}
        covered = len(set(cleavage) & set(real))
        missing = [k for k in real if k not in cleavage]
        p["signalp_out"] = str(signalp_out)
        p["signalp_sha256"] = sha256(Path(signalp_out))
        p["n_with_cleavage_site"] = covered
        p["n_without_cleavage_site"] = len(missing)

    res = inflate(
        mode=LIBRARY,
        members=seeds,
        frozen_profiles=None,
        db=db,
        all_seqs=all_seqs,
        threshold=("evalue", p["evalue"]),
        Z=len(real),                      # decoys must not move the threshold
        motif=motif,
        guards=Guards(max_iterations=p["max_iterations"],
                      min_cluster_size=p["min_cluster_size"],
                      cdhit_c=p["cdhit_c"], aligner=p["aligner"],
                      growth_cap=p["growth_cap"],
                      min_gate_rate=p["min_gate_rate"],
                      sort_cluster_members=False),
        layout=_layout(work, name),
        rebuild_index=lambda n: n + 1,
        cleavage=cleavage,
        threads=threads,
    )

    iterations = [dict(iteration=r.iteration, seeds=r.n_members, clusters=r.n_clusters,
                       profiles=r.n_profiles, hits=r.n_hits, decoy_hits=r.n_decoy_hits,
                       gate_rate=r.gate_rate, confirmed_new=r.n_recruits,
                       decoy_recruited=r.n_decoy_recruits, growth=r.growth)
                  for r in res.rounds]
    report = dict(name=name, cls=cls, params=p, motif=motif,
                  motif_rule=motif_label(motif), iterations=iterations,
                  stop_reason=res.stop, converged=res.converged)

    if res.profiles is None:
        raise RuntimeError(f"build produced no library: {res.stop}")

    hmmlib = outdir / f"{name}.hmmlib"
    if hmmlib.exists():
        os.chmod(hmmlib, stat.S_IWUSR | stat.S_IRUSR)
    shutil.copy(res.profiles, hmmlib)
    write_fasta(outdir / f"{name}.train.faa", res.members.items())
    manifest = dict(
        name=name, cls=cls, status="frozen", tool_version=__version__,
        tool_versions=_probe_versions(),
        created=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        n_profiles=count_profiles(hmmlib), sha256=sha256(hmmlib),
        training_species=training_species or [],
        n_training_sequences=len(res.members),
        inputs=dict(seeds=str(seeds_faa), seeds_sha256=sha256(seeds_faa),
                    pool=str(pool_faa), pool_sha256=sha256(pool_faa)),
        per_iteration=[{k: r[k] for k in ("iteration", "seeds", "profiles", "confirmed_new")}
                       for r in iterations],
        params=p, motif=motif, motif_rule=motif_label(motif), stop_reason=res.stop)
    (outdir / f"{name}.manifest.json").write_text(json.dumps(manifest, indent=2))
    (outdir / f"{name}.report.json").write_text(json.dumps(report, indent=2))
    os.chmod(hmmlib, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)  # frozen
    return manifest
