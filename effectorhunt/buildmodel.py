"""`effectorhunt build-model` - iterative HMM training from a seed effector set.

This replaces the Downstream/ Snakemake workflow (`newmotif_pred` + `iteration.py`)
that produced `128_CRN_model.hmm`:

    seeds -> CD-HIT -> clusters (>= min size) -> MSA -> hmmbuild
                                                          |
                                 +------------------------+
                                 v
                          hmmsearch vs SEARCH DB
                                 |
                    new hits --> union with seeds --> repeat
                                 |
                          converged --> combined .hmm

Three deliberate differences from the original Snakemake, each of which
changes the result:

1. **The search database is a real database.** The original searched the
   cluster HMMs against `all_128_effectors_fix.fa` - the same sequences the
   models were built from - so iteration could never recruit anything new and
   "convergence" was guaranteed by construction. Here `--db` is required and
   should be a proteome or ORF set.

2. **Seeds are unioned, not replaced.** The original set
   `prev_fasta = out_fasta`, so any seed its own model failed to re-detect was
   silently dropped from the next round and the model could drift away from
   the family it was trained on. Here each round trains on `seeds | hits`.

3. **hmmsearch results come from `--tblout`, with an E-value cutoff.** The
   original ran bare `hmmsearch` (default E=10) and scraped column 1 of the
   human-readable output with awk, which harvests header text, score-table
   rows and alignment lines as if they were sequence IDs.
"""
from __future__ import annotations

import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set

from .utils import LOG, Record, read_fasta, resolve_tool, run, write_fasta


# ==========================================================================
# CD-HIT
# ==========================================================================
def parse_clstr(path: Path) -> Dict[str, List[str]]:
    """Parse a CD-HIT `.clstr` file -> {cluster_id: [member_id, ...]}.

    >Cluster 0
    0       123aa, >seqA... *
    1       120aa, >seqB... at 95.00%
    """
    clusters: Dict[str, List[str]] = {}
    current: Optional[str] = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">Cluster"):
                current = line.replace(">Cluster", "").strip()
                clusters[current] = []
            elif ">" in line and current is not None:
                sid = line.split(">", 1)[1].split("...")[0].strip()
                if sid:
                    clusters[current].append(sid)
    return clusters


def run_cdhit(fasta: Path, outdir: Path, identity: float, threads: int,
              cdhit_bin: Optional[str] = None) -> Path:
    exe = resolve_tool(cdhit_bin or "cd-hit")
    outdir.mkdir(parents=True, exist_ok=True)
    out_fa = outdir / "clustered.fasta"
    # -d 0 keeps the full header; without it CD-HIT truncates IDs at 20 chars
    # and cluster members can no longer be matched back to the FASTA.
    word = 5 if identity >= 0.7 else (4 if identity >= 0.6 else 3)
    run([exe, "-i", str(fasta), "-o", str(out_fa),
         "-c", str(identity), "-d", "0", "-n", str(word), "-T", str(threads)])
    clstr = Path(str(out_fa) + ".clstr")
    if not clstr.exists():
        raise RuntimeError(f"CD-HIT produced no .clstr file next to {out_fa}")
    return clstr


# ==========================================================================
# alignment
# ==========================================================================
def align(fasta: Path, out_aln: Path, aligner: str, threads: int,
          bin_path: Optional[str] = None) -> bool:
    """Align a cluster. Returns False if the cluster was too small to align."""
    n = sum(1 for _ in read_fasta(fasta))
    if n < 2:
        out_aln.parent.mkdir(parents=True, exist_ok=True)
        out_aln.write_text(f"# skipped: cluster has {n} sequence(s)\n")
        return False
    out_aln.parent.mkdir(parents=True, exist_ok=True)
    if aligner == "mafft":
        exe = resolve_tool(bin_path or "mafft")
        run([exe, "--auto", "--quiet", "--thread", str(threads), str(fasta)],
            stdout_path=out_aln)
    elif aligner == "clustalw":
        exe = resolve_tool(bin_path or "clustalw")
        run([exe, f"-INFILE={fasta}", f"-OUTFILE={out_aln}", "-OUTPUT=CLUSTAL"])
    elif aligner == "muscle":
        exe = resolve_tool(bin_path or "muscle")
        run([exe, "-align", str(fasta), "-output", str(out_aln)])
    else:
        raise ValueError(f"unknown aligner: {aligner}")
    return True


# ==========================================================================
# HMMER
# ==========================================================================
def hmmbuild(aln: Path, out_hmm: Path, name: str,
             bin_path: Optional[str] = None) -> bool:
    if aln.read_text(errors="ignore").startswith("# skipped"):
        return False
    exe = resolve_tool(bin_path or "hmmbuild")
    out_hmm.parent.mkdir(parents=True, exist_ok=True)
    run([exe, "-n", name, "--amino", str(out_hmm), str(aln)])
    return True


def parse_tblout(path: Path, max_evalue: float) -> Dict[str, float]:
    """Parse `hmmsearch --tblout` -> {target_id: best full-sequence E-value}."""
    hits: Dict[str, float] = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < 6:
                continue
            try:
                ev = float(f[4])
            except ValueError:
                continue
            if ev > max_evalue:
                continue
            sid = f[0]
            if sid not in hits or ev < hits[sid]:
                hits[sid] = ev
    return hits


def hmmsearch(hmm: Path, db: Path, out_tbl: Path, evalue: float, threads: int,
              bin_path: Optional[str] = None) -> Dict[str, float]:
    exe = resolve_tool(bin_path or "hmmsearch")
    out_tbl.parent.mkdir(parents=True, exist_ok=True)
    run([exe, "--cpu", str(threads), "-E", str(evalue),
         "--tblout", str(out_tbl), "-o", str(out_tbl.with_suffix(".out")),
         str(hmm), str(db)])
    return parse_tblout(out_tbl, evalue)


# ==========================================================================
# driver
# ==========================================================================
@dataclass
class IterationStat:
    iteration: int
    n_training: int
    n_clusters_kept: int
    n_clusters_total: int
    n_models: int
    n_hits: int
    n_new: int


@dataclass
class BuildResult:
    combined_hmm: Optional[Path] = None
    final_fasta: Optional[Path] = None
    converged: bool = False
    iterations: List[IterationStat] = field(default_factory=list)


def build_model(seeds: Path, db: Path, outdir: Path, *,
                cls_name: str = "CUSTOM",
                identity: float = 0.9,
                min_cluster_size: int = 10,
                aligner: str = "mafft",
                evalue: float = 1e-5,
                max_iters: int = 20,
                threads: int = 8,
                bins: Optional[Dict[str, str]] = None) -> BuildResult:
    bins = bins or {}
    outdir.mkdir(parents=True, exist_ok=True)
    result = BuildResult()

    seed_records = {r.id: r for r in read_fasta(seeds)}
    if not seed_records:
        raise RuntimeError(f"no sequences in seed file {seeds}")
    db_records = {r.id: r for r in read_fasta(db)}
    if not db_records:
        raise RuntimeError(f"no sequences in search database {db}")
    LOG.info("build-model: %d seeds, %d database sequences, class=%s",
             len(seed_records), len(db_records), cls_name)

    if set(seed_records) <= set(db_records) and len(db_records) <= len(seed_records) * 1.05:
        LOG.warning(
            "The search database looks like the seed set itself (%d db vs %d seeds). "
            "Iteration cannot recruit anything new - pass a proteome or ORF set "
            "with --db instead.", len(db_records), len(seed_records))

    current: Dict[str, Record] = dict(seed_records)
    hmms: List[Path] = []

    for it in range(1, max_iters + 1):
        LOG.info("=" * 60)
        LOG.info("iteration %d  (%d sequences in training set)", it, len(current))
        itdir = outdir / f"iter{it:02d}"
        itdir.mkdir(parents=True, exist_ok=True)

        train_fa = itdir / "training.faa"
        write_fasta(train_fa, current.values())

        # --- cluster ------------------------------------------------------
        clstr = run_cdhit(train_fa, itdir / "cdhit", identity, threads,
                          bins.get("cd-hit"))
        clusters = parse_clstr(clstr)
        kept = {cid: m for cid, m in clusters.items() if len(m) >= min_cluster_size}
        LOG.info("  CD-HIT c=%.2f -> %d clusters, %d with >= %d members",
                 identity, len(clusters), len(kept), min_cluster_size)
        if not kept:
            raise RuntimeError(
                f"No cluster reached --min-cluster-size {min_cluster_size} "
                f"(largest was {max((len(m) for m in clusters.values()), default=0)}). "
                f"Lower --min-cluster-size or raise --identity."
            )

        # --- per-cluster MSA + hmmbuild -----------------------------------
        hmms = []
        for cid, members in sorted(kept.items(), key=lambda kv: int(kv[0])):
            recs = [current[m] for m in members if m in current]
            if len(recs) < 2:
                continue
            cfa = itdir / "clusters" / f"cluster_{cid}.fa"
            write_fasta(cfa, recs)
            aln = itdir / "aln" / f"cluster_{cid}.aln"
            if not align(cfa, aln, aligner, threads, bins.get(aligner)):
                continue
            hmm = itdir / "hmm" / f"cluster_{cid}.hmm"
            if hmmbuild(aln, hmm, f"{cls_name}_c{cid}", bins.get("hmmbuild")):
                hmms.append(hmm)
        LOG.info("  built %d cluster HMMs", len(hmms))
        if not hmms:
            raise RuntimeError("no HMMs could be built - check the aligner output")

        # --- search -------------------------------------------------------
        all_hits: Dict[str, float] = {}
        for hmm in hmms:
            tbl = itdir / "hmmsearch" / (hmm.stem + ".tbl")
            for sid, ev in hmmsearch(hmm, db, tbl, evalue, threads,
                                     bins.get("hmmsearch")).items():
                if sid not in all_hits or ev < all_hits[sid]:
                    all_hits[sid] = ev
        LOG.info("  hmmsearch E<=%g -> %d unique hits in the database",
                 evalue, len(all_hits))

        # --- union, not replacement ---------------------------------------
        new_ids = {sid for sid in all_hits if sid not in current}
        for sid in new_ids:
            current[sid] = db_records[sid]

        result.iterations.append(IterationStat(
            iteration=it, n_training=len(current), n_clusters_kept=len(kept),
            n_clusters_total=len(clusters), n_models=len(hmms),
            n_hits=len(all_hits), n_new=len(new_ids)))
        LOG.info("  %d newly recruited sequence(s)", len(new_ids))

        if not new_ids:
            LOG.info("Converged at iteration %d", it)
            result.converged = True
            break

    if not result.converged:
        LOG.warning("Reached --max-iters (%d) without convergence; the model is "
                    "usable but is not stable.", max_iters)

    _finalise(hmms, current, outdir, cls_name, result)
    return result


def _finalise(hmms: Sequence[Path], members: Dict[str, Record], outdir: Path,
              cls_name: str, result: BuildResult) -> None:
    combined = outdir / f"{cls_name}_model.hmm"
    with open(combined, "w") as out:
        for h in hmms:
            out.write(Path(h).read_text())
    final_fa = outdir / f"{cls_name}_members.faa"
    write_fasta(final_fa, members.values())
    result.combined_hmm = combined
    result.final_fasta = final_fa

    LOG.info("Combined model  -> %s  (%d profiles)", combined, len(hmms))
    LOG.info("Family members  -> %s  (%d sequences)", final_fa, len(members))
    LOG.warning(
        "The combined model has NO gathering threshold. Before using it for "
        "counts, calibrate an E-value against a held-out positive/negative set "
        "and record it in config/models.yaml.")

    if shutil.which("hmmpress"):
        try:
            run([resolve_tool("hmmpress"), "-f", str(combined)])
            LOG.info("hmmpress OK - the model can be used with hmmscan too")
        except RuntimeError as e:
            LOG.debug("hmmpress failed (harmless): %s", e)
