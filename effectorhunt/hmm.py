"""HMMER3 search against the class model registry, with optional iteration.

Single-pass search is the default. `--iterate N` turns on profile iteration:

    hmmsearch -A hits.sto  ->  hmmbuild  ->  hmmsearch  ->  ...

which raises recall for divergent family members. It also drifts: each round
recruits borderline sequences, those widen the profile, and the wider profile
recruits more. On a six-frame ORF set that feedback is strong.

Three guards, all reported rather than hidden:

* **Separate inclusion threshold.** `--incl-evalue` (default 1e-10) decides
  what is allowed to *rebuild the model*; `--evalue` only decides what is
  *reported*. Inclusion should be stricter than reporting. If you set them
  equal you have removed the guard.
* **Growth cap.** A round that recruits more than `--max-growth` x the current
  member count stops iteration and warns. Runaway recruitment is what model
  corruption looks like from the outside.
* **Provenance.** Every hit records `recruited_at_iter`. Iteration 1 hits are
  the original curated model's; anything from iteration 3+ deserves manual
  inspection before it goes in a table.

Thresholds and database size
----------------------------
An E-value is a p-value multiplied by the size of the database searched, so the
SAME model at the SAME `-E` gets stricter as the database grows. Measured on
this project: identical class models recovered 89% of the curated set in a
129-sequence file and 80% of it in a 3,419-sequence file. Nothing about the
models changed. A 1.9M-ORF genome is another ~2.7 orders of magnitude stricter.

Consequences:

* Sensitivity figures are only comparable between runs on databases of the
  same size. Never quote a benchmark sensitivity as if it applied to a genome.
* `--min-score` (HMMER `-T`) sets a BIT SCORE threshold, which is independent
  of database size and therefore transfers unchanged from benchmark to genome.
  This is why Pfam distributes gathering cutoffs as scores, not E-values.
* `--db-size` (HMMER `-Z`) is the alternative: keep E-values but compute them
  against a fixed asserted database size. Use one or the other.

Neither is free. Removing the size correction removes a real multiple-testing
guard: the same score threshold on 1.9M ORFs will return more absolute false
positives than on 3,419 sequences, because you looked 550x more times. The
right response is to calibrate the score on a set with negatives (see
scripts/calibrate_score.py) and report the expected FP count at genome scale,
not to pretend the correction was unnecessary.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

from .config import Config, ModelSpec
from .utils import LOG, resolve_tool, run

# When iterating in score mode and no explicit inclusion score is given, the
# threshold that rebuilds the model is set this many bits above the reporting
# threshold. Inclusion must be stricter than reporting or the drift guard is
# gone. 10 bits is a ~1000x odds difference, chosen to mirror the default
# E-value pair (report 1e-5, include 1e-10) on the score scale.
_SCORE_INCLUSION_MARGIN = 10.0


@dataclass
class HmmHit:
    seq_id: str
    model: str
    cls: str
    evalue: float
    score: float
    dom_ievalue: float
    dom_score: float
    hmm_from: int
    hmm_to: int
    ali_from: int
    ali_to: int
    coverage: float
    iteration: int = 1          # which search round first reported this hit


# --------------------------------------------------------------------------
# model introspection
# --------------------------------------------------------------------------
def model_has_ga(path: Path) -> bool:
    """Does the HMM carry a Pfam gathering threshold (GA line)?"""
    try:
        with open(path) as fh:
            for line in fh:
                if line.startswith("HMM "):
                    break
                if line.startswith("GA "):
                    return True
    except OSError:
        return False
    return False


def model_length(path: Path) -> Optional[int]:
    try:
        with open(path) as fh:
            for line in fh:
                if line.startswith("LENG"):
                    return int(line.split()[1])
                if line.startswith("HMM "):
                    break
    except (OSError, ValueError):
        return None
    return None


# --------------------------------------------------------------------------
# parsing
# --------------------------------------------------------------------------
def parse_domtblout(path: Path, spec: ModelSpec, qlen: Optional[int] = None,
                    iteration: int = 1) -> List[HmmHit]:
    """Parse `hmmsearch --domtblout`, keeping the best domain per sequence."""
    best: Dict[str, HmmHit] = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < 22:
                continue
            try:
                hit = HmmHit(
                    seq_id=f[0], model=spec.name, cls=spec.cls,
                    evalue=float(f[6]), score=float(f[7]),
                    dom_ievalue=float(f[12]), dom_score=float(f[13]),
                    hmm_from=int(f[15]), hmm_to=int(f[16]),
                    ali_from=int(f[17]), ali_to=int(f[18]),
                    coverage=0.0, iteration=iteration)
            except ValueError:
                continue
            L = qlen or int(f[5])
            if L:
                hit.coverage = round((hit.hmm_to - hit.hmm_from + 1) / L, 4)
            prev = best.get(hit.seq_id)
            if prev is None or hit.dom_score > prev.dom_score:
                best[hit.seq_id] = hit
    return list(best.values())


def _alignment_is_usable(path: Path, min_seqs: int = 2) -> bool:
    """A Stockholm alignment with fewer than 2 sequences cannot rebuild a model."""
    if not path.exists() or path.stat().st_size == 0:
        return False
    n = 0
    try:
        with open(path) as fh:
            for line in fh:
                if line.startswith("#=GS ") and " DE " not in line:
                    n += 1
                elif line.strip() and not line.startswith("#") and not line.startswith("//"):
                    n += 1
                if n >= min_seqs * 2:
                    return True
    except OSError:
        return False
    return n >= min_seqs


# --------------------------------------------------------------------------
# single-pass search
# --------------------------------------------------------------------------
def threshold_flags(spec: ModelSpec, cfg: Config, has_ga: bool,
                    iteration: int, save_alignment: bool) -> (List[str], str):
    """Build the hmmsearch threshold flags. Pure, so it can be tested directly.

    Threshold precedence: explicit bit score > GA > E-value.

    Bit scores and GA cutoffs are INDEPENDENT of database size; E-values are
    not. HMMER multiplies the per-sequence p-value by the number of sequences
    searched, so the same model at the same -E is progressively stricter as the
    database grows. Measured here: identical class models recovered 89% of the
    curated set in a 129-sequence file and 80% in a 3,419-sequence file. On a
    1.9M-ORF genome the same -E is stricter again by ~2.7 orders of magnitude.
    Set --min-score to get a threshold that transfers between database sizes;
    that is exactly why Pfam ships GA cutoffs as scores.

    Returns (flags, human-readable cutoff description).
    """
    flags: List[str] = []
    score = spec.min_score if spec.min_score is not None else cfg.params.hmm_min_score
    score_mode = score is not None
    use_ga = has_ga and not score_mode

    if score_mode:
        dscore = spec.dom_score if spec.dom_score is not None else score
        flags += ["-T", str(score), "--domT", str(dscore)]
        cutoff = f"score>={score} (database-size independent)"
        if has_ga:
            LOG.debug("    %s has a GA cutoff but --min-score overrides it", spec.name)
    elif use_ga and iteration == 1:
        flags += ["--cut_ga"]
        cutoff = "GA (Pfam gathering; database-size independent)"
    else:
        ev = spec.evalue if spec.evalue is not None else cfg.params.hmm_evalue
        dev = spec.dom_evalue if spec.dom_evalue is not None else cfg.params.hmm_dom_evalue
        flags += ["-E", str(ev), "--domE", str(dev)]
        cutoff = f"E<={ev}"
        if cfg.params.hmm_db_size:
            # -Z: compute E-values as if the database held this many sequences,
            # so a run on 3,419 sequences and a run on 1.9M ORFs apply the same
            # effective threshold. Keeps E-value semantics while removing the
            # size dependence.
            flags += ["-Z", str(cfg.params.hmm_db_size)]
            cutoff += f" @ Z={cfg.params.hmm_db_size:,}"

    if save_alignment:
        # --cut_ga already fixes BOTH reporting and inclusion thresholds, and
        # HMMER rejects --incE alongside it. When GA is in use the alignment is
        # therefore built from GA-passing hits, which is stricter than
        # --incl-evalue anyway, so nothing is lost.
        if score_mode:
            # In score mode the inclusion threshold must also be a score, or
            # HMMER would be asked to mix two incomparable scales when deciding
            # which hits rebuild the model.
            inc = cfg.params.hmm_incl_score
            if inc is None:
                inc = score + _SCORE_INCLUSION_MARGIN
            flags += ["--incT", str(inc), "--incdomT", str(inc)]
            cutoff += f", inclusion score>={inc}"
        elif not use_ga or iteration != 1:
            flags += ["--incE", str(cfg.params.hmm_incl_evalue)]
        else:
            cutoff += " (inclusion also GA)"
    return flags, cutoff


def _search_once(faa: Path, model: Path, spec: ModelSpec, outdir: Path,
                 cfg: Config, tag: str, iteration: int,
                 save_alignment: bool = False) -> (List[HmmHit], Optional[Path]):
    exe = resolve_tool("hmmsearch", cfg.tools.hmmsearch)
    outdir.mkdir(parents=True, exist_ok=True)
    dom = outdir / f"{tag}.domtbl"
    tbl = outdir / f"{tag}.tbl"
    log = outdir / f"{tag}.out"
    aln = outdir / f"{tag}.sto" if save_alignment else None

    cmd = [exe, "--cpu", str(cfg.params.threads),
           "--domtblout", str(dom), "--tblout", str(tbl), "-o", str(log)]

    if spec.use_ga is None:      # auto-detect
        has_ga = cfg.params.use_ga_when_available and model_has_ga(model)
    else:                        # explicit per-model override, either way
        has_ga = spec.use_ga
    flags, cutoff = threshold_flags(spec, cfg, has_ga, iteration, aln is not None)
    cmd += flags
    if aln is not None:
        cmd += ["-A", str(aln)]

    cmd += [str(model), str(faa)]
    LOG.info("  hmmsearch iter %d  model=%-22s cutoff=%s", iteration, spec.name, cutoff)
    run(cmd)
    hits = parse_domtblout(dom, spec, qlen=model_length(model), iteration=iteration)
    LOG.info("    -> %s hits", f"{len(hits):,}")
    return hits, aln


def search_model(faa: Path, spec: ModelSpec, outdir: Path, cfg: Config) -> List[HmmHit]:
    """Search one model, iterating if `params.hmm_iterations` > 1."""
    n_iter = max(1, int(cfg.params.hmm_iterations))
    sub = outdir / f"{spec.cls}__{spec.name}"
    sub.mkdir(parents=True, exist_ok=True)

    if n_iter == 1:
        hits, _ = _search_once(faa, spec.path, spec, sub, cfg, "iter1", 1, False)
        return hits

    hmmbuild = resolve_tool("hmmbuild", cfg.tools.hmmbuild)
    model = spec.path
    merged: Dict[str, HmmHit] = {}
    LOG.info("  iterating %s up to %d rounds (incl E<=%g, growth cap x%.1f)",
             spec.name, n_iter, cfg.params.hmm_incl_evalue, cfg.params.hmm_max_growth)

    for it in range(1, n_iter + 1):
        hits, aln = _search_once(faa, model, spec, sub, cfg, f"iter{it}", it,
                                 save_alignment=(it < n_iter))
        new = [h for h in hits if h.seq_id not in merged]
        for h in hits:
            if h.seq_id not in merged:
                merged[h.seq_id] = h        # keep the earliest iteration seen

        LOG.info("    iteration %d: %s hits, %s new (total %s)",
                 it, f"{len(hits):,}", f"{len(new):,}", f"{len(merged):,}")

        if it == n_iter:
            break
        if not new:
            LOG.info("    converged at iteration %d", it)
            break

        # Diminishing returns. The growth cap below only catches EXPLOSIVE
        # drift; it is blind to slow creep, where each round adds a handful of
        # sequences indefinitely while the profile quietly broadens. Observed
        # on a real run: WY added 3-5 hits per round for seven consecutive
        # rounds without ever converging, and the round total climbed from 166
        # to 191. Those late recruits have no evidence behind them beyond not
        # being random.
        frac = len(new) / max(1, len(merged))
        if cfg.params.hmm_min_new_frac and frac < cfg.params.hmm_min_new_frac:
            LOG.info(
                "    stopping at iteration %d: only %d new (%.1f%% of %d), below "
                "the --min-new-frac %.0f%% threshold. Further rounds would be "
                "slow drift, not discovery.",
                it, len(new), 100 * frac, len(merged),
                100 * cfg.params.hmm_min_new_frac)
            break

        prior = len(merged) - len(new)
        if prior and len(new) > cfg.params.hmm_max_growth * prior:
            LOG.warning(
                "    STOPPING: iteration %d recruited %s new sequences against a "
                "prior set of %s (>%.1fx). This is what profile drift looks like; "
                "hits from this round are reported but flagged recruited_at_iter=%d.",
                it, f"{len(new):,}", f"{prior:,}", cfg.params.hmm_max_growth, it)
            break
        if aln is None or not _alignment_is_usable(aln):
            LOG.warning("    stopping: iteration %d produced no usable alignment "
                        "at inclusion E<=%g", it, cfg.params.hmm_incl_evalue)
            break

        model = sub / f"iter{it + 1}.hmm"
        try:
            run([hmmbuild, "-n", f"{spec.name}_it{it + 1}", "--amino",
                 str(model), str(aln)])
        except RuntimeError as e:
            LOG.warning("    hmmbuild failed at iteration %d (%s); stopping", it, e)
            break

    counts: Dict[int, int] = {}
    for h in merged.values():
        counts[h.iteration] = counts.get(h.iteration, 0) + 1
    LOG.info("  %s: %s hits total, by iteration: %s", spec.name, f"{len(merged):,}",
             ", ".join(f"{k}:{v:,}" for k, v in sorted(counts.items())))
    return list(merged.values())


def search_all(faa: Path, specs: List[ModelSpec], outdir: Path,
               cfg: Config) -> Dict[str, List[HmmHit]]:
    """Return {seq_id: [HmmHit, ...]} across every requested model."""
    missing = [s for s in specs if not s.path.exists()]
    usable = [s for s in specs if s.path.exists()]
    for s in missing:
        LOG.warning("model file not found, skipping: %s (class %s). Drop it into "
                    "models/ or remove the entry from config/models.yaml.",
                    s.path, s.cls)
    if specs and not usable:
        raise FileNotFoundError(
            "None of the HMM models for the requested class(es) are on disk:\n  "
            + "\n  ".join(str(m.path) for m in missing)
            + "\nDrop the .hmm files into models/ or edit config/models.yaml.")
    specs = usable

    per_seq: Dict[str, List[HmmHit]] = {}
    for spec in specs:
        for hit in search_model(faa, spec, outdir, cfg):
            per_seq.setdefault(hit.seq_id, []).append(hit)
    return per_seq
