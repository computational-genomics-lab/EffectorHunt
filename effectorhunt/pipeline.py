"""Three resumable stages, inside one output directory per genome.

    stage 1  secretome   getorf -> SignalP -> TM filter     -> secretome.faa
    stage 2  effectors   EffectorP 3.0 on the secretome     -> effectors.faa
    stage 3  classify    HMM + motif scan                   -> tables + FASTA

Each stage persists its per-sequence calls as TSV next to a JSON manifest, so
stage 3 can rebuild the full report without re-running SignalP. Re-running
stage 3 with a different `--evalue` or a different `--classes` selection costs
seconds, not hours.

Topology note (unchanged): by default stage 3 searches the class HMMs against
the FULL ORF set from stage 1, not only the EffectorP-positive set, because
CRN effectors frequently lack a signal peptide and WYL proteins are largely
intracellular. `--strict` restricts the search to stage 2's output.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Set

from . import hmm as hmm_mod
from . import motifs as motif_mod
from . import predictors as pred
from .config import Config
from .orf import call_orfs, is_nucleotide, parse_getorf_header
from .report import write_outputs
from .stages import (CLASSIFY, EFFECTORS, SECRETOME, Manifest, StageError,
                     is_current, require, stage_params)
from .utils import (LOG, Record, count_fasta, load_id_map, read_fasta,
                    remap_ids, subset_fasta)

EFFECTOR_KEY = "EFFECTORS"


# ==========================================================================
# persistence of per-sequence calls
# ==========================================================================
def _write_tsv(path: Path, header: List[str], rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join("" if v is None else str(v) for v in r) + "\n")


def _read_tsv(path: Path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            yield dict(zip(header, line.rstrip("\n").split("\t")))


def _f(v):
    return float(v) if v not in ("", None) else None


def _i(v):
    return int(v) if v not in ("", None) else None


def save_sp(path: Path, calls: Dict[str, pred.SPResult]) -> None:
    _write_tsv(path, ["id", "has_sp", "sp_type", "cs_position", "sp_score",
                      "sp_prob", "tool"],
               ((k, int(v.has_sp), v.sp_type, v.cs_position, v.sp_score,
                 v.sp_prob, v.tool) for k, v in sorted(calls.items())))


def load_sp(path: Path) -> Dict[str, pred.SPResult]:
    out: Dict[str, pred.SPResult] = {}
    for d in _read_tsv(path):
        out[d["id"]] = pred.SPResult(
            has_sp=d["has_sp"] == "1", sp_type=d["sp_type"] or "OTHER",
            cs_position=_i(d["cs_position"]), sp_score=_f(d["sp_score"]),
            sp_prob=_f(d.get("sp_prob", "")), tool=d["tool"])
    return out


def save_tm(path: Path, calls: Dict[str, pred.TMResult]) -> None:
    _write_tsv(path, ["id", "n_helices", "topology", "exp_aa", "first60",
                      "helix_starts", "tool"],
               ((k, v.n_helices, v.topology, v.exp_aa, v.first60,
                 ",".join(str(s) for s in v.helix_starts), v.tool)
                for k, v in sorted(calls.items())))


def load_tm(path: Path) -> Dict[str, pred.TMResult]:
    out: Dict[str, pred.TMResult] = {}
    for d in _read_tsv(path):
        out[d["id"]] = pred.TMResult(
            n_helices=_i(d["n_helices"]) or 0, topology=d["topology"],
            exp_aa=_f(d["exp_aa"]), first60=_f(d["first60"]), tool=d["tool"],
            helix_starts=[int(x) for x in d["helix_starts"].split(",") if x])
    return out


def save_ep(path: Path, calls: Dict[str, pred.EPResult]) -> None:
    _write_tsv(path, ["id", "call", "is_effector", "cytoplasmic", "apoplastic",
                      "non_effector"],
               ((k, v.call, int(v.is_effector), v.cytoplasmic, v.apoplastic,
                 v.non_effector) for k, v in sorted(calls.items())))


def load_ep(path: Path) -> Dict[str, pred.EPResult]:
    out: Dict[str, pred.EPResult] = {}
    for d in _read_tsv(path):
        out[d["id"]] = pred.EPResult(
            is_effector=d["is_effector"] == "1", call=d["call"],
            cytoplasmic=_f(d["cytoplasmic"]), apoplastic=_f(d["apoplastic"]),
            non_effector=_f(d["non_effector"]))
    return out


def coords_from_id_map(id_map_tsv: Path) -> Dict[str, Dict[str, object]]:
    """Rebuild getorf contig/coordinates from the stored original headers.

    Lets stage 3 report coordinates without keeping the raw getorf FASTA.
    """
    out: Dict[str, Dict[str, object]] = {}
    for d in _read_tsv(id_map_tsv):
        rec = Record(d["original_id"], d.get("original_description", "") or "", "")
        out[d["original_id"]] = parse_getorf_header(rec)
    return out


# ==========================================================================
# STAGE 1 - secretome
# ==========================================================================
def stage_secretome(genome: Path, outdir: Path, cfg: Config,
                    force: bool = False) -> Manifest:
    p = cfg.params
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    if not force and is_current(outdir, SECRETOME, p):
        m = Manifest.load(outdir, SECRETOME)
        LOG.info("stage 1 (secretome) up to date - reusing %s secreted sequences "
                 "(--force to redo)", f"{m.counts.get('secreted', 0):,}")
        return m

    work = outdir / "intermediate"
    if force:
        # --force must actually redo the work, not resume from cached chunks.
        import shutil
        shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)
    LOG.info("--- stage 1/3: secretome ---")

    # 1a. ORFs -------------------------------------------------------------
    if is_nucleotide(genome):
        LOG.info("nucleotide input -> getorf")
        prot_raw = call_orfs(Path(genome), work / "01_orf", cfg)
    else:
        LOG.info("protein input -> skipping getorf")
        prot_raw = Path(genome)

    faa = outdir / "all_orfs.faa"
    id_map_tsv = outdir / "id_map.tsv"
    remap_ids(prot_raw, faa, id_map_tsv)
    n_orfs = count_fasta(faa)

    # 1b. signal peptide ---------------------------------------------------
    sp_calls: Dict[str, pred.SPResult] = {}
    tm_calls: Dict[str, pred.TMResult] = {}
    deeptm: Optional[Path] = None
    if p.tm_tool == "deeptmhmm" or p.sp_tool == "deeptmhmm":
        deeptm = pred.run_deeptmhmm(faa, work / "02_deeptmhmm", cfg)

    if p.sp_tool == "signalp5":
        sp_calls = pred.run_signalp5(faa, work / "02_signalp", cfg)
    elif p.sp_tool == "signalp6":
        sp_calls = pred.run_signalp6(faa, work / "02_signalp", cfg)
    elif p.sp_tool == "phobius":
        sp_calls, ph_tm = pred.run_phobius(faa, work / "02_phobius", cfg)
        if p.tm_tool == "phobius":
            tm_calls = ph_tm
    elif p.sp_tool == "deeptmhmm":
        sp_calls = pred.deeptmhmm_sp_calls(deeptm)
    elif p.sp_tool == "none":
        LOG.warning("signal-peptide filtering disabled (--sp-tool none)")
    else:
        raise ValueError(f"unknown sp_tool: {p.sp_tool}")

    # 1c. transmembrane helices --------------------------------------------
    if not tm_calls:
        if p.tm_tool == "tmhmm2":
            tm_calls = pred.run_tmhmm2(faa, work / "03_tmhmm", cfg)
        elif p.tm_tool == "deeptmhmm":
            tm_calls = pred.parse_deeptmhmm_3line(deeptm)
        elif p.tm_tool == "phobius":
            _, tm_calls = pred.run_phobius(faa, work / "03_phobius", cfg)
        elif p.tm_tool == "none":
            LOG.warning("transmembrane filtering disabled (--tm-tool none)")
        else:
            raise ValueError(f"unknown tm_tool: {p.tm_tool}")

    # 1d. intersect ---------------------------------------------------------
    all_ids = [r.id for r in read_fasta(faa)]

    def has_sp(sid: str) -> bool:
        if p.sp_tool == "none":
            return True
        r = sp_calls.get(sid)
        if r is None:
            return False
        if r.has_sp:
            return True
        # Marginal rescue: SignalP's binary verdict discards borderline calls,
        # and measured on curated positives those include real RxLR effectors.
        if p.sp_min_prob is not None and r.sp_prob is not None:
            return r.sp_prob >= p.sp_min_prob
        return False

    sp_ids = {i for i in all_ids if has_sp(i)}
    if p.sp_min_prob is not None:
        rescued = sum(1 for i in all_ids
                      if not sp_calls.get(i, pred.SPResult()).has_sp and has_sp(i))
        LOG.info("--sp-min-prob %.2f rescued %s sequences SignalP called OTHER",
                 p.sp_min_prob, f"{rescued:,}")

    def tm_ok(sid: str) -> bool:
        if p.tm_tool == "none":
            return True
        t = tm_calls.get(sid)
        if t is None:
            return True
        n = t.n_helices
        # A lone helix inside the signal peptide IS the signal peptide.
        if n and t.helix_starts:
            n = sum(1 for s in t.helix_starts if s > p.tm_ignore_first_n)
        return n <= p.max_tm_helices

    no_tm_ids = {i for i in all_ids if tm_ok(i)}
    secreted = sp_ids & no_tm_ids
    secretome_faa = outdir / "secretome.faa"
    subset_fasta(faa, secreted, secretome_faa)

    LOG.info("stage 1: %s ORFs -> %s with SP -> %s secreted",
             f"{n_orfs:,}", f"{len(sp_ids):,}", f"{len(secreted):,}")
    if n_orfs > 1_000_000:
        LOG.warning("%s ORFs called. Consider raising --minsize, or feeding a "
                    "predicted proteome; at this scale FDR is dominated by "
                    "spurious six-frame ORFs.", f"{n_orfs:,}")
    if not secreted:
        LOG.warning("Empty secretome. Check intermediate/02_* - the most common "
                    "cause is a signal-peptide predictor that ran but wrote its "
                    "output somewhere unexpected.")

    sp_tsv, tm_tsv = outdir / "calls_signalp.tsv", outdir / "calls_tm.tsv"
    save_sp(sp_tsv, sp_calls)
    save_tm(tm_tsv, tm_calls)

    m = Manifest(stage=SECRETOME, genome=str(genome),
                 params=stage_params(p, SECRETOME),
                 artefacts={"all_orfs": str(faa), "id_map": str(id_map_tsv),
                            "secretome": str(secretome_faa),
                            "sp_calls": str(sp_tsv), "tm_calls": str(tm_tsv)},
                 counts={"orfs": n_orfs, "with_sp": len(sp_ids),
                         "no_tm": len(no_tm_ids), "secreted": len(secreted)})
    m.save(outdir)
    return m


# ==========================================================================
# STAGE 2 - effectors
# ==========================================================================
def stage_effectors(outdir: Path, cfg: Config, force: bool = False) -> Manifest:
    p = cfg.params
    outdir = Path(outdir)
    s1 = require(outdir, SECRETOME, p)

    if not force and is_current(outdir, EFFECTORS, p):
        m = Manifest.load(outdir, EFFECTORS)
        LOG.info("stage 2 (effectors) up to date - reusing %s effectors "
                 "(--force to redo)", f"{m.counts.get('effectors', 0):,}")
        return m

    LOG.info("--- stage 2/3: effector prediction ---")
    secretome_faa = s1.artefact("secretome")
    all_orfs = s1.artefact("all_orfs")
    n_secreted = count_fasta(secretome_faa)

    ep_dir = outdir / "intermediate" / "04_effectorp"
    if force:
        import shutil
        shutil.rmtree(ep_dir, ignore_errors=True)

    ep_calls: Dict[str, pred.EPResult] = {}
    if p.run_effectorp and n_secreted:
        ep_calls = pred.run_effectorp3(secretome_faa, ep_dir, cfg)
        wanted = {c.lower() for c in p.effectorp_classes}
        effector_ids = {sid for sid, r in ep_calls.items()
                        if r.is_effector and (r.call.lower() in wanted
                                              or r.call == "Both")}
    else:
        if not n_secreted:
            LOG.warning("stage 1 produced an empty secretome - nothing to classify")
        else:
            LOG.warning("EffectorP disabled - treating the whole secretome as effectors")
        effector_ids = {r.id for r in read_fasta(secretome_faa)}

    effectors_faa = outdir / "effectors.faa"
    subset_fasta(all_orfs, effector_ids, effectors_faa)
    ep_tsv = outdir / "calls_effectorp.tsv"
    save_ep(ep_tsv, ep_calls)

    LOG.info("stage 2: %s secreted -> %s predicted effectors",
             f"{n_secreted:,}", f"{len(effector_ids):,}")

    m = Manifest(stage=EFFECTORS, genome=s1.genome,
                 params=stage_params(p, EFFECTORS),
                 artefacts={"effectors": str(effectors_faa), "ep_calls": str(ep_tsv)},
                 counts={"secreted": n_secreted, "effectors": len(effector_ids)})
    m.save(outdir)
    return m


# ==========================================================================
# STAGE 3 - classify
# ==========================================================================
def stage_classify(outdir: Path, cfg: Config, classes: List[str],
                   force: bool = False) -> Manifest:
    p = cfg.params
    outdir = Path(outdir)
    # No parameter comparison here: `classify` exposes no flags that affect
    # stages 1 or 2, so comparing its defaults against those manifests produces
    # false alarms - e.g. warning that run_effectorp went False -> True purely
    # because `classify` has no --no-effectorp flag and defaults to True.
    s1 = require(outdir, SECRETOME)
    s2 = require(outdir, EFFECTORS)

    LOG.info("--- stage 3/3: classification (%s) ---", ", ".join(classes))
    faa = s1.artefact("all_orfs")
    id_map = load_id_map(s1.artefact("id_map"))
    coords = coords_from_id_map(s1.artefact("id_map"))
    sp_calls = load_sp(s1.artefact("sp_calls"))
    tm_calls = load_tm(s1.artefact("tm_calls"))
    ep_calls = load_ep(s2.artefact("ep_calls"))
    secreted = {r.id for r in read_fasta(s1.artefact("secretome"))}
    effectors_faa = s2.artefact("effectors")
    effector_ids = {r.id for r in read_fasta(effectors_faa)}

    want_effectors = EFFECTOR_KEY in {c.upper() for c in classes}
    hmm_classes = [c for c in classes if c.upper() != EFFECTOR_KEY]

    full_registry = cfg.motif_registry or motif_mod.load_registry(
        Path(p.motifs_file) if p.motifs_file else None)

    hmm_hits: Dict[str, List[hmm_mod.HmmHit]] = {}
    if hmm_classes:
        specs = cfg.models_for(hmm_classes)
        # A class is legitimate if it has an HMM, a motif rule, or both.
        covered = {s.cls.upper() for s in specs} | set(full_registry.classes())
        unknown = {c.upper() for c in hmm_classes} - covered
        if unknown:
            raise ValueError(
                f"Class(es) {', '.join(sorted(unknown))} have neither an HMM nor a "
                f"motif rule.\n  HMM classes:   "
                f"{', '.join(cfg.available_classes) or '(none)'}\n  Motif classes: "
                f"{', '.join(full_registry.classes()) or '(none)'}\n"
                f"  Add an HMM with --custom-model CLASS=/path/model.hmm, or motifs "
                f"with --motif / --motif-class.")
        for c in sorted({c.upper() for c in hmm_classes}
                        - {s.cls.upper() for s in specs}):
            LOG.info("class %s has no HMM - it will be called on motif evidence only",
                     c)
        target = effectors_faa if p.strict else faa
        LOG.info("HMM search over %s (%s mode)", target.name,
                 "strict/nested" if p.strict else "sensitive/parallel")
        hmm_hits = hmm_mod.search_all(target, specs,
                                      outdir / "intermediate" / "05_hmm", cfg)

    candidate_ids: Set[str] = set(effector_ids) | set(hmm_hits)

    # --- motifs ------------------------------------------------------------
    registry = full_registry.for_classes(classes)
    motif_calls: Dict[str, Dict[str, motif_mod.MotifHit]] = {}
    motif_classes: Dict[str, List[str]] = {}

    if p.run_motif_regex and registry.specs:
        # Scanned over every ORF, not just the HMM/EffectorP candidates: the
        # positional RxLR-EER regex finds effectors that PF16810 misses, and
        # that recall is the reason the motif engine exists.
        n_scanned = 0
        sp_unknown = (p.sp_tool == "none")
        for rec in read_fasta(faa):
            sp = sp_calls.get(rec.id)
            cs = sp.cs_position if sp else None
            has_sp = None if sp_unknown else bool(sp.has_sp) if sp else False
            hmm_cls = {h.cls.upper() for h in hmm_hits.get(rec.id, [])}
            hits = motif_mod.scan(rec.seq, registry, cs)
            cls_hits = motif_mod.classify(hits, registry, has_sp, hmm_cls)
            n_scanned += 1
            if cls_hits or rec.id in candidate_ids:
                motif_calls[rec.id] = hits
                motif_classes[rec.id] = cls_hits
        motif_only = {sid for sid, c in motif_classes.items()
                      if c and sid not in candidate_ids}
        LOG.info("motifs: scanned %s sequences, %s satisfy a class rule "
                 "(%s of them not found by HMM/EffectorP)",
                 f"{n_scanned:,}",
                 f"{sum(1 for c in motif_classes.values() if c):,}",
                 f"{len(motif_only):,}")
        if p.motif_assign:
            candidate_ids |= motif_only
        elif motif_only:
            LOG.info("--no-motif-assign: those %s motif-only sequences are not "
                     "reported", f"{len(motif_only):,}")

    counts = write_outputs(
        outdir=outdir, faa=faa, id_map=id_map, coords=coords,
        sp_calls=sp_calls, tm_calls=tm_calls, ep_calls=ep_calls,
        hmm_hits=hmm_hits, motif_calls=motif_calls,
        motif_classes=motif_classes, registry=registry,
        secreted=secreted, effector_ids=effector_ids,
        candidate_ids=candidate_ids, cfg=cfg, classes=classes,
        want_effectors=want_effectors, genome_name=Path(s1.genome).name)

    LOG.info("stage 3: %s",
             " ".join(f"{k}={v:,}" for k, v in sorted(counts.items()))
             or "no class assignments")

    m = Manifest(stage=CLASSIFY, genome=s1.genome,
                 params=stage_params(p, CLASSIFY),
                 artefacts={"results": str(outdir / "effectorhunt_results.tsv"),
                            "report": str(outdir / "report.html")},
                 counts={**counts, "candidates": len(candidate_ids)},
                 extra={"classes": classes})
    m.save(outdir)
    return m


# ==========================================================================
# run-all + batch
# ==========================================================================
@dataclass
class GenomeResult:
    genome: str
    outdir: str
    n_orfs: int = 0
    n_with_sp: int = 0
    n_secreted: int = 0
    n_effectors: int = 0
    class_counts: Dict[str, int] = field(default_factory=dict)
    strict: bool = False
    warnings: List[str] = field(default_factory=list)


def run_genome(genome: Path, outdir: Path, cfg: Config, classes: List[str],
               force: bool = False) -> GenomeResult:
    outdir = Path(outdir)
    s1 = stage_secretome(Path(genome), outdir, cfg, force=force)
    s2 = stage_effectors(outdir, cfg, force=force)
    s3 = stage_classify(outdir, cfg, classes, force=force)

    if not cfg.params.keep_intermediate:
        import shutil
        shutil.rmtree(outdir / "intermediate", ignore_errors=True)

    return GenomeResult(
        genome=str(genome), outdir=str(outdir),
        n_orfs=s1.counts.get("orfs", 0), n_with_sp=s1.counts.get("with_sp", 0),
        n_secreted=s1.counts.get("secreted", 0),
        n_effectors=s2.counts.get("effectors", 0),
        class_counts={k: v for k, v in s3.counts.items() if k != "candidates"},
        strict=cfg.params.strict)


def sample_name(path) -> str:
    name = Path(path).name
    for ext in (".fna.gz", ".fa.gz", ".fasta.gz", ".fna", ".fa", ".fasta", ".faa"):
        if name.endswith(ext):
            return name[: -len(ext)]
    return name


def run_batch(genomes: List[Path], outroot: Path, cfg: Config,
              classes: List[str], force: bool = False) -> List[GenomeResult]:
    outroot = Path(outroot)
    outroot.mkdir(parents=True, exist_ok=True)
    results: List[GenomeResult] = []
    for g in genomes:
        LOG.info("=" * 70)
        LOG.info("GENOME %d/%d: %s", len(results) + 1, len(genomes), g)
        LOG.info("=" * 70)
        try:
            results.append(run_genome(Path(g), outroot / sample_name(g), cfg,
                                      classes, force=force))
        except Exception as exc:   # keep the batch alive
            LOG.error("FAILED on %s: %s", g, exc)
            r = GenomeResult(genome=str(g), outdir=str(outroot / sample_name(g)))
            r.warnings.append(f"FAILED: {exc}")
            results.append(r)

    summary = outroot / "batch_summary.tsv"
    cls_cols = sorted({c for r in results for c in r.class_counts})
    with open(summary, "w") as fh:
        fh.write("genome\tn_orfs\tn_with_SP\tn_secreted\tn_effectors\t"
                 + "\t".join(cls_cols) + "\tstatus\n")
        for r in results:
            status = "FAILED" if any(w.startswith("FAILED") for w in r.warnings) else "OK"
            fh.write(f"{Path(r.genome).name}\t{r.n_orfs}\t{r.n_with_sp}\t"
                     f"{r.n_secreted}\t{r.n_effectors}\t"
                     + "\t".join(str(r.class_counts.get(c, 0)) for c in cls_cols)
                     + f"\t{status}\n")
    with open(outroot / "batch_summary.json", "w") as fh:
        json.dump([asdict(r) for r in results], fh, indent=2)
    LOG.info("Batch summary -> %s", summary)
    return results
