"""EffectorHunt command line interface.

Three resumable stages, plus a run-all and a model trainer:

    effectorhunt secretome  -i genome.fna -o results/     # stage 1
    effectorhunt effectors                -o results/     # stage 2
    effectorhunt classify                 -o results/ --classes RXLR CRN
    effectorhunt predict    -i genome.fna -o results/     # all three
    effectorhunt status                   -o results/
    effectorhunt build-model --seeds s.fa --db p.faa -o models/CRN --class CRN

`-o` is always a ROOT directory; every genome gets its own `<root>/<sample>/`
subdirectory. Stages 2 and 3 walk the root and process every sample they find,
so a staged batch run is just the same three commands.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List

from .config import Config, add_custom_models
from .motifs import add_cli_class_rule, load_registry, parse_cli_motifs
from .pipeline import (EFFECTOR_KEY, run_batch, sample_name, stage_classify,
                       stage_effectors, stage_secretome)
from .stages import SECRETOME, Manifest, StageError, describe
from .utils import (LOG, ToolMissingError, resolve_tool, setup_logging,
                    tool_location)

from . import __version__

EXTS = (".fna", ".fa", ".fasta", ".faa", ".fna.gz", ".fa.gz", ".fasta.gz")
SUBCOMMANDS = {"secretome", "effectors", "classify", "predict", "status",
               "build-model"}


# ==========================================================================
# helpers
# ==========================================================================
def collect_inputs(paths: List[str]) -> List[Path]:
    out: List[Path] = []
    for raw in paths:
        p = Path(raw).expanduser()
        if p.is_dir():
            for f in sorted(p.iterdir()):
                if f.is_file() and f.name.lower().endswith(EXTS):
                    out.append(f)
        elif p.is_file():
            out.append(p)
        else:
            raise FileNotFoundError(f"input not found: {p}")
    if not out:
        raise FileNotFoundError("no FASTA files found in the given input paths")
    return out


def sample_dirs(root: Path) -> List[Path]:
    """Every directory under `root` that stage 1 has already written to."""
    root = Path(root)
    if Manifest.path_for(root, SECRETOME).exists():
        return [root]          # tolerate an outdir used directly as a sample dir
    dirs = (sorted(d for d in root.iterdir()
                   if d.is_dir() and Manifest.path_for(d, SECRETOME).exists())
            if root.exists() else [])
    if not dirs:
        raise StageError(
            f"no completed stage-1 output found under {root}.\n"
            f"  Run it first:  effectorhunt secretome -i <genome> -o {root}")
    return dirs


# ==========================================================================
# argument groups
# ==========================================================================
def _g_common(ap):
    # Not argparse-`required`: that blocked --list-classes / --list-motifs /
    # --check-tools, which need no output directory. Validated in
    # require_args() instead, so the error message is unchanged for real runs.
    ap.add_argument("-o", "--outdir", default=None,
                    help="root output directory (one subdirectory per genome)")
    ap.add_argument("-c", "--config", help="config.yaml with tool paths / overrides")
    ap.add_argument("-t", "--threads", type=int, default=4)
    ap.add_argument("--chunk-size", type=int, default=20000)
    ap.add_argument("--force", action="store_true",
                    help="redo this stage even if its output is up to date")
    ap.add_argument("-v", "--verbose", action="store_true")


def _g_orf(ap):
    g = ap.add_argument_group("ORF calling (EMBOSS getorf)")
    g.add_argument("--minsize", type=int, default=90,
                   help="minimum ORF size in NUCLEOTIDES (default 90 = 30 aa)")
    g.add_argument("--maxsize", type=int, default=None,
                   help="maximum ORF size in nucleotides (default: unlimited)")
    g.add_argument("--find", type=int, default=1, choices=[0, 1, 2, 3],
                   help="getorf -find mode. 1 (default) = protein START..STOP; "
                        "3 = nucleotide, then transeq runs")
    g.add_argument("--table", type=int, default=0, help="genetic code table")
    g.add_argument("--min-aa", type=int, default=0,
                   help="extra amino-acid length filter after translation")


def _g_secretion(ap):
    g = ap.add_argument_group("secretion filtering")
    g.add_argument("--sp-tool", default="signalp5",
                   choices=["signalp5", "signalp6", "phobius", "deeptmhmm", "none"])
    g.add_argument("--tm-tool", default="tmhmm2",
                   choices=["tmhmm2", "deeptmhmm", "phobius", "none"])
    g.add_argument("--organism", default="euk", help="SignalP -org (default euk)")
    g.add_argument("--sp-min-prob", type=float, default=None, metavar="P",
                   help="accept a signal peptide when the summed SP-class "
                        "probability reaches P, even if SignalP's own verdict was "
                        "OTHER. Default: trust SignalP. Measured motivation: 8 of "
                        "129 known H. arabidopsidis RxLRs and 10 of 83 functional "
                        "P. viticola RxLRs get no SP call and are invisible to "
                        "everything downstream. Try 0.3 and compare.")
    g.add_argument("--max-tm", type=int, default=0,
                   help="max TM helices outside the N-terminus (default 0)")
    g.add_argument("--tm-ignore-first", type=int, default=60,
                   help="ignore TM helices starting within the first N aa - these "
                        "are usually the signal peptide itself (default 60)")


def _g_effectorp(ap):
    g = ap.add_argument_group("effector prediction")
    g.add_argument("--no-effectorp", action="store_true",
                   help="skip EffectorP 3.0 (treat the whole secretome as effectors)")
    g.add_argument("--effectorp-classes", nargs="+",
                   default=["cytoplasmic", "apoplastic"],
                   help="which EffectorP 3.0 calls count as effectors")


def _g_classes(ap):
    g = ap.add_argument_group("class selection")
    g.add_argument("--classes", nargs="+", default=["EFFECTORS", "RXLR", "CRN", "WY"],
                   help="any combination of EFFECTORS RXLR CRN WY <custom>, "
                        "space-separated. Default: all four.")
    g.add_argument("--custom-model", action="append", default=[], metavar="CLASS=PATH",
                   help="register an extra HMM, e.g. --custom-model MYCLASS=/path/model.hmm "
                        "(repeatable; optional :EVALUE suffix)")
    g.add_argument("--models", help="alternative models.yaml registry")
    g.add_argument("--list-classes", action="store_true",
                   help="print the registered classes and exit")


def _g_hmm(ap):
    g = ap.add_argument_group("HMM search")
    g.add_argument("--evalue", type=float, default=1e-5,
                   help="REPORTING threshold (default 1e-5)")
    g.add_argument("--dom-evalue", type=float, default=1e-3)
    g.add_argument("--min-score", type=float, default=None, metavar="BITS",
                   help="use a BIT SCORE threshold instead of an E-value "
                        "(hmmsearch -T). Bit scores do not depend on database "
                        "size; E-values do, so the same --evalue is stricter on "
                        "a 1.9M-ORF genome than on a 3,000-sequence benchmark "
                        "(measured: 89%% -> 80%% sensitivity for 129 -> 3,419 "
                        "sequences, same models). Set this to make a threshold "
                        "that transfers between database sizes. Calibrate it "
                        "with scripts/calibrate_score.py rather than guessing.")
    g.add_argument("--db-size", type=int, default=None, metavar="N",
                   help="hmmsearch -Z: compute E-values as if the database held "
                        "N sequences. The alternative to --min-score - keeps "
                        "E-value semantics but fixes the size dependence. Use "
                        "one or the other, not both.")
    g.add_argument("--incl-score", type=float, default=None, metavar="BITS",
                   help="inclusion bit score for iteration in --min-score mode "
                        "(default: --min-score + 10 bits).")
    g.add_argument("--no-ga", action="store_true",
                   help="ignore Pfam gathering thresholds; always use --evalue")
    g.add_argument("--iterate", type=int, default=1, metavar="N",
                   help="run N rounds of profile iteration (hmmsearch -A -> "
                        "hmmbuild -> hmmsearch). Default 1 = no iteration. "
                        "Raises recall and risks profile drift - read the README "
                        "before using N>3.")
    g.add_argument("--incl-evalue", type=float, default=1e-10,
                   help="INCLUSION threshold: what is allowed to rebuild the "
                        "profile between iterations (default 1e-10). Keep this "
                        "much stricter than --evalue.")
    g.add_argument("--max-growth", type=float, default=2.0, metavar="X",
                   help="stop iterating if a round recruits more than X times the "
                        "current member count (default 2.0). Catches explosive drift.")
    g.add_argument("--min-new-frac", type=float, default=0.02, metavar="F",
                   help="stop iterating once a round adds less than this fraction of "
                        "the current set (default 0.02 = 2%%). Catches SLOW drift, "
                        "where a few sequences are added every round indefinitely. "
                        "Set 0 to disable and iterate until --iterate is exhausted.")
    g.add_argument("--strict", action="store_true",
                   help="nested mode: search the class HMMs ONLY against the "
                        "EffectorP-positive set. Undercounts CRN/WY - see README.")


def _g_motifs(ap):
    g = ap.add_argument_group("motifs (user-definable)")
    g.add_argument("--motifs", metavar="FILE",
                   help="motif registry YAML (default: config/motifs.yaml)")
    g.add_argument("--motif", action="append", default=[], metavar="SPEC",
                   help="add a motif: 'NAME=REGEX[@anchor:start-end][#CLASS]'. "
                        "Anchors: n_term, cleavage, c_term, anywhere, after:<motif>. "
                        "e.g. --motif 'LxAR=L.AR@cleavage:0-40#MYCLASS' (repeatable)")
    g.add_argument("--motif-class", action="append", default=[], metavar="RULE",
                   help="define how motifs combine into a class: "
                        "'MYCLASS=MotifA+MotifB|MotifC'  ('+' = all required, "
                        "'|' = any one required)")
    g.add_argument("--no-motif-assign", action="store_true",
                   help="record motif matches but do not let motif-only hits "
                        "assign a class (HMM evidence required)")
    g.add_argument("--no-motif-regex", action="store_true",
                   help="skip motif scanning entirely")
    g.add_argument("--list-motifs", action="store_true",
                   help="print the motif registry and exit")


# ==========================================================================
# parser
# ==========================================================================
MAIN_EPILOG = """typical session:
  effectorhunt secretome -i genomes/ -o results/ -t 16     # slow: SignalP + TMHMM
  effectorhunt effectors             -o results/           # minutes
  effectorhunt classify              -o results/ --classes RXLR CRN WY
  effectorhunt classify              -o results/ --classes CRN --evalue 1e-10
                                     #  ^ seconds; reuses stages 1 and 2
  effectorhunt status                -o results/
"""

CLASSIFY_EPILOG = """examples:
  effectorhunt classify -o results/ --classes RXLR
  effectorhunt classify -o results/ --classes EFFECTORS CRN WY
  effectorhunt classify -o results/ --classes MYCLASS \\
                        --custom-model MYCLASS=/path/model.hmm:1e-8
  effectorhunt classify -o results/ --list-classes

Stage 3 is cheap. Re-run it as often as you like with different --classes or
--evalue; stages 1 and 2 are reused untouched.
"""

PREDICT_EPILOG = """examples:
  effectorhunt predict -i genome.fna -o results/
  effectorhunt predict -i assemblies/ -o results/ -t 16 --classes EFFECTORS RXLR
  effectorhunt predict -i genome.fna -o out/ --sp-tool deeptmhmm --tm-tool deeptmhmm
  effectorhunt predict -i genome.fna -o out/ --strict --minsize 150 --maxsize 1500 --find 3
"""

BUILD_EPILOG = """examples:
  effectorhunt build-model --seeds 128_Phytophthora_CRN.fa --db all_proteomes.faa \\
                           -o models/CRN_trained --class CRN

note: --db must be a real search space (a proteome or ORF set). Searching the
seed file against itself cannot recruit anything and converges trivially.
"""


def _add_build(ap: argparse.ArgumentParser) -> None:
    ap.add_argument("--seeds", required=True,
                    help="FASTA of known members of the family")
    ap.add_argument("--db", required=True,
                    help="search database: a proteome or ORF FASTA, NOT the seeds")
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--class", dest="cls_name", default="CUSTOM")
    ap.add_argument("--identity", type=float, default=0.9,
                    help="CD-HIT identity cutoff (default 0.9)")
    ap.add_argument("--min-cluster-size", type=int, default=10)
    ap.add_argument("--aligner", default="mafft",
                    choices=["mafft", "clustalw", "muscle"])
    ap.add_argument("--evalue", type=float, default=1e-5)
    ap.add_argument("--max-iters", type=int, default=20)
    ap.add_argument("-t", "--threads", type=int, default=8)
    ap.add_argument("-c", "--config")
    ap.add_argument("-v", "--verbose", action="store_true")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="effectorhunt",
        description="Effector discovery from genome assemblies, in three "
                    "resumable stages.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=MAIN_EPILOG)
    ap.add_argument("--version", action="version", version=f"effectorhunt {__version__}")
    sub = ap.add_subparsers(dest="command")

    p1 = sub.add_parser("secretome", help="stage 1: getorf -> SignalP -> TM filter")
    p1.add_argument("-i", "--input", nargs="+", default=None,   # see require_args()
                    help="genome assembly .fna/.fa/.fasta, or a directory of them. "
                         "Protein FASTA (.faa) is detected and skips getorf.")
    _g_common(p1)
    _g_orf(p1)
    _g_secretion(p1)
    p1.add_argument("--check-tools", action="store_true",
                    help="verify the binaries this stage needs, then exit")

    p2 = sub.add_parser("effectors", help="stage 2: EffectorP 3.0 on the secretome")
    _g_common(p2)
    _g_effectorp(p2)

    p3 = sub.add_parser("classify", help="stage 3: RXLR / CRN / WY / custom classes",
                        formatter_class=argparse.RawDescriptionHelpFormatter,
                        epilog=CLASSIFY_EPILOG)
    _g_common(p3)
    _g_classes(p3)
    _g_hmm(p3)
    _g_motifs(p3)

    pa = sub.add_parser("predict", help="run all three stages",
                        formatter_class=argparse.RawDescriptionHelpFormatter,
                        epilog=PREDICT_EPILOG)
    pa.add_argument("-i", "--input", nargs="+", default=None)   # see require_args()
    _g_common(pa)
    _g_orf(pa)
    _g_secretion(pa)
    _g_effectorp(pa)
    _g_classes(pa)
    _g_hmm(pa)
    _g_motifs(pa)
    pa.add_argument("--no-intermediate", action="store_true",
                    help="delete intermediate/ when finished")
    pa.add_argument("--check-tools", action="store_true",
                    help="verify all required binaries are reachable, then exit")

    ps = sub.add_parser("status", help="show which stages have run")
    ps.add_argument("-o", "--outdir", required=True)
    ps.add_argument("-v", "--verbose", action="store_true")

    pb = sub.add_parser("build-model", help="train a class HMM from a seed set",
                        formatter_class=argparse.RawDescriptionHelpFormatter,
                        epilog=BUILD_EPILOG)
    _add_build(pb)
    return ap


# ==========================================================================
# config plumbing
# ==========================================================================
def apply_args(cfg: Config, a: argparse.Namespace) -> None:
    """Copy whichever CLI options this subcommand defined onto cfg.params.

    Each stage only defines the flags it owns, so anything absent keeps the
    value already loaded from config.yaml / the dataclass default.
    """
    p = cfg.params
    for attr, arg in [
        ("minsize", "minsize"), ("maxsize", "maxsize"), ("find", "find"),
        ("table", "table"), ("min_aa", "min_aa"),
        ("sp_tool", "sp_tool"), ("tm_tool", "tm_tool"), ("organism", "organism"),
        ("sp_min_prob", "sp_min_prob"),
        ("max_tm_helices", "max_tm"), ("tm_ignore_first_n", "tm_ignore_first"),
        ("effectorp_classes", "effectorp_classes"),
        ("hmm_evalue", "evalue"), ("hmm_dom_evalue", "dom_evalue"),
        ("hmm_min_score", "min_score"), ("hmm_db_size", "db_size"),
        ("hmm_incl_score", "incl_score"),
        ("hmm_iterations", "iterate"), ("hmm_incl_evalue", "incl_evalue"),
        ("hmm_max_growth", "max_growth"), ("hmm_min_new_frac", "min_new_frac"),
        ("motifs_file", "motifs"),
        ("strict", "strict"), ("threads", "threads"), ("chunk_size", "chunk_size"),
    ]:
        if hasattr(a, arg):
            setattr(p, attr, getattr(a, arg))
    if hasattr(a, "no_effectorp"):
        p.run_effectorp = not a.no_effectorp
    if hasattr(a, "no_ga"):
        p.use_ga_when_available = not a.no_ga
    if hasattr(a, "no_motif_regex"):
        p.run_motif_regex = not a.no_motif_regex
    if hasattr(a, "no_motif_assign"):
        p.motif_assign = not a.no_motif_assign
    if hasattr(a, "no_intermediate"):
        p.keep_intermediate = not a.no_intermediate

    if getattr(a, "iterate", 1) > 1 and p.hmm_incl_evalue >= p.hmm_evalue:
        LOG.warning(
            "--incl-evalue (%g) is not stricter than --evalue (%g). Every reported "
            "hit will be allowed to rebuild the profile, which removes the main "
            "guard against drift.", p.hmm_incl_evalue, p.hmm_evalue)

    if p.hmm_min_score is not None and p.hmm_db_size is not None:
        LOG.warning(
            "--min-score and --db-size both set. --min-score wins: -T replaces "
            "the E-value cutoff entirely, so -Z has nothing left to affect. "
            "Drop one.")
    if p.hmm_min_score is not None:
        LOG.info(
            "bit-score mode: score>=%g replaces the E-value cutoff (and any GA "
            "thresholds). This threshold is independent of database size, so "
            "results are comparable between a benchmark file and a whole "
            "genome - but the multiple-testing correction is gone, so expect "
            "proportionally more false positives on larger inputs.",
            p.hmm_min_score)
    if p.hmm_min_score is not None and p.hmm_incl_score is not None \
            and p.hmm_incl_score <= p.hmm_min_score:
        LOG.warning(
            "--incl-score (%g) is not stricter than --min-score (%g); the "
            "iteration drift guard is disabled.",
            p.hmm_incl_score, p.hmm_min_score)


def load_cfg(a: argparse.Namespace) -> Config:
    cfg = Config.load(Path(a.config) if getattr(a, "config", None) else None,
                      Path(a.models) if getattr(a, "models", None) else None)
    apply_args(cfg, a)
    if getattr(a, "custom_model", None):
        add_custom_models(cfg, a.custom_model)

    if hasattr(a, "motif") or hasattr(a, "motifs"):
        reg = load_registry(Path(a.motifs) if getattr(a, "motifs", None) else None)
        if getattr(a, "motif", None):
            parse_cli_motifs(a.motif, reg)
        if getattr(a, "motif_class", None):
            add_cli_class_rule(a.motif_class, reg)
        cfg.motif_registry = reg
    return cfg


def print_motifs(reg) -> None:
    print("Motif registry:\n")
    print(f"  {'name':<18} {'anchor':<18} {'class':<10} pattern")
    print("  " + "-" * 72)
    for s in reg.specs:
        window = ""
        if s.anchor.startswith("after:"):
            window = f"(+{s.within})"
        elif s.end:
            window = f"[{s.start}-{s.end}]"
        print(f"  {s.name:<18} {s.anchor + window:<18} {s.cls or '-':<10} {s.pattern}")
    print("\nClass rules (motif evidence):")
    if not reg.rules:
        print("  (none)")
    for name, r in sorted(reg.rules.items()):
        bits = []
        if r.require_all:
            bits.append("all of " + "+".join(r.require_all))
        if r.require_any:
            bits.append("any of " + "|".join(r.require_any))
        if r.forbid:
            bits.append("none of " + ",".join(r.forbid))
        print(f"  {name:<10} {'; '.join(bits)}")
    print("\nAdd your own:")
    print("  --motif 'LxAR=L.AR@cleavage:0-40#MYCLASS' \\")
    print("  --motif 'DEER2=[DE][DE][KR]@after:LxAR:0-60#MYCLASS' \\")
    print("  --motif-class 'MYCLASS=LxAR+DEER2'")


def check_tools(cfg: Config, classes: List[str], stage: str = "predict") -> List[str]:
    problems: List[str] = []
    needed = []
    if stage in ("predict", "secretome"):
        needed.append(("getorf", cfg.tools.getorf))
        if cfg.params.find in (2, 3):
            needed.append(("transeq", cfg.tools.transeq))
        sp_map = {"signalp5": ("signalp", cfg.tools.signalp),
                  "signalp6": ("signalp6", cfg.tools.signalp6),
                  "phobius": ("phobius", cfg.tools.phobius),
                  "deeptmhmm": ("biolib", cfg.tools.deeptmhmm)}
        tm_map = {"tmhmm2": ("tmhmm", cfg.tools.tmhmm),
                  "deeptmhmm": ("biolib", cfg.tools.deeptmhmm),
                  "phobius": ("phobius", cfg.tools.phobius)}
        if cfg.params.sp_tool in sp_map:
            needed.append(sp_map[cfg.params.sp_tool])
        if cfg.params.tm_tool in tm_map:
            needed.append(tm_map[cfg.params.tm_tool])
    if stage in ("predict", "effectors") and cfg.params.run_effectorp:
        needed.append(("EffectorP.py", cfg.tools.effectorp))
    if (stage in ("predict", "classify")
            and [c for c in classes if c.upper() != EFFECTOR_KEY]):
        needed.append(("hmmsearch", cfg.tools.hmmsearch))
        if cfg.params.hmm_iterations > 1:
            needed.append(("hmmbuild", cfg.tools.hmmbuild))  # rebuilds between rounds

    seen = set()
    for name, explicit in needed:
        if name in seen:
            continue
        seen.add(name)
        try:
            invoked = resolve_tool(name, explicit)
            where = tool_location(name, explicit) or invoked
            note = "  (invoked by name)" if invoked != where else ""
            LOG.info("  OK   %-14s %s%s", name, where, note)
        except ToolMissingError as e:
            LOG.error("  MISS %-14s", name)
            problems.append(str(e))

    if stage in ("predict", "classify"):
        wanted = [c for c in classes if c.upper() != EFFECTOR_KEY]
        present: Dict = {}
        for spec in cfg.models_for(wanted):
            present.setdefault(spec.cls.upper(), []).append(spec.path.exists())
            if spec.path.exists():
                LOG.info("  OK   model %-10s %s", spec.cls, spec.path)
            else:
                # Not fatal: a class can still be searched with its other models,
                # or called on motif evidence alone.
                LOG.warning("  SKIP model %-10s %s (file not found)",
                            spec.cls, spec.path)
        reg = cfg.motif_registry
        motif_cls = set(reg.classes()) if reg is not None else set()
        for c in {x.upper() for x in wanted}:
            has_model = any(present.get(c, []))
            if not has_model and c not in motif_cls:
                problems.append(
                    f"class {c}: no usable HMM on disk and no motif rule defined. "
                    f"Add a model (--custom-model {c}=/path/model.hmm) or motifs "
                    f"(--motif / --motif-class).")
                LOG.error("  MISS class %-10s no model, no motif rule", c)
    return problems


def report_problems(problems: List[str]) -> int:
    LOG.error("Missing prerequisites:\n\n%s\n", "\n\n".join(problems))
    LOG.error("See PREREQUISITES.md. Licensed tools (SignalP, TMHMM, Phobius) "
              "cannot be installed automatically; free alternatives are available "
              "via --sp-tool deeptmhmm --tm-tool deeptmhmm.")
    return 2


# ==========================================================================
# commands
# ==========================================================================
def cmd_secretome(a) -> int:
    # --check-tools needs no input and no output directory, so validate only
    # what this invocation will actually use.
    if not require_args(a, outdir=not a.check_tools, input=not a.check_tools):
        return 2
    if a.outdir:
        setup_logging(a.verbose, Path(a.outdir) / "effectorhunt.log")
    cfg = load_cfg(a)
    LOG.info("EffectorHunt %s | stage 1: secretome", __version__)
    problems = check_tools(cfg, [], "secretome")
    if problems:
        return report_problems(problems)
    if a.check_tools:
        LOG.info("All stage-1 prerequisites satisfied.")
        return 0

    genomes = collect_inputs(a.input)
    LOG.info("%d input file(s)", len(genomes))
    root = Path(a.outdir)
    failed = 0
    for i, g in enumerate(genomes, 1):
        LOG.info("=" * 70)
        LOG.info("GENOME %d/%d: %s", i, len(genomes), g)
        try:
            stage_secretome(g, root / sample_name(g), cfg, force=a.force)
        except Exception as exc:
            failed += 1
            LOG.error("FAILED on %s: %s", g, exc)
    LOG.info("Stage 1 done (%d failed). Next:  effectorhunt effectors -o %s",
             failed, a.outdir)
    return 1 if failed == len(genomes) else 0


def cmd_effectors(a) -> int:
    setup_logging(a.verbose, Path(a.outdir) / "effectorhunt.log")
    cfg = load_cfg(a)
    LOG.info("EffectorHunt %s | stage 2: effector prediction", __version__)
    problems = check_tools(cfg, [], "effectors")
    if problems:
        return report_problems(problems)

    dirs = sample_dirs(Path(a.outdir))
    LOG.info("%d sample(s) with stage-1 output", len(dirs))
    failed = 0
    for d in dirs:
        LOG.info("=" * 70)
        LOG.info("SAMPLE: %s", d.name)
        try:
            stage_effectors(d, cfg, force=a.force)
        except Exception as exc:
            failed += 1
            LOG.error("FAILED on %s: %s", d.name, exc)
    LOG.info("Stage 2 done (%d failed). Next:  effectorhunt classify -o %s "
             "--classes ...", failed, a.outdir)
    return 1 if failed == len(dirs) else 0


def require_args(a, input: bool = False, outdir: bool = False) -> bool:
    """Check the arguments argparse no longer marks as required.

    -i/--input and -o/--outdir were `required=True`, which meant argparse
    rejected `--list-classes`, `--list-motifs` and `--check-tools` before the
    command function could handle them. They are now optional at the parser
    level and validated here instead, so the error message still arrives - just
    after the informational flags have had their chance.
    """
    missing = []
    if input and not getattr(a, "input", None):
        missing.append("-i/--input")
    if outdir and not getattr(a, "outdir", None):
        missing.append("-o/--outdir")
    if missing:
        print(f"error: the following arguments are required: {', '.join(missing)}",
              file=sys.stderr)
        return False
    return True


def cmd_classify(a) -> int:
    # Informational flags are handled BEFORE setup_logging, because that opens
    # a file under --outdir. -i/--input and -o/--outdir are no longer argparse
    # `required`, so `--list-classes` works on its own; previously argparse
    # rejected it before this function ever ran, and the only way to see the
    # class list was to invent dummy -i/-o paths.
    if getattr(a, "list_motifs", False) or getattr(a, "list_classes", False):
        cfg = load_cfg(a)
    else:
        if not require_args(a, outdir=True):
            return 2
        setup_logging(a.verbose, Path(a.outdir) / "effectorhunt.log")
        cfg = load_cfg(a)

    if getattr(a, "list_motifs", False):
        print_motifs(cfg.motif_registry or load_registry())
        return 0

    if getattr(a, "list_classes", False):
        reg = cfg.motif_registry or load_registry()
        motif_cls = set(reg.classes())
        print("Registered effector classes (use with --classes):")
        for c in cfg.available_classes:
            models = [m for m in cfg.models if m.cls == c]
            extra = "  + motif rule" if c.upper() in motif_cls else ""
            print(f"  {c:<10} {len(models)} model(s): "
                  + ", ".join(f"{m.name}[{m.source}]" for m in models) + extra)
        for c in sorted(motif_cls - {x.upper() for x in cfg.available_classes}):
            print(f"  {c:<10} 0 model(s): motif rule only")
        print(f"  {EFFECTOR_KEY:<10} (SignalP + TM filter + EffectorP 3.0, no HMM)")
        print("\nSelect several at once:  --classes EFFECTORS RXLR CRN WY")
        print("Motif details:            --list-motifs")
        return 0

    classes = [c.upper() for c in a.classes]
    LOG.info("EffectorHunt %s | stage 3: classify | classes: %s | mode: %s",
             __version__, ", ".join(classes),
             "strict (nested)" if cfg.params.strict else "sensitive (parallel)")
    problems = check_tools(cfg, classes, "classify")
    if problems:
        return report_problems(problems)

    dirs = sample_dirs(Path(a.outdir))
    LOG.info("%d sample(s)", len(dirs))
    failed = 0
    for d in dirs:
        LOG.info("=" * 70)
        LOG.info("SAMPLE: %s", d.name)
        try:
            stage_classify(d, cfg, classes, force=a.force)
        except Exception as exc:
            failed += 1
            LOG.error("FAILED on %s: %s", d.name, exc)
    LOG.info("Stage 3 done (%d failed). Results under %s", failed, a.outdir)
    return 1 if failed == len(dirs) else 0


def cmd_predict(a) -> int:
    # Same ordering rule as cmd_classify: informational flags first, since
    # setup_logging writes into --outdir.
    if a.list_classes or getattr(a, "list_motifs", False):
        return cmd_classify(a)
    if not require_args(a, input=not a.check_tools, outdir=not a.check_tools):
        return 2
    if a.check_tools and not a.outdir:
        cfg = load_cfg(a)
        problems = check_tools(cfg, [c.upper() for c in a.classes], "predict")
        if problems:
            return report_problems(problems)
        print("All prerequisites satisfied.")
        return 0

    setup_logging(a.verbose, Path(a.outdir) / "effectorhunt.log")
    cfg = load_cfg(a)

    classes = [c.upper() for c in a.classes]
    LOG.info("EffectorHunt %s | all stages | classes: %s | mode: %s",
             __version__, ", ".join(classes),
             "strict (nested)" if cfg.params.strict else "sensitive (parallel)")
    LOG.info("Checking external tools...")
    problems = check_tools(cfg, classes, "predict")
    if problems:
        return report_problems(problems)
    if a.check_tools:
        LOG.info("All prerequisites satisfied.")
        return 0

    genomes = collect_inputs(a.input)
    LOG.info("%d input file(s)", len(genomes))
    results = run_batch(genomes, Path(a.outdir), cfg, classes, force=a.force)

    LOG.info("=" * 70)
    for r in results:
        LOG.info("%-28s ORFs=%-9s secreted=%-7s effectors=%-7s %s",
                 Path(r.genome).name, f"{r.n_orfs:,}", f"{r.n_secreted:,}",
                 f"{r.n_effectors:,}",
                 " ".join(f"{k}={v}" for k, v in sorted(r.class_counts.items())))
        for w in r.warnings:
            LOG.warning("  ! %s", w)
    LOG.info("Done. Results in %s", a.outdir)
    return 0


def cmd_status(a) -> int:
    setup_logging(a.verbose)
    root = Path(a.outdir)
    if not root.exists():
        print(f"{root} does not exist - nothing has been run yet.")
        return 1
    try:
        dirs = sample_dirs(root)
    except StageError:
        print(f"{root} exists but stage 1 has not completed for any sample.")
        return 1
    for d in dirs:
        print(f"\n{d.name}")
        for line in describe(d):
            print(line)
    print()
    return 0


def cmd_build_model(a) -> int:
    from .buildmodel import build_model
    setup_logging(a.verbose, Path(a.outdir) / "build_model.log")
    cfg = Config.load(Path(a.config) if a.config else None)
    bins = {k: v for k, v in {"hmmsearch": cfg.tools.hmmsearch}.items() if v}

    res = build_model(Path(a.seeds), Path(a.db), Path(a.outdir),
                      cls_name=a.cls_name.upper(), identity=a.identity,
                      min_cluster_size=a.min_cluster_size, aligner=a.aligner,
                      evalue=a.evalue, max_iters=a.max_iters,
                      threads=a.threads, bins=bins)

    LOG.info("=" * 70)
    LOG.info("%-5s %-10s %-10s %-8s %-8s %s", "iter", "training", "clusters",
             "models", "hits", "new")
    for s in res.iterations:
        LOG.info("%-5d %-10d %-10s %-8d %-8d %d", s.iteration, s.n_training,
                 f"{s.n_clusters_kept}/{s.n_clusters_total}", s.n_models,
                 s.n_hits, s.n_new)
    LOG.info("converged: %s", res.converged)
    LOG.info("Register it with:  --custom-model %s=%s",
             a.cls_name.upper(), res.combined_hmm)
    return 0


# ==========================================================================
DISPATCH = {"secretome": cmd_secretome, "effectors": cmd_effectors,
            "classify": cmd_classify, "predict": cmd_predict,
            "status": cmd_status, "build-model": cmd_build_model}


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    # backwards compatibility: `effectorhunt -i x -o y` == `effectorhunt predict ...`
    if argv and argv[0] not in SUBCOMMANDS and argv[0] not in ("-h", "--help",
                                                               "--version"):
        argv = ["predict"] + argv

    parser = build_parser()
    a = parser.parse_args(argv)
    fn = DISPATCH.get(a.command)
    if fn is None:
        parser.print_help()
        return 1
    try:
        return fn(a)
    except StageError as e:
        LOG.error("%s", e)
        return 3


if __name__ == "__main__":
    sys.exit(main())
