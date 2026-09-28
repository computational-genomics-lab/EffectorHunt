"""Configuration objects and YAML loading."""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional

try:
    import yaml
except ImportError:  # pragma: no cover
    yaml = None

PKG_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_MODELS_YAML = PKG_ROOT / "config" / "models.yaml"
DEFAULT_MODELS_DIR = PKG_ROOT / "models"


@dataclass
class ModelSpec:
    """One HMM profile belonging to an effector class."""
    name: str                    # e.g. "RXLR_PF16810"
    cls: str                     # e.g. "RXLR"
    path: Path
    source: str = "unknown"      # "pfam" | "inhouse" | "user"
    evalue: Optional[float] = None      # sequence E-value cutoff
    dom_evalue: Optional[float] = None  # domain i-Evalue cutoff
    min_score: Optional[float] = None   # bit-score cutoff; overrides evalue
    dom_score: Optional[float] = None   # per-domain bit-score cutoff
    use_ga: Optional[bool] = None
    # Tri-state, and it has to be:
    #   None  = auto. Use the model's GA line if it has one and
    #           params.use_ga_when_available is on. The normal case.
    #   True  = force GA on.
    #   False = force GA OFF for this model even though it has a GA line.
    # A plain bool could not express the third case: `use_ga: false` would be
    # indistinguishable from "not specified", and the auto-detect would switch
    # GA back on. That matters for PF16810, whose GA of 26.9 costs 33 of the 35
    # curated RxLRs it is otherwise capable of finding.

    def as_dict(self) -> Dict[str, Any]:
        return {
            "name": self.name, "class": self.cls, "path": str(self.path),
            "source": self.source, "evalue": self.evalue,
            "dom_evalue": self.dom_evalue, "min_score": self.min_score,
            "dom_score": self.dom_score, "use_ga": self.use_ga,
        }


@dataclass
class ToolPaths:
    getorf: Optional[str] = None
    transeq: Optional[str] = None
    hmmsearch: Optional[str] = None
    hmmbuild: Optional[str] = None      # only needed with --iterate > 1
    signalp: Optional[str] = None       # SignalP 5.0 executable
    signalp6: Optional[str] = None      # SignalP 6.0 executable
    phobius: Optional[str] = None
    tmhmm: Optional[str] = None         # TMHMM 2.0
    deeptmhmm: Optional[str] = None     # `biolib` executable
    effectorp: Optional[str] = None     # EffectorP.py / EffectorP3
    mafft: Optional[str] = None         # aligner for library building
    clustalw: Optional[str] = None      # alternative aligner


@dataclass
class Params:
    # --- ORF calling -------------------------------------------------------
    minsize: int = 90               # nucleotides (=30 aa). getorf -minsize
    maxsize: Optional[int] = None   # nucleotides; None => unlimited
    find: int = 1                   # getorf -find 1 = ORF start..stop, protein out
    table: int = 0                  # genetic code
    min_aa: int = 0                 # extra aa-level filter after translation

    # --- secretion / topology ---------------------------------------------
    sp_tool: str = "signalp5"       # signalp5 | signalp6 | phobius | deeptmhmm | none
    tm_tool: str = "tmhmm2"         # tmhmm2 | deeptmhmm | phobius | none
    organism: str = "euk"           # SignalP -org
    sp_min_prob: Optional[float] = None
    # Accept a signal peptide when the summed SP-class probability reaches this,
    # even if SignalP's own binary verdict was OTHER. None = trust SignalP.
    # Motivated by measurement, not preference: 8/129 known H. arabidopsidis
    # RxLRs and 10/83 functional P. viticola RxLRs receive no SP call and are
    # therefore invisible to the whole downstream pipeline.
    max_tm_helices: int = 0         # drop if PredHel > this (SP-overlap aware)
    tm_ignore_first_n: int = 60     # TM helix within first N aa often == the SP

    # --- effector prediction ----------------------------------------------
    run_effectorp: bool = True
    effectorp_classes: List[str] = field(
        default_factory=lambda: ["cytoplasmic", "apoplastic"])

    # --- HMM ---------------------------------------------------------------
    hmm_evalue: float = 1e-5        # reporting threshold
    hmm_dom_evalue: float = 1e-3
    use_ga_when_available: bool = True
    hmm_min_score: Optional[float] = None
    # Bit-score threshold (hmmsearch -T). When set, REPLACES the E-value
    # cutoff. Bit scores are independent of database size; E-values are not.
    # Measured consequence of that dependence: identical class models scored
    # 89% sensitivity on a 129-sequence file and 80% on a 3,419-sequence file,
    # purely because HMMER corrects E-values for the number of sequences
    # searched. On 1.9M ORFs the same E<=1e-5 is stricter again. A score
    # threshold calibrated once transfers unchanged to any database size,
    # which is why Pfam distributes GA cutoffs as scores.
    hmm_db_size: Optional[int] = None
    # hmmsearch -Z: compute E-values as if the database held this many
    # sequences. An alternative to bit scores that keeps E-value semantics
    # comparable across runs. Use one or the other, not both.
    hmm_iterations: int = 1         # >1 turns on profile iteration
    hmm_incl_evalue: float = 1e-10  # INCLUSION threshold: what rebuilds the model
    hmm_incl_score: Optional[float] = None   # score-mode equivalent (--incT)
    hmm_max_growth: float = 2.0     # stop if a round grows the set by more than this
    hmm_min_new_frac: float = 0.02  # stop when a round adds < this fraction of the set

    # --- motifs ------------------------------------------------------------
    run_motif_regex: bool = True
    motifs_file: Optional[str] = None   # None => config/motifs.yaml
    motif_assign: bool = True           # motif-only hits also assign a class

    # --- topology ----------------------------------------------------------
    strict: bool = False            # True => flowchart-nested behaviour
    require_sp_for_hmm: bool = False

    # --- runtime -----------------------------------------------------------
    threads: int = 4
    chunk_size: int = 20000
    keep_intermediate: bool = True


@dataclass
class Config:
    tools: ToolPaths = field(default_factory=ToolPaths)
    params: Params = field(default_factory=Params)
    models: List[ModelSpec] = field(default_factory=list)
    motif_registry: Any = None      # motifs.MotifRegistry, set by the CLI
    config_source: Optional[str] = None   # path actually loaded, for logging

    # ---------------------------------------------------------------- load
    @classmethod
    def load(cls, config_path: Optional[Path] = None,
             models_yaml: Optional[Path] = None) -> "Config":
        """Build a Config, searching for a config file when none is given.

        Without a search order every invocation needed an explicit -c, and a
        run started without one failed deep inside a third-party tool with an
        error that named neither the config nor the tool. The order below is
        least-surprise: an explicit path wins, then the working directory,
        then the user's config home. config.example.yaml is deliberately NOT
        in the order - an example that silently becomes live configuration is
        worse than no configuration at all.
        """
        cfg = cls()
        if config_path is None:
            config_path = find_default_config()
        cfg.config_source = str(config_path) if config_path else None
        if config_path:
            data = _read_yaml(config_path)
            cfg.tools = ToolPaths(**{k: v for k, v in (data.get("tools") or {}).items()
                                     if k in ToolPaths.__dataclass_fields__})
            for k, v in (data.get("params") or {}).items():
                if k in Params.__dataclass_fields__:
                    setattr(cfg.params, k, v)
        cfg.models = load_models(models_yaml or DEFAULT_MODELS_YAML)
        return cfg

    def models_for(self, classes: List[str]) -> List[ModelSpec]:
        wanted = {c.upper() for c in classes}
        return [m for m in self.models if m.cls.upper() in wanted]

    @property
    def available_classes(self) -> List[str]:
        seen, out = set(), []
        for m in self.models:
            if m.cls not in seen:
                seen.add(m.cls)
                out.append(m.cls)
        return out


CONFIG_SEARCH = (
    Path("config.yaml"),
    Path("config") / "config.yaml",
    Path.home() / ".config" / "effectorhunt" / "config.yaml",
)


def find_default_config() -> Optional[Path]:
    """First existing entry of CONFIG_SEARCH, or None."""
    for cand in CONFIG_SEARCH:
        if cand.exists():
            return cand
    return None


def _read_yaml(path: Path) -> Dict[str, Any]:
    if yaml is None:
        raise RuntimeError("PyYAML is required to read config files: pip install pyyaml")
    with open(path) as fh:
        return yaml.safe_load(fh) or {}


def load_models(models_yaml: Path) -> List[ModelSpec]:
    """Read the model registry. Paths may be relative to the registry file."""
    if not Path(models_yaml).exists():
        return []
    data = _read_yaml(Path(models_yaml))
    base = Path(models_yaml).parent
    specs: List[ModelSpec] = []
    for cls_name, entries in (data.get("classes") or {}).items():
        for entry in entries or []:
            raw = Path(os.path.expanduser(str(entry["path"])))
            path = raw if raw.is_absolute() else (base / raw).resolve()
            specs.append(ModelSpec(
                name=entry.get("name") or path.stem,
                cls=cls_name,
                path=path,
                source=entry.get("source", "unknown"),
                evalue=entry.get("evalue"),
                dom_evalue=entry.get("dom_evalue"),
                min_score=entry.get("min_score"),
                dom_score=entry.get("dom_score"),
                # Absent -> None (auto). Present -> honour it literally.
                use_ga=(None if entry.get("use_ga") is None
                        else bool(entry["use_ga"])),
            ))
    return specs


def add_custom_models(cfg: Config, specs: List[str]) -> None:
    """--custom-model CLASS=/path/to/model.hmm[:evalue]"""
    for raw in specs:
        if "=" not in raw:
            raise ValueError(f"--custom-model must look like CLASS=/path/model.hmm (got {raw!r})")
        cls_name, rest = raw.split("=", 1)
        evalue = None
        if rest.count(":") and not Path(rest).exists():
            rest, ev = rest.rsplit(":", 1)
            evalue = float(ev)
        path = Path(os.path.expanduser(rest)).resolve()
        if not path.exists():
            raise FileNotFoundError(f"custom model not found: {path}")
        cfg.models.append(ModelSpec(name=path.stem, cls=cls_name.upper(),
                                    path=path, source="user", evalue=evalue))
