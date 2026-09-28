"""User-definable sequence-motif engine.

Motifs are declared in `config/motifs.yaml` (or any file passed with
`--motifs`), or ad hoc on the command line with `--motif`. Nothing about RxLR
or CRN is hard-coded here - they are just the motifs that ship in the default
registry, and you can add, edit or replace them.

Why motifs matter alongside the HMMs: Pfam PF16810 (RXLR) was built from 18
seed sequences and misses a large fraction of genuine RxLR effectors. The
positional RxLR-EER regex is independent evidence, and for RxLRs it often
outperforms the profile. EffectorHunt therefore reports HMM and motif support
as separate columns and lets either one assign a class.

A motif spec:

    name:    RxLR                    # column name in the output
    pattern: "R.LR"                  # any Python regex over the protein
    anchor:  cleavage                # where to look (see below)
    start:   0                       # window offsets, meaning depends on anchor
    end:     40
    class:   RXLR                    # optional: which class this contributes to

Anchors:
    n_term          window is [start, end] from residue 1
    cleavage        window is [cs+start, cs+end] where cs is the SignalP
                    cleavage site; falls back to n_term if no cleavage site
    after:<motif>   window begins at the end of a previously matched motif and
                    runs `within` residues
    c_term          window is the last `end` residues
    anywhere        no positional constraint

A class rule:

    RXLR:
      require_all: [RxLR]     # every one of these must match
      require_any: [EER]      # at least one of these must match (omit = none needed)
      forbid: []              # none of these may match
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from .utils import LOG

try:
    import yaml
except ImportError:  # pragma: no cover
    yaml = None

DEFAULT_MOTIFS_YAML = Path(__file__).resolve().parent.parent / "config" / "motifs.yaml"

VALID_ANCHORS = ("n_term", "cleavage", "c_term", "anywhere")


# ==========================================================================
@dataclass
class MotifSpec:
    name: str
    pattern: str
    anchor: str = "anywhere"
    start: int = 0
    end: int = 0            # 0 with n_term/cleavage means "to the end"
    within: int = 60        # only used by after:<motif>
    cls: Optional[str] = None
    description: str = ""
    require_anchor: bool = False
    # With anchor: cleavage and require_anchor: true, a sequence with no
    # SignalP cleavage site does NOT match at all, instead of falling back to a
    # fixed N-terminal window. This matters: on a six-frame ORF set the vast
    # majority of sequences have no signal peptide, and a fallback window turns
    # a positional motif into a near-random one.
    _rx: Optional[re.Pattern] = field(default=None, repr=False, compare=False)

    def __post_init__(self):
        try:
            self._rx = re.compile(self.pattern)
        except re.error as e:
            raise ValueError(f"motif {self.name!r}: bad regex {self.pattern!r}: {e}")
        base = self.anchor.split(":", 1)[0]
        if base not in VALID_ANCHORS and base != "after":
            raise ValueError(
                f"motif {self.name!r}: unknown anchor {self.anchor!r}. "
                f"Use one of {', '.join(VALID_ANCHORS)} or after:<motif>")

    @property
    def depends_on(self) -> Optional[str]:
        if self.anchor.startswith("after:"):
            return self.anchor.split(":", 1)[1]
        return None


@dataclass
class ClassRule:
    name: str
    require_all: List[str] = field(default_factory=list)
    require_any: List[str] = field(default_factory=list)
    forbid: List[str] = field(default_factory=list)
    require_sp: bool = False    # class only fires on signal-peptide-bearing seqs
    require_hmm: bool = False
    # require_hmm: the motif rule may only CORROBORATE an HMM hit for this
    # class, never assign the class by itself. Essential for short or
    # degenerate motifs: a 6-residue pattern scanned across ~2 million ORFs
    # matches by chance constantly. Measured, not hypothetical - relaxing the
    # CRN rule without this took the CRN count from 30 to 694, of which 679
    # had no HMM support at all.

    def satisfied(self, hits: Dict[str, "MotifHit"],
                  has_sp: Optional[bool] = None,
                  hmm_classes: Optional[set] = None) -> bool:
        # has_sp None means "unknown" (e.g. --sp-tool none) and is permitted.
        if self.require_sp and has_sp is False:
            return False
        if self.require_hmm:
            if hmm_classes is None or self.name.upper() not in {
                    c.upper() for c in hmm_classes}:
                return False
        found = {k for k, v in hits.items() if v.found}
        if not all(m in found for m in self.require_all):
            return False
        if self.require_any and not any(m in found for m in self.require_any):
            return False
        if any(m in found for m in self.forbid):
            return False
        return bool(self.require_all or self.require_any)


@dataclass
class MotifHit:
    found: bool = False
    position: Optional[int] = None   # 1-based position in the protein
    match: Optional[str] = None


@dataclass
class MotifRegistry:
    specs: List[MotifSpec] = field(default_factory=list)
    rules: Dict[str, ClassRule] = field(default_factory=dict)

    @property
    def names(self) -> List[str]:
        return [s.name for s in self.specs]

    def classes(self) -> List[str]:
        return sorted(self.rules)

    def for_classes(self, classes: List[str]) -> "MotifRegistry":
        """Restrict to the motifs needed by the requested classes.

        Motifs with no `class` are always kept (they are generic annotations),
        as are motifs depended on via after:<motif>.
        """
        wanted = {c.upper() for c in classes}
        rules = {k: v for k, v in self.rules.items() if k.upper() in wanted}
        keep = {m for r in rules.values()
                for m in (r.require_all + r.require_any + r.forbid)}
        for s in self.specs:
            if s.cls is None or s.cls.upper() in wanted:
                keep.add(s.name)
        # pull in dependencies of anything kept
        changed = True
        while changed:
            changed = False
            for s in self.specs:
                dep = s.depends_on
                if s.name in keep and dep and dep not in keep:
                    keep.add(dep)
                    changed = True
        return MotifRegistry([s for s in self.specs if s.name in keep], rules)


# ==========================================================================
# loading
# ==========================================================================
def _read_yaml(path: Path) -> dict:
    if yaml is None:
        raise RuntimeError("PyYAML is required to read motif files: pip install pyyaml")
    with open(path) as fh:
        return yaml.safe_load(fh) or {}


def load_registry(path: Optional[Path] = None) -> MotifRegistry:
    path = Path(path) if path else DEFAULT_MOTIFS_YAML
    if not Path(path).exists():
        LOG.warning("motif registry %s not found - running with no motifs", path)
        return MotifRegistry()
    data = _read_yaml(Path(path))

    specs: List[MotifSpec] = []
    for entry in data.get("motifs") or []:
        specs.append(MotifSpec(
            name=entry["name"], pattern=entry["pattern"],
            anchor=str(entry.get("anchor", "anywhere")),
            start=int(entry.get("start", 0)), end=int(entry.get("end", 0)),
            within=int(entry.get("within", 60)),
            cls=(entry.get("class") or None),
            description=entry.get("description", ""),
            require_anchor=bool(entry.get("require_anchor", False))))

    rules: Dict[str, ClassRule] = {}
    for cls_name, rule in (data.get("classes") or {}).items():
        rule = rule or {}
        rules[cls_name.upper()] = ClassRule(
            name=cls_name.upper(),
            require_all=list(rule.get("require_all") or []),
            require_any=list(rule.get("require_any") or []),
            forbid=list(rule.get("forbid") or []),
            require_sp=bool(rule.get("require_sp", False)),
            require_hmm=bool(rule.get("require_hmm", False)))

    reg = MotifRegistry(specs, rules)
    _validate(reg)
    LOG.info("motifs: %d pattern(s), %d class rule(s) from %s",
             len(specs), len(rules), Path(path).name)
    return reg


def _validate(reg: MotifRegistry) -> None:
    names = set(reg.names)
    if len(names) != len(reg.specs):
        raise ValueError("duplicate motif names in the registry")
    for s in reg.specs:
        dep = s.depends_on
        if dep and dep not in names:
            raise ValueError(
                f"motif {s.name!r} is anchored after {dep!r}, which is not defined")
    for r in reg.rules.values():
        for m in r.require_all + r.require_any + r.forbid:
            if m not in names:
                raise ValueError(
                    f"class rule {r.name!r} references undefined motif {m!r}. "
                    f"Defined: {', '.join(sorted(names)) or '(none)'}")


def parse_cli_motifs(items: List[str], registry: MotifRegistry) -> None:
    """Add motifs given as  --motif 'NAME=REGEX[@ANCHOR:START-END][#CLASS]'

    Examples
        --motif 'LxAR=L.AR@n_term:20-100#MYCLASS'
        --motif 'DEER=[DE][DE][KR]@after:LxAR:0-60#MYCLASS'
        --motif 'NLS=KR.{0,2}KRKR'
    """
    for raw in items:
        if "=" not in raw:
            raise ValueError(
                f"--motif must look like NAME=REGEX[@anchor:start-end][#CLASS] "
                f"(got {raw!r})")
        name, rest = raw.split("=", 1)
        cls = None
        if "#" in rest:
            rest, cls = rest.rsplit("#", 1)
        anchor, start, end = "anywhere", 0, 0
        if "@" in rest:
            rest, loc = rest.rsplit("@", 1)
            if ":" in loc:
                head, span = loc.rsplit(":", 1)
                anchor = head
                if "-" in span:
                    a, b = span.split("-", 1)
                    start, end = int(a or 0), int(b or 0)
                else:
                    anchor = loc
            else:
                anchor = loc
        registry.specs.append(MotifSpec(
            name=name, pattern=rest, anchor=anchor, start=start, end=end,
            within=end or 60, cls=(cls.upper() if cls else None),
            # A cleavage-anchored motif on a sequence with no cleavage site is
            # not evidence of anything (see config/motifs.yaml, RxLR). The
            # YAML path lets users set require_anchor; the CLI spec could not,
            # so CLI motifs silently fell back to residues 0-END and fired on
            # non-secreted ORFs: +83 spurious calls (55%) on the 4,332-sequence
            # benchmark. Default to the shipped classes' behaviour.
            require_anchor=(anchor == "cleavage"),
            description="defined on the command line"))
    _validate(registry)


def add_cli_class_rule(items: List[str], registry: MotifRegistry) -> None:
    """--motif-class 'MYCLASS=MotifA+MotifB|MotifC'

    '+' = all required, '|' = any one required. Both may be combined:
    'A+B|C' means A must match AND (B or C) must match.
    """
    for raw in items:
        if "=" not in raw:
            raise ValueError(
                f"--motif-class must look like CLASS=MotifA+MotifB (got {raw!r})")
        cls_name, expr = raw.split("=", 1)
        req_all, req_any = [], []
        for part in expr.split("+"):
            part = part.strip()
            if not part:
                continue
            if "|" in part:
                req_any.extend(p.strip() for p in part.split("|") if p.strip())
            else:
                req_all.append(part)
        registry.rules[cls_name.upper()] = ClassRule(
            name=cls_name.upper(), require_all=req_all, require_any=req_any)
    _validate(registry)


# ==========================================================================
# scanning
# ==========================================================================
def _window(spec: MotifSpec, seq: str, cs: Optional[int],
            prior: Dict[str, MotifHit]) -> Optional[Tuple[int, int]]:
    n = len(seq)
    base = spec.anchor.split(":", 1)[0]

    if base == "anywhere":
        return 0, n
    if base == "n_term":
        return min(spec.start, n), (min(spec.end, n) if spec.end else n)
    if base == "c_term":
        span = spec.end or 50
        return max(0, n - span), n
    if base == "cleavage":
        if cs:
            start = min(cs - 1 + spec.start, n)
            end = min(cs - 1 + spec.end, n) if spec.end else n
            return start, end
        if spec.require_anchor:
            return None          # no cleavage site => no match, by design
        # otherwise fall back to a fixed N-terminal window
        return min(spec.start, n), (min(spec.end, n) if spec.end else n)
    if base == "after":
        dep = prior.get(spec.depends_on or "")
        if dep is None or not dep.found or dep.position is None:
            return None
        start = dep.position - 1 + len(dep.match or "")
        return min(start, n), min(start + spec.within, n)
    return 0, n


def scan(seq: str, registry: MotifRegistry,
         cleavage_site: Optional[int] = None) -> Dict[str, MotifHit]:
    """Scan one protein against every motif in the registry."""
    seq = (seq or "").upper().replace("*", "")
    out: Dict[str, MotifHit] = {}
    # ordered so that after:<motif> dependencies are resolved first
    for spec in _ordered(registry.specs):
        win = _window(spec, seq, cleavage_site, out)
        if win is None:
            out[spec.name] = MotifHit()
            continue
        start, end = win
        if start >= end or start >= len(seq):
            out[spec.name] = MotifHit()
            continue
        m = spec._rx.search(seq[start:end])
        out[spec.name] = (MotifHit(True, start + m.start() + 1, m.group(0))
                          if m else MotifHit())
    return out


def _ordered(specs: List[MotifSpec]) -> List[MotifSpec]:
    """Topologically order specs so after:<motif> targets are scanned first."""
    by_name = {s.name: s for s in specs}
    done: List[MotifSpec] = []
    seen: Dict[str, int] = {}

    def visit(s: MotifSpec, chain):
        if seen.get(s.name) == 2:
            return
        if seen.get(s.name) == 1:
            raise ValueError(f"circular motif anchoring: {' -> '.join(chain)}")
        seen[s.name] = 1
        dep = s.depends_on
        if dep and dep in by_name:
            visit(by_name[dep], chain + [dep])
        seen[s.name] = 2
        done.append(s)

    for s in specs:
        visit(s, [s.name])
    return done


def classify(hits: Dict[str, MotifHit], registry: MotifRegistry,
             has_sp: Optional[bool] = None,
             hmm_classes: Optional[set] = None) -> List[str]:
    """Which classes does this protein satisfy on motif evidence?

    `has_sp` may be None ("unknown", e.g. --sp-tool none), in which case
    `require_sp` rules are not enforced.

    `hmm_classes` is the set of classes with an HMM hit for this sequence, used
    by rules marked `require_hmm` - those rules corroborate an HMM call rather
    than making one.
    """
    return sorted(name for name, rule in registry.rules.items()
                  if rule.satisfied(hits, has_sp, hmm_classes))


def scan_all(seqs: Dict[str, str], registry: MotifRegistry,
             cleavage_sites: Optional[Dict[str, Optional[int]]] = None
             ) -> Dict[str, Dict[str, MotifHit]]:
    cleavage_sites = cleavage_sites or {}
    return {sid: scan(s, registry, cleavage_sites.get(sid))
            for sid, s in seqs.items()}
