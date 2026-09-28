"""Stage manifests: what each stage produced, and whether it is still valid.

EffectorHunt runs in three resumable stages inside one output directory:

    stage 1  secretome   getorf -> SignalP -> TM filter      -> secretome.faa
    stage 2  effectors   EffectorP 3.0 on the secretome      -> effectors.faa
    stage 3  classify    HMM + motif scan, class assignment  -> tables + FASTA

Each stage writes `<outdir>/stageN_<name>.json` recording the parameters that
mattered for it and the artefacts it produced. A later stage refuses to run if
its predecessor is missing, and warns if the predecessor was produced with
parameters that no longer match the ones you just asked for.

Why parameters are tracked per stage: re-running `classify` with a different
`--evalue` must NOT silently reuse a secretome that was built with a different
`--sp-tool`. Equally, changing `--evalue` must not force SignalP to run again
over 500,000 ORFs. The manifest is what makes both of those true.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional

from .utils import LOG

SECRETOME = "secretome"
EFFECTORS = "effectors"
CLASSIFY = "classify"
STAGE_ORDER = [SECRETOME, EFFECTORS, CLASSIFY]
STAGE_NUMBER = {SECRETOME: 1, EFFECTORS: 2, CLASSIFY: 3}

# Which Params fields each stage's result actually depends on. Changing a field
# outside its stage's list does not invalidate that stage.
STAGE_PARAMS: Dict[str, List[str]] = {
    SECRETOME: ["minsize", "maxsize", "find", "table", "min_aa",
                "sp_tool", "tm_tool", "organism", "sp_min_prob",
                "max_tm_helices", "tm_ignore_first_n"],
    EFFECTORS: ["run_effectorp", "effectorp_classes"],
    CLASSIFY: ["hmm_evalue", "hmm_dom_evalue", "hmm_min_score", "hmm_db_size",
               "hmm_incl_score", "use_ga_when_available",
               "hmm_iterations", "hmm_incl_evalue", "hmm_max_growth",
               "run_motif_regex", "motifs_file", "motif_assign", "strict"],
}


class StageError(RuntimeError):
    """A stage cannot run because a prerequisite is missing."""


# --------------------------------------------------------------------------
@dataclass
class Manifest:
    stage: str
    genome: str
    created: str = ""
    params: Dict[str, Any] = field(default_factory=dict)
    artefacts: Dict[str, str] = field(default_factory=dict)
    counts: Dict[str, int] = field(default_factory=dict)
    extra: Dict[str, Any] = field(default_factory=dict)
    tool_versions: Dict[str, str] = field(default_factory=dict)
    # Directory this manifest was LOADED from. Not written to disk. Used to
    # re-root artefact paths when a run directory has been moved or copied.
    loaded_from: Optional[Path] = field(default=None, repr=False, compare=False)

    # ------------------------------------------------------------------
    @staticmethod
    def path_for(outdir: Path, stage: str) -> Path:
        return Path(outdir) / f"stage{STAGE_NUMBER[stage]}_{stage}.json"

    def save(self, outdir: Path) -> Path:
        self.created = datetime.now().isoformat(timespec="seconds")
        if not self.tool_versions:
            # Populate here rather than at every call site: the field existed
            # unwritten for the tool's whole history precisely because it
            # depended on someone remembering. Probes are cached and never
            # raise, so this cannot fail a stage.
            try:
                from .versions import probe
                self.tool_versions = probe()
            except Exception:  # pragma: no cover - a record is not worth a run
                pass
        p = self.path_for(outdir, self.stage)
        p.parent.mkdir(parents=True, exist_ok=True)
        with open(p, "w") as fh:
            json.dump({
                "stage": self.stage, "genome": self.genome, "created": self.created,
                "params": self.params, "artefacts": self.artefacts,
                "counts": self.counts, "extra": self.extra,
                "tool_versions": self.tool_versions,
            }, fh, indent=2, default=str)
        LOG.debug("wrote manifest %s", p.name)
        return p

    @classmethod
    def load(cls, outdir: Path, stage: str) -> Optional["Manifest"]:
        p = cls.path_for(outdir, stage)
        if not p.exists():
            return None
        try:
            with open(p) as fh:
                d = json.load(fh)
        except (OSError, json.JSONDecodeError) as e:
            LOG.warning("could not read %s (%s); treating stage as absent", p.name, e)
            return None
        return cls(stage=d.get("stage", stage), genome=d.get("genome", ""),
                   created=d.get("created", ""), params=d.get("params", {}),
                   artefacts=d.get("artefacts", {}), counts=d.get("counts", {}),
                   extra=d.get("extra", {}), tool_versions=d.get("tool_versions", {}),
                   loaded_from=Path(outdir))

    # ------------------------------------------------------------------
    def _relocate(self, p: Path) -> Path:
        """Return p if it exists, else the same file under the directory this
        manifest was loaded from.

        Manifests record ABSOLUTE artefact paths. A run directory that is moved,
        archived, or downloaded from a data deposit therefore refused to resume
        ("recorded ... but that file is gone") even though every artefact was
        present beside the manifest. Every stage writes its artefacts inside the
        sample directory, so the relocated file is the same file. The longest
        path suffix that exists wins, so intermediate/<step>/<file> resolves to
        its own subdirectory rather than a same-named file elsewhere.
        """
        if p.exists() or self.loaded_from is None:
            return p
        parts = p.parts
        for k in range(1, len(parts)):
            cand = self.loaded_from.joinpath(*parts[k:])
            if cand.exists():
                LOG.info("artefact relocated: %s -> %s", p, cand)
                return cand
        return p

    def artefact(self, key: str) -> Path:
        if key not in self.artefacts:
            raise StageError(
                f"stage '{self.stage}' manifest has no artefact '{key}'. "
                f"Re-run that stage with --force.")
        p = self._relocate(Path(self.artefacts[key]))
        if not p.exists():
            raise StageError(
                f"stage '{self.stage}' recorded {key}={p}, but that file is gone. "
                f"Re-run:  effectorhunt {self.stage} ... --force")
        return p

    def artefact_or_none(self, key: str) -> Optional[Path]:
        try:
            return self.artefact(key)
        except StageError:
            return None


# --------------------------------------------------------------------------
def stage_params(params, stage: str) -> Dict[str, Any]:
    """Extract just the parameters that stage's output depends on."""
    return {k: getattr(params, k) for k in STAGE_PARAMS[stage] if hasattr(params, k)}


def diff_params(old: Dict[str, Any], new: Dict[str, Any]) -> List[str]:
    changed = []
    for k in sorted(set(old) | set(new)):
        a, b = old.get(k, "<unset>"), new.get(k, "<unset>")
        if a != b:
            changed.append(f"{k}: {a!r} -> {b!r}")
    return changed


def require(outdir: Path, stage: str, current_params=None,
            strict_params: bool = False) -> Manifest:
    """Load a prerequisite stage's manifest, or explain how to produce it."""
    m = Manifest.load(Path(outdir), stage)
    if m is None:
        raise StageError(
            f"stage '{stage}' has not been run in {outdir}.\n"
            f"  Run it first:  effectorhunt {stage} -o {outdir} ...\n"
            f"  Or run everything at once:  effectorhunt predict -i <genome> -o {outdir}")
    if current_params is not None:
        changed = diff_params(m.params, stage_params(current_params, stage))
        if changed:
            msg = (f"stage '{stage}' was produced with different settings:\n    "
                   + "\n    ".join(changed))
            if strict_params:
                raise StageError(
                    msg + f"\n  Re-run it:  effectorhunt {stage} -o {outdir} ... --force")
            LOG.warning("%s\n  Reusing it anyway. Pass --force to that stage to redo it.",
                        msg)
    return m


def is_current(outdir: Path, stage: str, params) -> bool:
    """True if the stage exists, its artefacts are on disk and params match."""
    m = Manifest.load(Path(outdir), stage)
    if m is None:
        return False
    if diff_params(m.params, stage_params(params, stage)):
        return False
    return all(Path(p).exists() for p in m.artefacts.values())


def describe(outdir: Path) -> List[str]:
    """Human-readable status of all three stages, for `effectorhunt status`."""
    lines = []
    for stage in STAGE_ORDER:
        m = Manifest.load(Path(outdir), stage)
        n = STAGE_NUMBER[stage]
        if m is None:
            lines.append(f"  {n}. {stage:<10} not run")
            continue
        missing = [k for k, p in m.artefacts.items() if not Path(p).exists()]
        state = "OK" if not missing else f"INCOMPLETE (missing: {', '.join(missing)})"
        counts = " ".join(f"{k}={v:,}" for k, v in m.counts.items())
        lines.append(f"  {n}. {stage:<10} {state:<12} {m.created}  {counts}")
    return lines
