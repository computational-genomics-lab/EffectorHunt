"""Shared helpers: process running, FASTA IO, ID remapping, logging."""
from __future__ import annotations

import gzip
import logging
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Tuple

LOG = logging.getLogger("effectorhunt")


# --------------------------------------------------------------------------
# logging
# --------------------------------------------------------------------------
def setup_logging(verbose: bool = False, logfile: Optional[Path] = None) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    fmt = "[%(asctime)s] %(levelname)-7s %(message)s"
    handlers: List[logging.Handler] = [logging.StreamHandler(sys.stderr)]
    if logfile:
        logfile.parent.mkdir(parents=True, exist_ok=True)
        # APPEND, never truncate. Several commands share one output directory,
        # and a `classify` run must not wipe the log of a `predict` job that is
        # still running against the same directory.
        handlers.append(logging.FileHandler(logfile, mode="a"))
        with open(logfile, "a") as fh:
            fh.write(f"\n{'=' * 70}\n# {' '.join(sys.argv)}\n{'=' * 70}\n")
    logging.basicConfig(level=level, format=fmt, datefmt="%H:%M:%S", handlers=handlers)
    LOG.setLevel(level)


# --------------------------------------------------------------------------
# external tools
# --------------------------------------------------------------------------
class ToolMissingError(RuntimeError):
    """Raised when a required external binary cannot be located."""


REGISTRATION_URLS = {
    "signalp": "https://services.healthtech.dtu.dk/services/SignalP-5.0/  (academic licence, free registration)",
    "signalp6": "https://services.healthtech.dtu.dk/services/SignalP-6.0/ (academic licence; installs as a pip wheel after download)",
    "tmhmm": "https://services.healthtech.dtu.dk/services/TMHMM-2.0/     (academic licence, free registration)",
    "phobius": "https://software.sbc.su.se/cgi-bin/request.cgi?project=phobius (academic licence)",
    "biolib": "pip install pybiolib   (DeepTMHMM, no licence required)",
    "getorf": "conda install -c bioconda emboss",
    "transeq": "conda install -c bioconda emboss",
    "hmmsearch": "conda install -c bioconda hmmer",
    "hmmpress": "conda install -c bioconda hmmer",
    "EffectorP.py": "conda install -c bioconda effectorp   OR  https://github.com/JanaSperschneider/EffectorP-3.0",
}


# These tools locate their own data files relative to how they were invoked.
# SignalP 5.0 in particular joins its own directory onto argv[0]: called as
# `/usr/local/bin/signalp` it looks for assets under
# `/usr/local/bin/usr/local/bin/signalp` and dies. Called as bare `signalp`
# it works. So for these we deliberately invoke by name and let PATH resolve
# it, even though we verified an absolute path exists.
PATH_SENSITIVE_TOOLS = {"signalp", "signalp6", "targetp"}


def tool_location(name: str, explicit: Optional[str] = None) -> Optional[str]:
    """Absolute path of a tool, for logging. May differ from what we invoke."""
    if explicit:
        p = Path(os.path.expanduser(explicit))
        if p.exists():
            return str(p)
        return shutil.which(explicit)
    return shutil.which(name)


def resolve_tool(name: str, explicit: Optional[str] = None,
                 required: bool = True) -> Optional[str]:
    """Return the string to invoke. An explicit path from config.yaml wins.

    For PATH_SENSITIVE_TOOLS we return the bare command name whenever PATH
    resolves it to the same file, because those binaries break when handed an
    absolute path (see the comment above).
    """
    base = Path(name).name

    if explicit:
        p = Path(os.path.expanduser(explicit))
        target = str(p) if p.exists() else shutil.which(explicit)
        if not target:
            if required:
                raise ToolMissingError(
                    f"Configured path for '{name}' does not exist: {explicit}")
            return None
        if base in PATH_SENSITIVE_TOOLS:
            on_path = shutil.which(base)
            if on_path and os.path.realpath(on_path) == os.path.realpath(target):
                return base                      # invoke by name, not by path
            LOG.warning(
                "%s is configured as an absolute path (%s) but resolves its own "
                "data files relative to how it is invoked. If it fails with an "
                "'asset: open ...' error, remove the path from config.yaml and "
                "let PATH find it instead.", base, target)
        return target

    found = shutil.which(name)
    if found:
        return base if base in PATH_SENSITIVE_TOOLS else found
    if required:
        raise ToolMissingError(
            f"Required external tool '{name}' was not found on PATH.\n"
            f"  Obtain it here: {REGISTRATION_URLS.get(name, 'see PREREQUISITES.md')}\n"
            f"  Or set an absolute path in config.yaml under `tools:`."
        )
    return None


def run(cmd: List[str], cwd: Optional[Path] = None, stdout_path: Optional[Path] = None,
        check: bool = True) -> subprocess.CompletedProcess:
    """Run a subprocess, optionally streaming stdout to a file."""
    LOG.debug("RUN: %s", " ".join(str(c) for c in cmd))
    out_handle = open(stdout_path, "w") if stdout_path else subprocess.PIPE
    try:
        proc = subprocess.run(
            [str(c) for c in cmd],
            cwd=str(cwd) if cwd else None,
            stdout=out_handle,
            stderr=subprocess.PIPE,
            text=True,
        )
    finally:
        if stdout_path and hasattr(out_handle, "close"):
            out_handle.close()
    if check and proc.returncode != 0:
        # Several of these tools (EffectorP in particular) print their usage and
        # error messages to stdout, not stderr. Showing only stderr produces an
        # empty, useless failure message - so report both.
        out = ""
        if stdout_path:
            try:
                out = Path(stdout_path).read_text(errors="replace")[-2000:]
            except OSError:
                out = "(could not read redirected stdout)"
        else:
            out = (proc.stdout or "")[-2000:]
        err = (proc.stderr or "")[-2000:]
        parts = [f"Command failed (exit {proc.returncode}):",
                 f"  {' '.join(str(c) for c in cmd)}"]
        parts.append(f"--- stdout ---\n{out.strip() or '(empty)'}")
        parts.append(f"--- stderr ---\n{err.strip() or '(empty)'}")
        raise RuntimeError("\n".join(parts))
    return proc


# --------------------------------------------------------------------------
# FASTA
# --------------------------------------------------------------------------
@dataclass
class Record:
    id: str
    desc: str
    seq: str

    @property
    def header(self) -> str:
        return f"{self.id} {self.desc}".strip()

    def __len__(self) -> int:
        return len(self.seq)


def _open_maybe_gzip(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def read_fasta(path: Path) -> Iterator[Record]:
    """Streaming FASTA reader. Handles .gz."""
    with _open_maybe_gzip(path) as fh:
        rid, desc, chunks = None, "", []
        for line in fh:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith(">"):
                if rid is not None:
                    yield Record(rid, desc, "".join(chunks))
                head = line[1:].strip()
                parts = head.split(None, 1)
                rid = parts[0] if parts else "unnamed"
                desc = parts[1] if len(parts) > 1 else ""
                chunks = []
            else:
                chunks.append(line.strip())
        if rid is not None:
            yield Record(rid, desc, "".join(chunks))


def write_fasta(path: Path, records: Iterable[Record], width: int = 60) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with open(path, "w") as fh:
        for rec in records:
            fh.write(f">{rec.header}\n")
            for i in range(0, len(rec.seq), width):
                fh.write(rec.seq[i:i + width] + "\n")
            n += 1
    return n


def load_fasta_dict(path: Path) -> Dict[str, Record]:
    return {r.id: r for r in read_fasta(path)}


def count_fasta(path: Path) -> int:
    n = 0
    with _open_maybe_gzip(path) as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    return n


# --------------------------------------------------------------------------
# ID remapping
# --------------------------------------------------------------------------
_SAFE = re.compile(r"[^A-Za-z0-9_.\-]")


def sanitise(text: str) -> str:
    return _SAFE.sub("_", text)


# HMMER3's comparison pipeline aborts the WHOLE SEARCH on a target sequence
# longer than 100,000 residues:
#
#   Fatal exception (source file p7_pipeline.c, line 714):
#   Target sequence length > 100K, over comparison pipeline limit.
#
# It does not skip the offending sequence; it exits non-zero and nothing is
# searched. A single pathological ORF therefore destroys a run that may have
# spent hours in SignalP and TMHMM first - which is exactly what happened on a
# P. infestans assembly after 8 hours.
#
# Such ORFs are artefacts, not proteins. Long runs of N in an assembly
# translate to X, which is not a stop codon, so getorf emits one enormous
# open reading frame spanning the gap. No real effector is anywhere near this
# length (the largest CRNs are ~1,500 aa).
#
# We drop them at remap time - the single point every ORF passes through -
# and say loudly which ones went, rather than letting HMMER kill the run at
# the last step.
HMMER_MAX_TARGET_AA = 100_000


def remap_ids(in_fasta: Path, out_fasta: Path, map_tsv: Path,
              prefix: str = "EH", strip_stops: bool = True,
              max_aa: int = HMMER_MAX_TARGET_AA) -> Dict[str, str]:
    """Rewrite a FASTA with short, tool-safe IDs (EH0000001...).

    Several downstream binaries truncate or choke on long / whitespace-bearing
    headers (TMHMM 2.0 truncates at 20 chars and will silently collide getorf
    IDs). We therefore always work internally on compact IDs and restore the
    originals at report time.

    Sequences longer than `max_aa` are DROPPED and reported; see
    HMMER_MAX_TARGET_AA above. Pass max_aa=0 to disable, which will crash
    hmmsearch if any such sequence is present.

    Returns {internal_id: original_header}.
    """
    mapping: Dict[str, str] = {}
    oversized: List[Tuple[str, int]] = []
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    map_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_fasta, "w") as out, open(map_tsv, "w") as mp:
        mp.write("internal_id\toriginal_id\toriginal_description\tlength_aa\n")
        i = 0
        for rec in read_fasta(in_fasta):
            seq = rec.seq.replace("*", "") if strip_stops else rec.seq
            seq = seq.upper()
            if not seq:
                continue
            if max_aa and len(seq) > max_aa:
                oversized.append((rec.id, len(seq)))
                continue
            i += 1
            new_id = f"{prefix}{i:07d}"
            mapping[new_id] = rec.header
            out.write(f">{new_id}\n")
            for j in range(0, len(seq), 60):
                out.write(seq[j:j + 60] + "\n")
            mp.write(f"{new_id}\t{rec.id}\t{rec.desc}\t{len(seq)}\n")
    LOG.info("Remapped %d sequences -> %s", len(mapping), out_fasta.name)
    if oversized:
        LOG.warning(
            "Dropped %d sequence(s) longer than %s aa, which HMMER cannot "
            "search (it aborts the entire run, not just the sequence). These "
            "are assembly artefacts, not proteins - long N-runs translate to "
            "X, which is not a stop codon, so getorf spans the gap. Longest: "
            "%s (%s aa). Use --maxsize to cap ORF length at the getorf step "
            "if you see many.",
            len(oversized), f"{max_aa:,}",
            max(oversized, key=lambda x: x[1])[0],
            f"{max(o[1] for o in oversized):,}")
        for oid, olen in sorted(oversized, key=lambda x: -x[1])[:10]:
            LOG.warning("    dropped %s (%s aa)", oid, f"{olen:,}")
    return mapping


def load_id_map(map_tsv: Path) -> Dict[str, Tuple[str, str]]:
    out: Dict[str, Tuple[str, str]] = {}
    with open(map_tsv) as fh:
        next(fh, None)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3:
                out[f[0]] = (f[1], f[2])
    return out


def chunk_fasta(in_fasta: Path, out_dir: Path, chunk_size: int) -> List[Path]:
    """Split a FASTA into chunks of `chunk_size` records."""
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: List[Path] = []
    buf: List[Record] = []
    idx = 0
    for rec in read_fasta(in_fasta):
        buf.append(rec)
        if len(buf) >= chunk_size:
            idx += 1
            p = out_dir / f"chunk_{idx:04d}.faa"
            write_fasta(p, buf)
            paths.append(p)
            buf = []
    if buf:
        idx += 1
        p = out_dir / f"chunk_{idx:04d}.faa"
        write_fasta(p, buf)
        paths.append(p)
    return paths


def subset_fasta(in_fasta: Path, ids: Iterable[str], out_fasta: Path) -> int:
    wanted = set(ids)
    return write_fasta(out_fasta, (r for r in read_fasta(in_fasta) if r.id in wanted))
