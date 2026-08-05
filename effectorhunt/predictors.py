"""Wrappers + output parsers for SignalP, TMHMM/DeepTMHMM, Phobius, EffectorP 3.

Every wrapper returns a plain ``dict`` keyed by internal sequence ID so the
parsers can be unit-tested without the binaries being installed.

TargetP is deliberately NOT included: SignalP already provides the secretory
signal-peptide call, and stacking TargetP on top of it removes true positives
without adding independent evidence.
"""
from __future__ import annotations

import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

from .config import Config
from .utils import LOG, chunk_fasta, count_fasta, resolve_tool, run


# ==========================================================================
# SignalP
# ==========================================================================
@dataclass
class SPResult:
    has_sp: bool = False
    sp_type: str = "OTHER"
    cs_position: Optional[int] = None   # first residue of the mature peptide
    sp_score: Optional[float] = None     # probability of the WINNING class
    sp_prob: Optional[float] = None      # probability of a signal peptide
    tool: str = ""
    # sp_prob is kept separately because SignalP's binary verdict discards
    # marginal cases. Measured on curated positives: 8 of 129 known
    # H. arabidopsidis RxLRs and 10 of 83 functional P. viticola RxLRs get no
    # SP call, and a sequence with no SP cannot enter the secretome, reach
    # EffectorP, or anchor the RxLR motif. Retaining the probability allows
    # --sp-min-prob to recover the marginal ones.


_CS = re.compile(r"CS pos:\s*(\d+)-(\d+)")


def parse_signalp_short(path: Path, tool: str = "signalp5") -> Dict[str, SPResult]:
    """Parse SignalP 5.0 `-format short` or SignalP 6.0 `prediction_results.txt`.

    Both are tab-separated with a '# ID  Prediction  ...  CS Position' header,
    so one parser covers them. The column *order* of the probability columns
    differs between versions, which is why we key on the header line.
    """
    out: Dict[str, SPResult] = {}
    cols: List[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if line.startswith("#"):
                stripped = line.lstrip("#").strip()
                if stripped.lower().startswith("id"):
                    cols = [c.strip() for c in stripped.split("\t")]
                continue
            f = line.split("\t")
            if len(f) < 2:
                continue
            sid, pred = f[0].strip(), f[1].strip()
            res = SPResult(sp_type=pred, tool=tool)
            res.has_sp = pred.upper().startswith("SP") or pred.upper().startswith("LIPO") \
                or pred.upper().startswith("TAT")
            # probability of the winning class, if we can find its column
            if cols:
                for i, cname in enumerate(cols):
                    cname = cname.strip()
                    if i >= len(f):
                        continue
                    if cname == pred:
                        try:
                            res.sp_score = float(f[i])
                        except ValueError:
                            pass
                    # Total probability of ANY signal-peptide class. SignalP
                    # emits one column per class (SP(Sec/SPI), LIPO(Sec/SPII),
                    # TAT(Tat/SPI)...) plus OTHER; summing the SP-like columns
                    # gives the probability that a signal peptide is present at
                    # all, which is what a marginal-call threshold needs.
                    if cname.upper().startswith(("SP(", "LIPO(", "TAT(")):
                        try:
                            res.sp_prob = (res.sp_prob or 0.0) + float(f[i])
                        except ValueError:
                            pass
            if res.sp_prob is None and res.has_sp:
                res.sp_prob = res.sp_score
            m = _CS.search(line)
            if m:
                res.cs_position = int(m.group(2))   # mature peptide starts here
            out[sid] = res
    return out


def run_signalp5(faa: Path, outdir: Path, cfg: Config) -> Dict[str, SPResult]:
    exe = resolve_tool("signalp", cfg.tools.signalp)
    outdir.mkdir(parents=True, exist_ok=True)
    merged: Dict[str, SPResult] = {}
    parser = lambda p: parse_signalp_short(p, "signalp5")  # noqa: E731
    for i, chunk in _iter_chunks(faa, outdir, cfg, "SignalP 5"):
        prefix = outdir / f"sp5_{i:04d}"
        summary = Path(str(prefix) + "_summary.signalp5")
        if _chunk_complete(summary, chunk, parser):
            LOG.info("    already complete, skipping")
            merged.update(parser(summary))
            continue
        run([exe, "-fasta", str(chunk), "-org", cfg.params.organism,
             "-format", "short", "-prefix", str(prefix)])
        if not summary.exists():
            cands = list(outdir.glob(f"sp5_{i:04d}*summary*"))
            if not cands:
                raise RuntimeError(f"SignalP 5 produced no summary file for {chunk.name}")
            summary = cands[0]
        _mark_done(summary)
        merged.update(parser(summary))
    return merged


def run_signalp6(faa: Path, outdir: Path, cfg: Config) -> Dict[str, SPResult]:
    exe = resolve_tool("signalp6", cfg.tools.signalp6)
    outdir.mkdir(parents=True, exist_ok=True)
    merged: Dict[str, SPResult] = {}
    for i, chunk in enumerate(_chunks(faa, outdir, cfg), 1):
        d = outdir / f"sp6_{i:04d}"
        run([exe, "--fastafile", str(chunk), "--output_dir", str(d),
             "--organism", "eukarya", "--format", "none", "--mode", "fast"])
        res = d / "prediction_results.txt"
        if not res.exists():
            raise RuntimeError(f"SignalP 6 produced no prediction_results.txt in {d}")
        merged.update(parse_signalp_short(res, "signalp6"))
    return merged


# ==========================================================================
# TMHMM 2.0
# ==========================================================================
@dataclass
class TMResult:
    n_helices: int = 0
    topology: str = ""
    exp_aa: Optional[float] = None
    first60: Optional[float] = None
    tool: str = ""
    helix_starts: List[int] = field(default_factory=list)


_KV = re.compile(r"(\w+)=([^\s]+)")


def parse_tmhmm_short(path: Path) -> Dict[str, TMResult]:
    """Parse TMHMM 2.0 `-short` output.

    EH0000001  len=250  ExpAA=0.50  First60=0.10  PredHel=0  Topology=o
    """
    out: Dict[str, TMResult] = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = re.split(r"\s+", line)
            sid = parts[0]
            kv = dict(_KV.findall(line))
            res = TMResult(tool="tmhmm2")
            res.n_helices = int(kv.get("PredHel", 0))
            res.topology = kv.get("Topology", "")
            for key, attr in (("ExpAA", "exp_aa"), ("First60", "first60")):
                if key in kv:
                    try:
                        setattr(res, attr, float(kv[key]))
                    except ValueError:
                        pass
            res.helix_starts = _topology_helix_starts(res.topology)
            out[sid] = res
    return out


def _topology_helix_starts(topology: str) -> List[int]:
    """TMHMM topology strings look like 'o10-32i54-76o'. Return helix starts."""
    return [int(m.group(1)) for m in re.finditer(r"(\d+)-(\d+)", topology)]


def run_tmhmm2(faa: Path, outdir: Path, cfg: Config) -> Dict[str, TMResult]:
    """Run TMHMM 2.0 chunk by chunk.

    TMHMM 2.0 creates a scratch directory named TMHMM_<pid> in the CURRENT
    WORKING DIRECTORY and does not remove it. Run from a repo checkout, that
    leaves one directory per chunk lying in the source tree - a 1.5M-ORF genome
    at 20,000 sequences per chunk produces 77 of them per run, and several
    hundred accumulated here before anyone noticed.

    We therefore run it inside a scratch directory under --outdir and delete
    the leftovers afterwards, so the working directory is never touched.
    """
    exe = resolve_tool("tmhmm", cfg.tools.tmhmm)
    outdir.mkdir(parents=True, exist_ok=True)
    scratch = outdir / "_tmhmm_scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    merged: Dict[str, TMResult] = {}
    try:
        for i, chunk in _iter_chunks(faa, outdir, cfg, "TMHMM 2.0"):
            out = outdir / f"tmhmm_{i:04d}.short"
            if _chunk_complete(out, chunk, parse_tmhmm_short):
                LOG.info("    already complete, skipping")
                merged.update(parse_tmhmm_short(out))
                continue
            run([exe, "-short", str(chunk.resolve())],
                stdout_path=out, cwd=scratch)
            _mark_done(out)
            merged.update(parse_tmhmm_short(out))
    finally:
        # Remove TMHMM_<pid> dirs wherever they landed, including the working
        # directory if an older version of this code ran there.
        n = 0
        for base in (scratch, Path.cwd()):
            try:
                for d in base.glob("TMHMM_*"):
                    if d.is_dir():
                        shutil.rmtree(d, ignore_errors=True)
                        n += 1
            except OSError:
                pass
        shutil.rmtree(scratch, ignore_errors=True)
        if n:
            LOG.debug("cleaned %d TMHMM scratch directories", n)
    return merged


# ==========================================================================
# DeepTMHMM (free, via pybiolib) - gives BOTH topology and an SP call
# ==========================================================================
def parse_deeptmhmm_3line(path: Path) -> Dict[str, TMResult]:
    """Parse DeepTMHMM `predicted_topologies.3line`.

    >EH0000001 | SP+TM
    MKV...
    SSSSSSMMMMMMOOOO...
    Label alphabet: S=signal peptide, M=TM helix, I=inside, O=outside, B=beta.
    """
    out: Dict[str, TMResult] = {}
    with open(path) as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip()]
    i = 0
    while i < len(lines):
        if not lines[i].startswith(">"):
            i += 1
            continue
        head = lines[i][1:].strip()
        sid = head.split("|")[0].strip().split()[0]
        label = head.split("|", 1)[1].strip() if "|" in head else ""
        topo = lines[i + 2] if i + 2 < len(lines) else ""
        res = TMResult(tool="deeptmhmm", topology=label)
        res.n_helices = len(re.findall(r"M+", topo))
        res.helix_starts = [m.start() + 1 for m in re.finditer(r"M+", topo)]
        out[sid] = res
        i += 3
    return out


def deeptmhmm_sp_calls(path: Path) -> Dict[str, SPResult]:
    """DeepTMHMM also labels signal peptides; usable when no SignalP licence."""
    out: Dict[str, SPResult] = {}
    with open(path) as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip()]
    i = 0
    while i < len(lines):
        if not lines[i].startswith(">"):
            i += 1
            continue
        head = lines[i][1:].strip()
        sid = head.split("|")[0].strip().split()[0]
        label = head.split("|", 1)[1].strip().upper() if "|" in head else ""
        topo = lines[i + 2] if i + 2 < len(lines) else ""
        res = SPResult(tool="deeptmhmm", sp_type=label, has_sp=label.startswith("SP"))
        m = re.match(r"S+", topo)
        if m:
            res.cs_position = m.end() + 1
        out[sid] = res
        i += 3
    return out


def run_deeptmhmm(faa: Path, outdir: Path, cfg: Config) -> Path:
    """Run DeepTMHMM via pybiolib. Returns the merged 3line file path.

    biolib's output-directory flag has changed name between releases, so rather
    than guess it we run with cwd set to a per-chunk directory and let biolib
    write wherever it likes underneath, then find the result by name.
    """
    exe = resolve_tool("biolib", cfg.tools.deeptmhmm)
    outdir.mkdir(parents=True, exist_ok=True)
    results: List[Path] = []
    for i, chunk in enumerate(_chunks(faa, outdir, cfg), 1):
        d = outdir / f"deeptmhmm_{i:04d}"
        d.mkdir(parents=True, exist_ok=True)
        run([exe, "run", "DTU/DeepTMHMM", "--fasta", str(chunk)], cwd=d, check=False)
        cand = sorted(d.rglob("predicted_topologies.3line"))
        if cand:
            results.append(cand[0])
        else:
            LOG.warning("no predicted_topologies.3line under %s after chunk %d", d, i)
    if not results:
        raise RuntimeError(
            "DeepTMHMM produced no predicted_topologies.3line.\n"
            "  - `biolib` runs the model remotely by default and needs network "
            "access plus `biolib login`.\n"
            "  - For a local run it needs Docker.\n"
            "  - Check the output under "
            f"{outdir} for biolib's own error message.\n"
            "  If neither is available on this machine, stay on TMHMM 2.0 "
            "(--tm-tool tmhmm2)."
        )
    merged = outdir / "predicted_topologies.3line"
    with open(merged, "w") as out:
        for r in results:
            out.write(Path(r).read_text())
    return merged


# ==========================================================================
# Phobius (SP + TM in one pass, academic licence)
# ==========================================================================
def parse_phobius_short(path: Path):
    """Parse `phobius -short` output -> (sp_calls, tm_calls).

    SEQENCE ID   TM  SP  PREDICTION
    EH0000001     0   Y  n8-18c23/24o
    """
    sps: Dict[str, SPResult] = {}
    tms: Dict[str, TMResult] = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if line.upper().startswith("SEQENCE") or line.upper().startswith("SEQUENCE"):
                continue
            f = re.split(r"\s+", line.strip())
            if len(f) < 3:
                continue
            sid = f[0]
            try:
                ntm = int(f[1])
            except ValueError:
                continue
            has_sp = f[2].upper() == "Y"
            pred = f[3] if len(f) > 3 else ""
            sp = SPResult(has_sp=has_sp, sp_type="SP" if has_sp else "OTHER", tool="phobius")
            m = re.search(r"c(\d+)/(\d+)", pred)
            if m:
                sp.cs_position = int(m.group(2))
            sps[sid] = sp
            tms[sid] = TMResult(n_helices=ntm, topology=pred, tool="phobius")
    return sps, tms


def run_phobius(faa: Path, outdir: Path, cfg: Config):
    exe = resolve_tool("phobius", cfg.tools.phobius)
    outdir.mkdir(parents=True, exist_ok=True)
    sps: Dict[str, SPResult] = {}
    tms: Dict[str, TMResult] = {}
    for i, chunk in enumerate(_chunks(faa, outdir, cfg), 1):
        out = outdir / f"phobius_{i:04d}.short"
        run([exe, "-short", str(chunk)], stdout_path=out)
        s, t = parse_phobius_short(out)
        sps.update(s)
        tms.update(t)
    return sps, tms


# ==========================================================================
# EffectorP 3.0
# ==========================================================================
@dataclass
class EPResult:
    is_effector: bool = False
    call: str = "Non-effector"        # Cytoplasmic | Apoplastic | Both | Non-effector
    cytoplasmic: Optional[float] = None
    apoplastic: Optional[float] = None
    non_effector: Optional[float] = None


_PROB = re.compile(r"([0-9]*\.?[0-9]+)")


def _cell(text: str):
    """EffectorP cells look like 'Y (0.812)', '-', or a bare probability."""
    text = text.strip()
    if not text or text == "-":
        return False, None
    m = _PROB.search(text)
    prob = float(m.group(1)) if m else None
    positive = text.upper().startswith("Y") or (m is not None and text.upper().startswith("Y"))
    if not positive and m and len(text) == len(m.group(1)):
        positive = prob is not None and prob > 0.5
    return positive, prob


def parse_effectorp3(path: Path) -> Dict[str, EPResult]:
    """Parse EffectorP 3.0 tabular output.

    Identifier  Cytoplasmic effector  Apoplastic effector  Non-effector
    EH0000001   Y (0.812)             -                    -
    """
    out: Dict[str, EPResult] = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("-") or s.startswith("="):
                continue
            if s.lower().startswith("identifier"):
                continue
            if s.lower().startswith("number of") or s.lower().startswith("total"):
                continue
            f = line.split("\t")
            if len(f) < 4:
                continue
            sid = f[0].strip().split()[0] if f[0].strip() else ""
            if not sid:
                continue
            cyto_pos, cyto_p = _cell(f[1])
            apo_pos, apo_p = _cell(f[2])
            non_pos, non_p = _cell(f[3])
            res = EPResult(cytoplasmic=cyto_p, apoplastic=apo_p, non_effector=non_p)
            if cyto_pos and apo_pos:
                res.call, res.is_effector = "Both", True
            elif cyto_pos:
                res.call, res.is_effector = "Cytoplasmic", True
            elif apo_pos:
                res.call, res.is_effector = "Apoplastic", True
            else:
                res.call, res.is_effector = "Non-effector", False
            out[sid] = res
    return out


def run_effectorp3(faa: Path, outdir: Path, cfg: Config) -> Dict[str, EPResult]:
    """Run EffectorP 3.0.

    EffectorP locates its bundled WEKA jar relative to its own file
    (`<script_dir>/weka-3-8-4/weka.jar`). A copy of EffectorP.py placed on PATH
    without the rest of the distribution therefore fails, and the tool reports
    it on stdout with exit 1. Point `tools.effectorp` at the script inside its
    install directory, not at a copy in /usr/local/bin.
    """
    exe = resolve_tool("EffectorP.py", cfg.tools.effectorp)
    _check_effectorp_layout(exe)
    outdir.mkdir(parents=True, exist_ok=True)
    merged: Dict[str, EPResult] = {}
    for i, chunk in _iter_chunks(faa, outdir, cfg, "EffectorP 3.0"):
        out = outdir / f"effectorp_{i:04d}.tsv"
        # EffectorP can legitimately omit sequences it cannot score, so accept
        # 95% coverage rather than demanding every input back.
        if _chunk_complete(out, chunk, parse_effectorp3, tolerance=0.95):
            LOG.info("    already complete, skipping")
            merged.update(parse_effectorp3(out))
            continue
        cmd = [exe, "-i", str(chunk), "-o", str(out)]
        if str(exe).endswith(".py") and not shutil.which(str(exe)):
            cmd = ["python3", *cmd]
        try:
            run(cmd)
            _mark_done(out)
        except RuntimeError as e:
            if "WEKA" in str(e) or "weka" in str(e):
                raise RuntimeError(
                    f"{e}\n\n"
                    f"EffectorP cannot find its bundled WEKA jar. It looks for\n"
                    f"  <directory of EffectorP.py>/weka-3-8-4/weka.jar\n"
                    f"so the script must be run from inside its own installation, "
                    f"not from a copy on PATH.\n"
                    f"Fix: set the real path in config.yaml, e.g.\n"
                    f"  tools:\n"
                    f"    effectorp: /path/to/EffectorP-3.0/EffectorP.py\n"
                    f"Find it with:  find $HOME -name weka.jar 2>/dev/null"
                ) from None
            raise
        merged.update(parse_effectorp3(out))
    return merged


def _check_effectorp_layout(exe: str) -> None:
    """Warn before running if the WEKA jar is not next to the script."""
    script_dir = Path(exe).resolve().parent
    if not list(script_dir.glob("weka*/weka.jar")):
        LOG.warning(
            "No weka*/weka.jar found next to %s. EffectorP resolves WEKA "
            "relative to its own location and will fail. Point tools.effectorp "
            "at the script inside the EffectorP-3.0 install directory.", exe)


# ==========================================================================
# shared
# ==========================================================================
def _chunks(faa: Path, outdir: Path, cfg: Config) -> List[Path]:
    n = count_fasta(faa)
    if n <= cfg.params.chunk_size:
        return [faa]
    LOG.info("Splitting %s sequences into chunks of %s", f"{n:,}", f"{cfg.params.chunk_size:,}")
    return chunk_fasta(faa, outdir / "chunks", cfg.params.chunk_size)


def _chunk_complete(out_path: Path, chunk: Path, parser,
                    tolerance: float = 1.0) -> bool:
    """Has this chunk already been processed, completely?

    Long runs get interrupted. Rather than trusting that an output file exists
    (it may have been truncated mid-write), we parse it and require results for
    at least `tolerance` of the input sequences. A partial file fails and is
    redone.

    A `.done` marker written after a successful run takes precedence. Without
    it, a tool that legitimately omits some inputs (EffectorP skips sequences
    it cannot score) would look permanently incomplete and be re-run on every
    resume - turning a resume into an infinite redo.
    """
    try:
        if _done_marker(out_path).exists():
            return True
        if not out_path.exists() or out_path.stat().st_size == 0:
            return False
        return len(parser(out_path)) >= tolerance * count_fasta(chunk)
    except Exception:
        return False


def _done_marker(out_path: Path) -> Path:
    return out_path.with_suffix(out_path.suffix + ".done")


def _mark_done(out_path: Path) -> None:
    """Record that this chunk finished, so resume never redoes it."""
    try:
        _done_marker(out_path).write_text("ok\n")
    except OSError:
        pass


def _iter_chunks(faa: Path, outdir: Path, cfg: Config, label: str):
    """Yield (index, chunk) and log progress.

    Without this a 95-chunk SignalP run prints nothing for hours and looks hung.
    """
    chunks = _chunks(faa, outdir, cfg)
    total = len(chunks)
    if total > 1:
        LOG.info("%s: %d chunks to process", label, total)
    for i, chunk in enumerate(chunks, 1):
        if total > 1:
            LOG.info("  %s chunk %d/%d (%.0f%%)", label, i, total, 100.0 * (i - 1) / total)
        yield i, chunk
    if total > 1:
        LOG.info("%s: all %d chunks done", label, total)
