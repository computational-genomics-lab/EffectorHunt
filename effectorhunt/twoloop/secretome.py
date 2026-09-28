"""Stage 1 annotation: signal peptide AND NOT TM helix -> secreted.

SignalP 5, Phobius, TMHMM 2, DeepTMHMM and EffectorP 3 are licence-gated or
web-hosted, so EffectorHunt does not bundle them. Two ways to use them:
  1. run them yourself and pass the output files (--signalp-out etc.)  [recommended]
  2. have them on PATH and pass --run-secretome (commands in RUNNERS below).
Annotation is written to every row; it never removes a sequence from Stage 3.
"""
import re
import logging
import shutil
import subprocess
from pathlib import Path
from typing import Dict, Optional

LOG = logging.getLogger(__name__)

# ------------------------------------------------------------------ parsers
def parse_signalp5(path) -> Dict[str, Optional[int]]:
    """*_summary.signalp5: ID  Prediction  ...  'CS pos: 20-21. ...'
    Returns id -> cleavage position (int) for SP(Sec/SPI) calls, None otherwise.
    LIPO/TAT are not treated as classical secretion."""
    out = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        sid, pred = f[0].split()[0], f[1]
        cs = None
        if pred.startswith("SP"):
            m = re.search(r"CS pos:\s*(\d+)-", line)
            cs = int(m.group(1)) if m else 0
        out[sid] = cs
    return out


def parse_phobius_short(path):
    """phobius -short: 'ID  TM  SP  PREDICTION' -> (sp_end or None, tm_count)."""
    sp, tm = {}, {}
    for line in open(path):
        f = line.split()
        if len(f) < 4 or f[0] == "SEQENCE":
            continue
        sid, ntm, has_sp, pred = f[0], int(f[1]), f[2], f[3]
        m = re.search(r"c(\d+)/", pred)
        sp[sid] = (int(m.group(1)) if m else 0) if has_sp == "Y" else None
        tm[sid] = ntm
    return sp, tm


def parse_tmhmm_short(path, sp=None, sp_overlap_slack=10):
    """tmhmm -short: '... PredHel=N  Topology=o5-27i...'. Helices that start inside
    the signal peptide (+slack) are ignored, because TMHMM routinely calls the SP
    h-region as a helix. Returns id -> number of TM helices outside the SP."""
    sp = sp or {}
    out = {}
    for line in open(path):
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split("\t")
        sid = f[0].split()[0]
        topo = next((x.split("=", 1)[1] for x in f if x.startswith("Topology=")), "")
        spans = [(int(a), int(b)) for a, b in re.findall(r"(\d+)-(\d+)", topo)]
        cut = (sp.get(sid) or 0) + sp_overlap_slack if sp.get(sid) is not None else 0
        out[sid] = sum(1 for a, _ in spans if a > cut)
    return out


def parse_deeptmhmm_gff(path, sp=None, sp_overlap_slack=10):
    sp = sp or {}
    out = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 4:
            continue
        sid = f[0]
        out.setdefault(sid, 0)
        if f[1].strip() == "TMhelix":
            cut = (sp.get(sid) or 0) + sp_overlap_slack if sp.get(sid) is not None else 0
            if int(f[2]) > cut:
                out[sid] += 1
    return out


def parse_effectorp3(path) -> Dict[str, str]:
    """EffectorP 3.0 tab output; last column is the prediction string."""
    out = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        out[f[0].split()[0]] = f[-1].strip()
    return out


# ------------------------------------------------------------------ runners
RUNNERS = {
    "signalp": lambda faa, od: (["signalp", "-fasta", str(faa), "-org", "euk", "-format", "short",
                                 "-prefix", str(od / "signalp")], od / "signalp_summary.signalp5"),
    "phobius": lambda faa, od: (["phobius.pl", "-short", str(faa)], od / "phobius.short"),
    "tmhmm": lambda faa, od: (["tmhmm", "-short", str(faa)], od / "tmhmm.short"),
    "effectorp": lambda faa, od: (["EffectorP.py", "-i", str(faa), "-o", str(od / "effectorp.txt")],
                                  od / "effectorp.txt"),
}


def run_tool(tool, faa: Path, od: Path, tools=None) -> Optional[Path]:
    """Run an external predictor, honouring configured tool paths.

    Two defects are fixed here, both of which alter results silently rather
    than failing. First, the RUNNERS table invokes every tool by bare name,
    so a path configured under `tools:` was applied by the main pipeline and
    ignored by the twoloop engine - the same config produced two different
    behaviours. Second, an absent binary returned None, the annotation became
    'NA', and the build carried on: a library built without EffectorP on PATH
    is not the same library, and nothing recorded that. It now warns loudly.

    `tools` is a ToolPaths; when omitted the default config search supplies
    one, so twoloop picks up config/config.yaml exactly as the CLI does.
    """
    cmd, out = RUNNERS[tool](faa, od)
    if tools is None:
        from ..config import Config           # local: avoids an import cycle
        tools = Config.load().tools
    configured = getattr(tools, tool, None)
    exe = configured or shutil.which(cmd[0])
    if not exe:
        LOG.warning(
            "%s not found (not on PATH and tools.%s is unset). This step is "
            "being SKIPPED, not failed: its annotation column will be NA and "
            "the result will differ from a run where %s was available.",
            cmd[0], tool, cmd[0])
        return None
    if tool == "effectorp":
        try:
            from ..predictors import _check_effectorp_layout
            _check_effectorp_layout(exe)       # warns if the WEKA jar is not beside it
        except Exception:                      # never let a diagnostic break the run
            pass
    cmd = [str(exe)] + cmd[1:]
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
    if tool in ("phobius", "tmhmm"):
        out.write_text(r.stdout)
    return out


def annotate(ids, signalp_out=None, phobius_out=None, tm_out=None, tm_format="tmhmm",
             effectorp_out=None, sp_overlap_slack=10):
    """Returns id -> dict(signal_peptide, tm_helices, secreted, effectorp).
    Values are 'NA' where the tool was not supplied: secreted is never guessed."""
    sp, tm, efp = {}, {}, {}
    if signalp_out:
        sp.update(parse_signalp5(signalp_out))
    if phobius_out:
        psp, ptm = parse_phobius_short(phobius_out)
        for k, v in psp.items():            # SignalP OR Phobius
            if sp.get(k) is None:
                sp[k] = v
        if not tm_out:
            tm.update(ptm)
    if tm_out:
        parser = parse_tmhmm_short if tm_format == "tmhmm" else parse_deeptmhmm_gff
        tm.update(parser(tm_out, sp, sp_overlap_slack))
    if effectorp_out:
        efp = parse_effectorp3(effectorp_out)
    have_sp = bool(signalp_out or phobius_out)
    have_tm = bool(tm_out or phobius_out)
    ann = {}
    for i in ids:
        s = sp.get(i) if have_sp else "NA"
        t = tm.get(i, 0) if have_tm else "NA"
        if have_sp and have_tm:
            sec = "yes" if (s is not None and t == 0) else "no"
        else:
            sec = "NA"
        e = efp.get(i, "NA") if effectorp_out else "NA"
        ann[i] = dict(signal_peptide="NA" if s == "NA" else ("yes" if s is not None else "no"),
                      # the POSITION, not just the yes/no: cleavage-anchored
                      # motif rules need it, and it is discarded nowhere else.
                      cleavage_site=(None if s in ("NA", None) else s),
                      tm_helices=t, secreted=sec, effectorp=e)
    return ann


def effectorp_positive(v: str) -> bool:
    return v not in ("NA", "") and not v.lower().startswith("non")
