"""Record the version of every external tool a run actually used.

`Manifest.tool_versions` existed as a declared field that nothing ever
wrote, so every manifest serialised an empty dict while claiming to be a
reproducibility record. A library or a genome result is only comparable to
another if the SignalP that produced the cleavage sites, the MAFFT that
produced the alignments and the HMMER that built the profiles are the same
- so those strings belong in the manifest, not in a lab notebook.

Probing is best-effort by design: a tool with no version flag records its
resolved path, which still distinguishes two installs. A probe never fails
a run.
"""
from __future__ import annotations

import shutil
import subprocess
from typing import Dict, List, Optional

# tool -> (argv tail used to ask for a version, substring that marks the line)
_PROBES = {
    "signalp":   (["-version"], "version"),
    "mafft":     (["--version"], "v"),
    "hmmbuild":  (["-h"], "HMMER"),
    "hmmsearch": (["-h"], "HMMER"),
    "getorf":    (["--version"], "."),
    "cd-hit":    ([], "CD-HIT"),
    "tmhmm":     ([], ""),          # no version flag; path only
    "effectorp": ([], ""),          # launching it costs a JVM start; path only
}

_CACHE: Dict[str, str] = {}


def _first_match(text: str, marker: str) -> Optional[str]:
    for line in text.splitlines():
        line = line.strip()
        if line and (not marker or marker.lower() in line.lower()):
            return line[:120]
    return None


def probe_one(tool: str, path: Optional[str] = None) -> str:
    """'<version> (<resolved path>)', or '<resolved path>' when unprobeable."""
    key = f"{tool}:{path}"
    if key in _CACHE:
        return _CACHE[key]
    exe = path or shutil.which(tool)
    if not exe:
        _CACHE[key] = "NOT FOUND"
        return _CACHE[key]
    args, marker = _PROBES.get(tool, ([], ""))
    ver = None
    if args:
        try:
            r = subprocess.run([exe] + args, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, text=True, timeout=20)
            ver = _first_match(r.stdout or "", marker)
        except Exception:
            ver = None
    _CACHE[key] = f"{ver} ({exe})" if ver else str(exe)
    return _CACHE[key]


def probe(tools: Optional[List[str]] = None, toolpaths=None) -> Dict[str, str]:
    """Version strings for `tools` (default: everything known)."""
    names = tools or list(_PROBES)
    out = {}
    for t in names:
        cfg_path = getattr(toolpaths, t.replace("-", ""), None) if toolpaths else None
        out[t] = probe_one(t, cfg_path)
    return out
