#!/usr/bin/env python3
"""Diagnose an EffectorHunt installation, and optionally repair and configure it.

    python3 scripts/eh_doctor.py                 # report only, changes nothing
    python3 scripts/eh_doctor.py --fix           # repair + write config/config.yaml
    python3 scripts/eh_doctor.py --fix -o ~/.config/effectorhunt/config.yaml
    python3 scripts/eh_doctor.py --effectorp /path/to/EffectorP-3.0/EffectorP.py

Stdlib only, so it runs before anything is installed.

What it checks, and why each one is here
----------------------------------------
* java            EffectorP classifies by calling `java -cp .../weka.jar`.
                  environment.yml does not install a JRE, so a conda-only
                  setup can satisfy every documented dependency and still fail.
* EffectorP 3.0   The usual failure is not a missing tool but a BROKEN LAYOUT.
                  EffectorP resolves functions.py, 18 TrainingData_* folders
                  and weka-3-8-4/weka.jar beside its own file, and ships the
                  jar zipped. A copy on PATH, or an unzipped distribution,
                  both pass a `which EffectorP.py` check and then die in
                  stage 2 - after SignalP and TMHMM have already burned the
                  best part of an hour. This script runs EffectorP for real
                  on two sequences instead of trusting `which`.
* getorf/hmmsearch Needed by stages 1 and 3.
* signalp/tmhmm   Academic licence, cannot be installed automatically.
* models          A registered class whose .hmm is absent is skipped silently.

Writing config.yaml deliberately leaves `signalp` BLANK. SignalP 5 resolves
its own data files relative to how it was invoked, so an absolute path makes it
look for <dir><dir>/signalp and fail. EffectorHunt invokes it by bare name;
that is correct and must not be "fixed".
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

GREEN, RED, YELLOW, BLUE, DIM, RESET = (
    "\033[32m", "\033[31m", "\033[33m", "\033[36m", "\033[2m", "\033[0m")
if not sys.stdout.isatty():
    GREEN = RED = YELLOW = BLUE = DIM = RESET = ""

OK, WARN, BAD = "OK  ", "WARN", "MISS"
rows: list[tuple[str, str, str, str]] = []     # status, name, where, note
advice: list[str] = []


def add(status: str, name: str, where: str = "", note: str = "") -> None:
    rows.append((status, name, where, note))


# --------------------------------------------------------------------------
# search helpers
# --------------------------------------------------------------------------
def search_roots() -> list[Path]:
    roots: list[Path] = []
    conda = os.environ.get("CONDA_PREFIX")
    if conda:
        roots.append(Path(conda))
    home = Path.home()
    roots += [home / "tools", home / "bin", home / "software", home / "opt",
              Path("/opt"), Path("/usr/local"), Path("/usr/share"), home]
    seen, out = set(), []
    for r in roots:
        rp = str(r)
        if rp not in seen and r.is_dir():
            seen.add(rp)
            out.append(r)
    return out


SKIP_DIRS = {".git", "__pycache__", "node_modules", ".cache", ".conda", "pkgs",
             "site-packages", ".npm", ".vscode-server", "Downloads", "proc",
             "sys", "dev", ".local/share/Trash", "eh_runs", "results"}


def find_files(filename: str, roots: list[Path], max_depth: int = 4,
               budget_s: float = 20.0, limit: int = 40) -> list[Path]:
    """Bounded breadth-limited search. Deliberately not exhaustive: a slow
    doctor that scans an entire home directory is a doctor nobody runs."""
    found: list[Path] = []
    deadline = time.time() + budget_s
    for root in roots:
        base_depth = len(root.parts)
        for dirpath, dirnames, filenames in os.walk(root, topdown=True,
                                                    onerror=lambda e: None):
            if time.time() > deadline or len(found) >= limit:
                return found
            depth = len(Path(dirpath).parts) - base_depth
            if depth >= max_depth:
                dirnames[:] = []
                continue
            dirnames[:] = [d for d in dirnames
                           if d not in SKIP_DIRS and not d.startswith(".")]
            if filename in filenames:
                found.append(Path(dirpath) / filename)
    return found


def which(name: str) -> str | None:
    return shutil.which(name)


# --------------------------------------------------------------------------
# EffectorP
# --------------------------------------------------------------------------
PROBE = (
    ">probe_effector\n"
    "MRSFHALLLAALSLSTNVAAARSLRNHDEERGLFSRTRWLSDALTPEKVNKLLHLDKAGDDLL"
    "ANPQYSTWVKYVDDFNKKNPSQKVSMLSTLQSQYGDDGLSKMLDAAKKVPSTEKLATKLQTAQ\n"
    ">probe_noneffector\n"
    "MKVLSAAVLATLVSAAPVLEERQACSGSWDGSCAKSWSSSECSKHCSSKGGSCSYSSDGKCVC"
    "SYCSSSSAPSVTVTSSAPSSSAPVSSAPVSSAPASSAPVSSAPASSAPVSSAPASSAPVSSAP\n"
)


def effectorp_layout(script: Path) -> tuple[list[str], list[str]]:
    """Return (problems, repairs_possible) for an EffectorP.py location."""
    d = script.resolve().parent
    problems, repairs = [], []
    if not (d / "functions.py").exists():
        problems.append("functions.py is not beside it (this is a stray copy, "
                        "not an installation)")
    if not list(d.glob("TrainingData_*")):
        problems.append("no TrainingData_* directories beside it")
    if not list(d.glob("weka*/weka.jar")):
        zips = list(d.glob("weka*.zip"))
        if zips:
            problems.append(f"{zips[0].name} has not been unzipped")
            repairs.append(f"unzip {zips[0].name}")
        else:
            problems.append("no weka*/weka.jar and no weka*.zip beside it")
    return problems, repairs


def effectorp_runs(script: Path) -> tuple[bool, str]:
    """Actually run EffectorP on two sequences. The only check that counts."""
    tmp = Path(tempfile.mkdtemp())
    try:
        fa = tmp / "probe.faa"
        fa.write_text(PROBE)
        out = tmp / "out.tsv"
        cmd = [sys.executable, str(script), "-i", str(fa), "-o", str(out)]
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        except subprocess.TimeoutExpired:
            return False, "timed out after 10 minutes"
        if r.returncode != 0:
            first = next((ln for ln in (r.stdout + r.stderr).splitlines()
                          if ln.strip()), "no output")
            return False, f"exit {r.returncode}: {first.strip()}"
        if not out.exists() or not out.read_text().strip():
            return False, "exit 0 but wrote no results"
        n = len([ln for ln in out.read_text().splitlines() if ln.strip()])
        return True, f"classified 2 probe sequences ({n} lines out)"
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def check_effectorp(fix: bool, explicit: str | None) -> str | None:
    candidates: list[Path] = []
    if explicit:
        candidates.append(Path(explicit).expanduser())
    else:
        w = which("EffectorP.py") or which("EffectorP3.py") or which("EffectorP")
        if w:
            candidates.append(Path(w))
        candidates += find_files("EffectorP.py", search_roots())

    seen, uniq = set(), []
    for c in candidates:
        rc = str(c.resolve()) if c.exists() else str(c)
        if rc not in seen:
            seen.add(rc)
            uniq.append(c)

    if not uniq:
        add(BAD, "EffectorP.py", "", "not found anywhere searched")
        advice.append("EffectorP 3.0 is not installed. Install it with:\n"
                      "     bash scripts/install_effectorp.sh --write-config")
        return None

    working: str | None = None
    for c in uniq:
        if not c.exists():
            add(BAD, "EffectorP.py", str(c), "path does not exist")
            continue
        problems, repairs = effectorp_layout(c)
        if problems and fix and repairs:
            d = c.resolve().parent
            zips = list(d.glob("weka*.zip"))
            if zips and shutil.which("unzip"):
                print(f"{BLUE}-> repairing: unzip {zips[0].name} in {d}{RESET}")
                r = subprocess.run(["unzip", "-q", "-o", zips[0].name],
                                   cwd=str(d), capture_output=True, text=True)
                if r.returncode == 0:
                    problems, repairs = effectorp_layout(c)
                else:
                    print(f"{RED}   unzip failed: {r.stderr.strip()[:200]}{RESET}")
        if problems:
            add(BAD, "EffectorP.py", str(c), "; ".join(problems))
            if repairs and not fix:
                advice.append(f"EffectorP at {c} needs: {', '.join(repairs)}.\n"
                              f"     Re-run with --fix, or: "
                              f"cd {c.resolve().parent} && unzip weka-3-8-4.zip")
            continue
        ran, note = effectorp_runs(c)
        if ran:
            add(OK, "EffectorP.py", str(c), note)
            working = working or str(c)
        else:
            add(BAD, "EffectorP.py", str(c), note)

    if working is None:
        stray = [r for r in rows if r[1] == "EffectorP.py" and "stray copy" in r[3]]
        if stray:
            advice.append(
                "Every EffectorP.py found is a stray copy or an unpacked "
                "distribution.\n"
                "     Install a real one and point the config at it:\n"
                "       bash scripts/install_effectorp.sh --write-config\n"
                "     Do not copy or symlink EffectorP.py onto PATH - it "
                "resolves functions.py,\n"
                "     TrainingData_* and weka-3-8-4/weka.jar beside its own file.")
        else:
            advice.append("EffectorP was found but does not run. The note above "
                          "is EffectorP's own first line of output.")
    else:
        # A broken copy somewhere else on the machine is not blocking once a
        # working install exists - but it is still worth saying, because
        # EffectorHunt resolves EffectorP from PATH when the config does not
        # name it, and that is precisely how a working install gets bypassed.
        broken = [i for i, r in enumerate(rows)
                  if r[1] == "EffectorP.py" and r[0] == BAD]
        for i in broken:
            status, name, where, note = rows[i]
            rows[i] = (WARN, name, where,
                       note + " - not used once tools.effectorp names the working "
                              "install, but remove it if you can")
        if broken:
            advice.append(
                "A working EffectorP is installed, but there is also a broken "
                "copy on this machine.\n"
                "     EffectorHunt falls back to PATH when tools.effectorp is "
                "blank, so make sure\n"
                "     your config names the working one (--fix does this):\n"
                f"       effectorp: {working}")
    return working


# --------------------------------------------------------------------------
# the rest of the tools
# --------------------------------------------------------------------------
def check_simple() -> dict[str, str]:
    found: dict[str, str] = {}

    v = sys.version_info
    add(OK if v >= (3, 8) else BAD, "python3",
        sys.executable, f"{v.major}.{v.minor}.{v.micro}" +
        ("" if v >= (3, 8) else " - EffectorHunt needs >= 3.8"))

    try:
        import yaml  # noqa: F401
        add(OK, "PyYAML", "", "importable")
    except ImportError:
        add(BAD, "PyYAML", "", "not importable - EffectorHunt cannot read configs")
        advice.append("Install PyYAML:  pip install pyyaml")

    eh = which("effectorhunt")
    if eh:
        try:
            ver = subprocess.run([eh, "--version"], capture_output=True,
                                 text=True, timeout=60).stdout.strip()
        except Exception:
            ver = "version call failed"
        add(OK, "effectorhunt", eh, ver)
    else:
        add(BAD, "effectorhunt", "", "not on PATH")
        advice.append("Install EffectorHunt itself:  pip install -e .")

    j = which("java")
    if j:
        try:
            out = subprocess.run([j, "-version"], capture_output=True, text=True,
                                 timeout=60)
            # JAVA_TOOL_OPTIONS noise comes first on some systems; take the
            # line that actually carries a version.
            lines = [ln.strip() for ln in (out.stderr + out.stdout).splitlines()
                     if ln.strip()]
            line = next((ln for ln in lines if "version" in ln.lower()),
                        lines[0] if lines else "")
            line = line[:60]
        except Exception:
            line = ""
        add(OK, "java", j, line + "  (required by EffectorP/WEKA)")
    else:
        add(BAD, "java", "", "not found - EffectorP cannot run its WEKA classifier")
        advice.append("Install a JRE:\n"
                      "       conda install -c conda-forge openjdk     # in your env\n"
                      "       sudo apt-get install default-jre         # system-wide")

    for name, why, needed in (
            ("getorf",    "stage 1 ORF calling (EMBOSS)",        True),
            ("transeq",   "only with params.find 2 or 3 (EMBOSS)", False),
            ("hmmsearch", "stage 3 class HMMs (HMMER)",          True),
            ("hmmbuild",  "only with --iterate > 1 (HMMER)",     False),
            ("mafft",     "only for twoloop build",              False),
            ("cd-hit",    "only for build-model clustering",     False),
            ("unzip",     "unpacking EffectorP's bundled WEKA",  False)):
        p = which(name)
        if p:
            add(OK, name, p, why)
            found[name] = p
        else:
            add(BAD if needed else WARN, name, "", f"not found - {why}")
            if needed:
                advice.append(f"{name} is required. conda install -c bioconda "
                              f"{'emboss' if name in ('getorf', 'transeq') else 'hmmer'}")

    for name, why in (("signalp", "default --sp-tool signalp5"),
                      ("tmhmm", "default --tm-tool tmhmm2")):
        p = which(name)
        if p:
            add(OK, name, p, why + ("  (invoked by bare name; see note below)"
                                    if name == "signalp" else ""))
            found[name] = p
        else:
            add(WARN, name, "", f"not found - {why}; academic licence required")
            advice.append(f"{name} needs a free academic licence - see "
                          f"PREREQUISITES.md.\n"
                          f"     Licence-free alternative: "
                          f"--sp-tool deeptmhmm --tm-tool deeptmhmm")
    return found


def check_models() -> None:
    models_yaml = REPO / "config" / "models.yaml"
    if not models_yaml.exists():
        add(BAD, "config/models.yaml", "", "missing from the checkout")
        return
    try:
        import yaml
    except ImportError:
        add(WARN, "models", str(models_yaml), "cannot verify without PyYAML")
        return
    data = yaml.safe_load(models_yaml.read_text()) or {}
    missing = []
    total = 0
    for cls, entries in (data.get("classes") or {}).items():
        for e in entries or []:
            total += 1
            p = (models_yaml.parent / e["path"]).resolve()
            if not p.exists():
                missing.append(f"{cls}:{e.get('name')}")
    if missing:
        add(WARN, "class HMMs", str(REPO / "models"),
            f"{len(missing)} of {total} registered models absent "
            f"({', '.join(missing[:4])}{'...' if len(missing) > 4 else ''}) - "
            f"those classes are skipped silently")
    else:
        add(OK, "class HMMs", str(REPO / "models"), f"all {total} registered "
            f"models present")


# --------------------------------------------------------------------------
# config writing
# --------------------------------------------------------------------------
TEMPLATE = """\
# EffectorHunt configuration - written by scripts/eh_doctor.py on {date}
#
# Regenerate with:  python3 scripts/eh_doctor.py --fix
# Every path below was verified on this machine at that time.

tools:
  getorf:    {getorf}
  transeq:   {transeq}
  hmmsearch: {hmmsearch}
  hmmbuild:  {hmmbuild}

  # LEFT BLANK ON PURPOSE. SignalP 5.0 locates its own data files relative to
  # how it was invoked, so giving it an absolute path makes it search
  # <dir><dir>/signalp and fail. EffectorHunt invokes it by bare name, which is
  # correct. Do not fill this in.
  signalp:
  tmhmm:     {tmhmm}

  # EffectorP must be the script INSIDE its own install directory: it resolves
  # functions.py, the TrainingData_* folders and weka-3-8-4/weka.jar beside its
  # own file. A copy on PATH is found, runs, and then dies in stage 2.
  effectorp: {effectorp}

  mafft:     {mafft}
  clustalw:

  signalp6:
  phobius:
  deeptmhmm:

params:
  minsize: 90
  maxsize:
  find: 1
  table: 0

  sp_tool: signalp5
  tm_tool: tmhmm2
  organism: euk
  max_tm_helices: 0
  tm_ignore_first_n: 60

  run_effectorp: true
  effectorp_classes: [cytoplasmic, apoplastic]

  hmm_evalue: 1.0e-5
  hmm_dom_evalue: 1.0e-3
  use_ga_when_available: true
  hmm_iterations: 1

  run_motif_regex: true
  motif_assign: true

  strict: false
  threads: {threads}
  chunk_size: 20000
  keep_intermediate: true
"""


def write_config(path: Path, found: dict[str, str], effectorp: str | None) -> None:
    body = TEMPLATE.format(
        date=time.strftime("%Y-%m-%d %H:%M"),
        getorf=found.get("getorf", ""),
        transeq=found.get("transeq", ""),
        hmmsearch=found.get("hmmsearch", ""),
        hmmbuild=found.get("hmmbuild", ""),
        tmhmm=found.get("tmhmm", ""),
        mafft=found.get("mafft", ""),
        effectorp=effectorp or "",
        threads=min(16, os.cpu_count() or 4))
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        backup = path.with_suffix(path.suffix + "." + time.strftime("%Y%m%d%H%M%S") + ".bak")
        shutil.copy2(path, backup)
        print(f"{BLUE}-> existing config backed up to {backup}{RESET}")
    path.write_text(body)
    print(f"{BLUE}-> wrote {path}{RESET}")
    if not effectorp:
        print(f"{YELLOW}   tools.effectorp was left blank: no working EffectorP "
              f"was found.{RESET}")


# --------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(
        description="Diagnose (and optionally repair) an EffectorHunt installation.")
    ap.add_argument("--fix", action="store_true",
                    help="unzip a bundled WEKA if that is all that is wrong, and "
                         "write a config file with the verified paths")
    ap.add_argument("-o", "--out", default=str(REPO / "config" / "config.yaml"),
                    help="where --fix writes the config (default: config/config.yaml)")
    ap.add_argument("--effectorp", default=None,
                    help="check this EffectorP.py instead of searching")
    ap.add_argument("--no-run-effectorp", action="store_true",
                    help="skip the live EffectorP probe (faster, much weaker)")
    a = ap.parse_args()

    print(f"{BLUE}EffectorHunt doctor{RESET}  -  repo: {REPO}")
    print(f"{DIM}  report only; nothing is changed without --fix{RESET}"
          if not a.fix else f"{DIM}  --fix: will unzip a bundled WEKA and write "
                            f"{a.out}{RESET}")
    print()

    found = check_simple()
    check_models()
    if a.no_run_effectorp:
        global effectorp_runs
        effectorp_runs = lambda p: (True, "live probe skipped (--no-run-effectorp)")  # noqa: E731
    print(f"{DIM}  probing EffectorP (runs it on two sequences; takes a few "
          f"seconds)...{RESET}")
    effectorp = check_effectorp(a.fix, a.effectorp)

    name_w = max(len(r[1]) for r in rows) + 1
    where_w = min(60, max((len(r[2]) for r in rows), default=10) + 1)
    print()
    for status, name, where, note in rows:
        colour = {OK: GREEN, WARN: YELLOW, BAD: RED}[status]
        print(f"  {colour}{status}{RESET} {name:<{name_w}} "
              f"{where:<{where_w}} {DIM}{note}{RESET}")

    n_bad = sum(1 for r in rows if r[0] == BAD)
    n_warn = sum(1 for r in rows if r[0] == WARN)

    if a.fix:
        print()
        write_config(Path(a.out).expanduser(), found, effectorp)

    if advice:
        print()
        print(f"{YELLOW}What to do:{RESET}")
        for i, line in enumerate(dict.fromkeys(advice), 1):
            print(f"  {i}. {line}")

    print()
    if n_bad:
        print(f"{RED}{n_bad} blocking problem(s){RESET}"
              f"{f', {n_warn} warning(s)' if n_warn else ''}.")
        return 1
    print(f"{GREEN}No blocking problems{RESET}"
          f"{f', {n_warn} warning(s)' if n_warn else ''}.")
    print(f"Next:  bash scripts/selftest.sh"
          + (f" -c {a.out}" if a.fix else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
