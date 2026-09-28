"""Thin, testable wrappers around external tools."""
import hashlib
import random
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

from .seqio import read_fasta, write_fasta


def _configured(name):
    """Path for `name` from the config search, or None.

    The aligner was the last tool invoked purely by bare name, so a library
    built here and a library built elsewhere could use different MAFFT
    versions with nothing recording it.
    """
    try:
        from ..config import Config
        return getattr(Config.load().tools, name, None)
    except Exception:
        return None



def need(binary: str) -> str:
    p = shutil.which(binary)
    if not p:
        raise RuntimeError(f"required tool not on PATH: {binary}")
    return p


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _run(cmd: List[str]):
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"command failed ({r.returncode}): {' '.join(cmd)}\n{r.stderr[-2000:]}")
    return r


# ---------------------------------------------------------------- CD-HIT
def _cdhit_word(c: float) -> int:
    return 5 if c >= 0.7 else 4 if c >= 0.6 else 3 if c >= 0.5 else 2


def cdhit_clusters(faa: Path, out_prefix: Path, c: float, threads: int) -> List[List[str]]:
    need("cd-hit")
    _run(["cd-hit", "-i", str(faa), "-o", str(out_prefix), "-c", str(c),
          "-n", str(_cdhit_word(c)), "-T", str(threads), "-M", "0", "-d", "0"])
    clusters, cur = [], None
    for line in open(str(out_prefix) + ".clstr"):
        if line.startswith(">Cluster"):
            cur = []
            clusters.append(cur)
        else:
            cur.append(line.split(">", 1)[1].split("...", 1)[0])
    return clusters


# ---------------------------------------------------------------- align + hmmbuild
def _align(fa: Path, afa: Path, aligner: str):
    if aligner == "mafft":
        exe = _configured("mafft") or "mafft"
        need(exe if "/" not in exe else "mafft")
        r = _run([exe, "--auto", "--anysymbol", "--quiet", str(fa)])
        afa.write_text(r.stdout)
    elif aligner == "clustalw":
        exe = _configured("clustalw") or "clustalw"
        need(exe if "/" not in exe else "clustalw")
        _run([exe, f"-INFILE={fa}", "-OUTPUT=FASTA", f"-OUTFILE={afa}", "-QUIET"])
    else:
        raise ValueError(f"unknown aligner {aligner}")


def build_profiles(clusters: Dict[str, List[Tuple[str, str]]], workdir: Path,
                   aligner: str, threads: int) -> Path:
    """clusters: name -> [(id, seq)]. Returns concatenated .hmm library path."""
    need("hmmbuild")
    workdir.mkdir(parents=True, exist_ok=True)

    def one(item):
        name, recs = item
        fa, afa, hmm = workdir / f"{name}.fa", workdir / f"{name}.afa", workdir / f"{name}.hmm"
        write_fasta(fa, recs)
        _align(fa, afa, aligner)
        _run(["hmmbuild", "--amino", "--informat", "afa", "-n", name, "--cpu", "1",
              str(hmm), str(afa)])
        return hmm

    with ThreadPoolExecutor(max_workers=max(1, threads)) as ex:
        hmms = sorted(ex.map(one, clusters.items()))
    lib = workdir / "profiles.hmm"
    with open(lib, "w") as out:
        for h in hmms:
            out.write(h.read_text())
    return lib


def concat_hmms(paths: List[Path], out: Path) -> Path:
    with open(out, "w") as fh:
        for p in paths:
            if p and Path(p).exists() and Path(p).stat().st_size:
                fh.write(Path(p).read_text())
    return out


def count_profiles(hmm: Path) -> int:
    return sum(1 for l in open(hmm) if l.startswith("NAME "))


# ---------------------------------------------------------------- hmmsearch
def hmmsearch_best(hmmlib: Path, faa: Path, tbl: Path, threads: int,
                   evalue: float = None, bitscore: float = None, Z: int = None,
                   extra: List[str] = None) -> Dict[str, Tuple[float, float, str]]:
    """Best (bitscore, full-seq E-value, profile) per target sequence."""
    need("hmmsearch")
    cmd = ["hmmsearch", "--cpu", str(threads), "--noali", "-o", "/dev/null", "--tblout", str(tbl)]
    if bitscore is not None:
        cmd += ["-T", str(bitscore), "--incT", str(bitscore)]
    elif evalue is not None:
        cmd += ["-E", str(evalue), "--incE", str(evalue)]
    if Z:
        cmd += ["-Z", str(Z)]
    cmd += extra or []
    _run(cmd + [str(hmmlib), str(faa)])
    best = {}
    for line in open(tbl):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        tid, prof, ev, sc = f[0], f[2], float(f[4]), float(f[5])
        if tid not in best or sc > best[tid][0]:
            best[tid] = (sc, ev, prof)
    return best


# ---------------------------------------------------------------- decoys
def shuffle_fasta(src: Path, dst: Path, seed: int, prefix: str = "DECOY|") -> int:
    """Per-sequence residue shuffle (preserves length + composition). Uses
    esl-shuffle when present (bit-compatible with the July calibration),
    otherwise a seeded Python shuffle."""
    esl = shutil.which("esl-shuffle")
    seqs = read_fasta(src)
    if esl:
        tmp = Path(str(dst) + ".raw")
        _run([esl, "--seed", str(seed), "-o", str(tmp), str(src)])
        shuffled = read_fasta(tmp)
        tmp.unlink()
        recs = [(prefix + k, v) for k, v in shuffled.items()]
    else:
        rng = random.Random(seed)
        recs = []
        for k, v in seqs.items():
            s = list(v)
            rng.shuffle(s)
            recs.append((prefix + k, "".join(s)))
    return write_fasta(dst, recs)


def calibrate_threshold(hmmlib: Path, faa: Path, workdir: Path, threads: int,
                        n_shuffles: int = 5, max_expected_fp: int = 0,
                        report_evalue: float = 1000.0) -> float:
    """Median over seeded shuffles of the bitscore admitting <= max_expected_fp decoys
    (July library.calibrate_threshold method). FIX vs July: July searched decoys at
    -E 10 and returned 0.0 when too few decoys were reported, which silently turns
    thresholding OFF on small targets. Here decoys are reported down to E=1000 so a
    score list always exists; if it still does not, we raise instead of returning 0."""
    import statistics
    workdir.mkdir(parents=True, exist_ok=True)
    ts = []
    for i in range(n_shuffles):
        shuf = workdir / f"calib_shuf{i}.faa"
        shuffle_fasta(faa, shuf, seed=i + 1)
        best = hmmsearch_best(hmmlib, shuf, workdir / f"calib{i}.tbl", threads,
                              evalue=report_evalue)
        if len(best) <= max_expected_fp:   # acceleration filters hid the decoys: retry unfiltered
            best = hmmsearch_best(hmmlib, shuf, workdir / f"calib{i}.tbl", threads,
                                  evalue=report_evalue, extra=["--max"])
        scores = sorted((v[0] for v in best.values()), reverse=True)
        if len(scores) <= max_expected_fp:
            raise RuntimeError("decoy calibration produced too few decoy scores; "
                               "set an explicit bitscore for this class")
        ts.append(scores[max_expected_fp] + 0.1)
        shuf.unlink()
    return round(statistics.median(ts), 2)


# ---------------------------------------------------------------- getorf
def getorf(fna: Path, out: Path, minsize_nt: int = 210) -> Path:
    """-find 1: START..STOP translations. No -maxsize (the legacy -maxsize 1500
    silently dropped ORFs > 500 aa)."""
    need("getorf")
    _run(["getorf", "-sequence", str(fna), "-outseq", str(out), "-find", "1",
          "-minsize", str(minsize_nt), "-maxsize", "10000000", "-auto"])
    # strip stop '*' and keep IDs unique/first-token
    seqs = read_fasta(out)
    write_fasta(out, ((k, v.rstrip("*")) for k, v in seqs.items()))
    return out
