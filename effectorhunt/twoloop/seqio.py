from pathlib import Path
from typing import Dict, Iterable, Tuple


def read_fasta(path) -> Dict[str, str]:
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def write_fasta(path, records: Iterable[Tuple[str, str]], width: int = 60) -> int:
    n = 0
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")
            n += 1
    return n


def looks_nucleotide(path, sample: int = 20000) -> bool:
    """True if the first `sample` residues are >=90% ACGTN (genome assembly)."""
    seqs = read_fasta(path)
    s = "".join(list(seqs.values()))[:sample].upper().replace("*", "")
    if not s:
        return False
    return sum(s.count(c) for c in "ACGTN") / len(s) >= 0.90
