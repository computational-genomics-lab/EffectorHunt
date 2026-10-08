#!/usr/bin/env python3
"""Make the paper's verification scripts run from a fresh clone.

    python3 scripts/patch_repo_paths.py          # dry run (also checks the FASTA identity)
    python3 scripts/patch_repo_paths.py --go     # write (originals: *.pre_paths)

Several scripts read inputs from outside the repository:
  ~/eh_runs/bench_rxlr/truth.faa           -> data/benchmark/positives212.faa (new; the 212 positives,
                                              verified identical to their copies in benchmark212.faa
                                              and to pos212.ids)
  ~/eh_archive_superseded/wy_v1/WY_domain_trained_with_Hpa_Pv.hmm
                                           -> data/superseded/WY_domain_pre_retrain.hmm (copied in;
                                              needed by the old-model harness checks, never shipped)
  ~/eh_final/...                           -> $EH_FINAL (default ~/eh_final; the genome runs,
                                              archived on Zenodo, too large for git)

Step 1 refuses to continue unless every truth.faa sequence is identical to its
copy in the 4,332-sequence benchmark212.faa and its ids equal pos212.ids.
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
HOME = Path.home()
OLD_TRUTH = HOME / "eh_runs/bench_rxlr/truth.faa"
NEW_TRUTH = REPO / "data/benchmark/positives212.faa"
BENCH = REPO / "data/benchmark/benchmark212.faa"
POS_IDS = REPO / "data/benchmark/pos212.ids"
OLD_HMM = HOME / "eh_archive_superseded/wy_v1/WY_domain_trained_with_Hpa_Pv.hmm"
NEW_HMM = REPO / "data/superseded/WY_domain_pre_retrain.hmm"

S = REPO / "scripts"
EDITS = {
    S / "dbsize_rescale.py": [
        ('TRUTH = HOME / "eh_runs/bench_rxlr/truth.faa"', 'TRUTH = REPO / "data/benchmark/positives212.faa"'),
        ('OLD_WY = HOME / "eh_archive_superseded/wy_v1/WY_domain_trained_with_Hpa_Pv.hmm"',
         'OLD_WY = REPO / "data/superseded/WY_domain_pre_retrain.hmm"'),
        ('glob.glob(str(HOME / "eh_final/bench212_out/*/calls_signalp.tsv"))',
         'glob.glob(str(Path(os.environ.get("EH_FINAL", HOME / "eh_final")) / "bench212_out/*/calls_signalp.tsv"))'),
    ],
    S / "recompute_after_wy.py": [
        ('FINAL = HOME / "eh_final"', 'FINAL = Path(__import__("os").environ.get("EH_FINAL", HOME / "eh_final"))'),
        ('OLD_WY = HOME / "eh_archive_superseded/wy_v1/WY_domain_trained_with_Hpa_Pv.hmm"',
         'OLD_WY = REPO / "data/superseded/WY_domain_pre_retrain.hmm"'),
        ('truth = HOME / "eh_runs/bench_rxlr/truth.faa"', 'truth = REPO / "data/benchmark/positives212.faa"'),
    ],
    S / "crn_architecture.py": [
        ('DEF_ORFS = Path.home() / "eh_final/eh_psorp6/GCA_026184515.1_PsorP6_UCD_v1_genomic/all_orfs.faa"',
         'DEF_ORFS = (Path(__import__("os").environ.get("EH_FINAL", Path.home() / "eh_final"))\n'
         '            / "eh_psorp6/GCA_026184515.1_PsorP6_UCD_v1_genomic/all_orfs.faa")'),
    ],
    S / "retrain_wy_clean.sh": [
        ('TRUTH="${TRUTH:-$HOME/eh_runs/bench_rxlr/truth.faa}"', 'TRUTH="${TRUTH:-data/benchmark/positives212.faa}"'),
        ('CUR_HMM="${CUR_HMM:-models/WY_domain.hmm}"',
         'CUR_HMM="${CUR_HMM:-data/superseded/WY_domain_pre_retrain.hmm}"   # harness: the model before the retrain'),
    ],
}
README_SUP = """# Superseded models (not shipped, not registered)

`WY_domain_pre_retrain.hmm` is the WY model used before 2026-09-28. Its training
set contained *H. arabidopsidis* and *P. viticola* sequences - the two benchmark
species - so it was replaced by `models/WY_domain.hmm` (928 sequences, 11 species,
both benchmark species excluded; see `scripts/retrain_wy_clean.sh`).

It is kept only so that the harness checks in `scripts/dbsize_rescale.py`,
`scripts/recompute_after_wy.py` and `scripts/retrain_wy_clean.sh` can reproduce
the numbers reported before the retrain (Table 2: 159/212) before trusting the
new ones (155/212). Do not use it for prediction.
"""
DL_ADD = """
## External inputs used by the verification scripts (added 2026-10-01)

| input | where | used by |
|---|---|---|
| 212 benchmark positives | `data/benchmark/positives212.faa` (git; subset of `benchmark212.faa`) | `dbsize_rescale.py`, `recompute_after_wy.py`, `retrain_wy_clean.sh` |
| pre-retrain WY model | `data/superseded/WY_domain_pre_retrain.hmm` (git; never shipped) | old-model harness checks |
| genome runs (`eh_*` per-genome output) | `$EH_FINAL`, default `~/eh_final`; archived on Zenodo | `crn_architecture.py`, `recompute_after_wy.py`, `rerun_stage3.py` |

`recompute_after_wy.py` and `rerun_stage3.py` are one-off migration scripts for
the 2026-09-28 WY retrain; their stage-3 backup lives in
`~/eh_archive_superseded/` on the server and is not public.
"""


def fasta(p: Path) -> dict[str, str]:
    d, k = {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:].split()[0]
            d[k] = []
        elif k:
            d[k].append(line.upper())
    return {k: "".join(v) for k, v in d.items()}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--go", action="store_true")
    a = ap.parse_args()
    bad = 0

    # 1. the 212 positives: truth.faa, checked against benchmark212.faa and pos212.ids
    bench = fasta(BENCH)
    pos_ids = {l.split()[0] for l in open(POS_IDS) if l.strip() and not l.startswith("#")}
    src = NEW_TRUTH if NEW_TRUTH.exists() else OLD_TRUTH
    if not src.exists():
        print(f"!! neither {NEW_TRUTH} nor {OLD_TRUTH} exists"); return 1
    new = fasta(src)
    pv = sum(1 for k in new if k.startswith("PvRXLR"))
    sub_ok = all(bench.get(k) == v for k, v in new.items())
    print(f"{src.name}: {len(new)} sequences ({len(new) - pv} H. arabidopsidis, {pv} P. viticola); "
          f"identical to their copies in benchmark212.faa ({len(bench)} seqs): {sub_ok}; ids == pos212.ids: {set(new) == pos_ids}")
    if (len(new), pv) != (212, 83) or not sub_ok or set(new) != pos_ids:
        bad += 1; print("!! the positives file does not match the benchmark")
    # 2. old model
    if not NEW_HMM.exists() and not OLD_HMM.exists():
        bad += 1; print(f"!! neither {OLD_HMM} nor {NEW_HMM} exists")
    else:
        print(f"pre-retrain WY model: {'already in repo' if NEW_HMM.exists() else 'will copy from archive'}")

    # 3. edits
    texts = {p: p.read_text() for p in EDITS}
    for p, edits in EDITS.items():
        for old_s, new_s in edits:
            c = texts[p].count(old_s)
            if c != 1:
                bad += 1; print(f"  !! {p.name}: '{old_s[:60]}' matched {c}x"); continue
            texts[p] = texts[p].replace(old_s, new_s)
            print(f"  ok {p.name}: {old_s.split('=')[0].strip()[:40]}")
    print(f"\n{'OK' if not bad else str(bad) + ' problem(s)'}")
    if bad:
        print("!! nothing written - paste this output"); return 1
    if not a.go:
        print("DRY RUN - re-run with --go to write"); return 0

    if not NEW_TRUTH.exists():
        shutil.copy2(OLD_TRUTH, NEW_TRUTH)
    NEW_HMM.parent.mkdir(parents=True, exist_ok=True)
    if not NEW_HMM.exists():
        shutil.copy2(OLD_HMM, NEW_HMM)
    (NEW_HMM.parent / "README.md").write_text(README_SUP)
    for p, t in texts.items():
        shutil.copy2(p, p.with_name(p.name + ".pre_paths"))
        p.write_text(t)
    dl = REPO / "DATA_LOCATIONS.md"
    if dl.exists() and "External inputs used by the verification scripts" not in dl.read_text():
        dl.write_text(dl.read_text().rstrip() + "\n" + DL_ADD)
    print("wrote: data/benchmark/positives212.faa, data/superseded/, 4 scripts, DATA_LOCATIONS.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
