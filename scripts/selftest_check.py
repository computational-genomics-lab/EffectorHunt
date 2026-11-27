#!/usr/bin/env python3
"""Check a run of the bundled test genome against data/testdata/expected.json.

    python3 scripts/selftest_check.py <outdir>/test_genome

Normally invoked by scripts/selftest.sh, which does the run first.

Each check names the component it exercises, so a failure points at one piece
of the installation instead of at "the pipeline". Hard checks depend only on
getorf, hmmsearch and the shipped models and are asserted exactly. Soft checks
depend on SignalP / TMHMM / EffectorP versions and are reported as warnings.

Exit 0 = every hard check passed. Exit 1 = at least one hard check failed.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
TESTDATA = REPO / "data" / "testdata"

GREEN, RED, YELLOW, DIM, RESET = "\033[32m", "\033[31m", "\033[33m", "\033[2m", "\033[0m"
if not sys.stdout.isatty():
    GREEN = RED = YELLOW = DIM = RESET = ""

results: list[tuple[str, str, str, str]] = []   # (level, status, component, message)


def hard(ok: bool, component: str, message: str) -> bool:
    results.append(("hard", "PASS" if ok else "FAIL", component, message))
    return ok


def soft(ok: bool, component: str, message: str) -> bool:
    results.append(("soft", "PASS" if ok else "WARN", component, message))
    return ok


def read_fasta(path: Path) -> list[tuple[str, str]]:
    name, seq, out = None, [], []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                out.append((name, "".join(seq)))
            name, seq = line[1:].strip(), []
        elif line.strip():
            seq.append(line.strip())
    if name is not None:
        out.append((name, "".join(seq)))
    return out


def read_tsv(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    if not lines:
        return []
    header = lines[0].split("\t")
    return [dict(zip(header, ln.split("\t"))) for ln in lines[1:] if ln.strip()]


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    run = Path(sys.argv[1])
    if not run.is_dir():
        print(f"{RED}!! {run} is not a directory{RESET}\n"
              f"   Pass the per-genome directory, e.g. "
              f"<outdir>/test_genome", file=sys.stderr)
        return 2

    exp = json.loads((TESTDATA / "expected.json").read_text())
    planted = {h.split()[0]: s for h, s in read_fasta(TESTDATA / "test_proteins.faa")}

    # ---------------------------------------------------------------- outputs
    missing = [f for f in exp["required_outputs"] if not (run / f).exists()]
    hard(not missing, "outputs",
         "all 13 expected files written" if not missing
         else f"missing: {', '.join(missing)}")

    # ------------------------------------------------- stage 1: getorf + remap
    orf_faa = run / "all_orfs.faa"
    orfs = read_fasta(orf_faa) if orf_faa.exists() else []
    n_orfs = len(orfs)
    want_orfs = exp["hard"]["n_orfs"]
    if n_orfs == want_orfs:
        hard(True, "getorf", f"{n_orfs} ORFs, exactly as expected")
    else:
        # a different EMBOSS version can shift the junk-ORF count; the planted
        # recovery check below is the one that actually matters.
        hard(n_orfs >= exp["hard"]["n_planted_proteins"], "getorf",
             f"{n_orfs} ORFs (expected {want_orfs} with EMBOSS 6.6 - a different "
             f"EMBOSS version may differ; not fatal)")

    # all_orfs.faa is written AFTER the internal rename, so its identifiers are
    # the EH0000001-style candidate ids used everywhere downstream. Planted
    # proteins are located by exact sequence, which is what makes this check
    # independent of how getorf happens to number its ORFs.
    seq_to_cand: dict[str, str] = {}
    for h, s in orfs:
        seq_to_cand.setdefault(s, h.split()[0])

    recovered, lost = {}, []
    for name, prot in planted.items():
        cid = seq_to_cand.get(prot)
        if cid:
            recovered[name] = cid
        else:
            lost.append(name)
    hard(not lost, "getorf/remap",
         f"all {len(planted)} planted proteins recovered byte-exact"
         if not lost else f"not recovered: {', '.join(lost)}")

    # id_map.tsv is how the original getorf header survives TMHMM's identifier
    # truncation. Check the round-trip, not just that the file exists.
    idmap_path = run / "id_map.tsv"
    idmap = {}
    if idmap_path.exists():
        for r in read_tsv(idmap_path):
            vals = list(r.values())
            if len(vals) >= 2:
                idmap[vals[0]] = vals[1]
    wrong = [f"{n}: id_map says {idmap.get(recovered[n])!r}, "
             f"expected {exp['hard']['per_protein'][n]['getorf_id']!r}"
             for n in recovered
             if idmap.get(recovered[n]) !=
             exp["hard"]["per_protein"][n]["getorf_id"]]
    soft(bool(idmap) and not wrong, "id_map round-trip",
         f"all {len(recovered)} planted proteins map back to their getorf header"
         if idmap and not wrong
         else "; ".join(wrong[:3]) or "id_map.tsv unreadable")

    # ----------------------------------------------------- stage 1: secretome
    sec_faa = run / "secretome.faa"
    secreted = {h.split()[0] for h, _ in read_fasta(sec_faa)} if sec_faa.exists() else set()
    hard(bool(secreted), "signalp/tmhmm",
         f"{len(secreted)} sequences passed the secretion funnel"
         if secreted else "EMPTY secretome - SignalP or TMHMM produced nothing usable")

    planted_secreted = [n for n, cid in recovered.items()
                        if cid in secreted and not
                        exp["hard"]["per_protein"][n]["is_negative_control"]]
    soft(len(planted_secreted) >= exp["soft"]["min_secreted_planted_effectors"],
         "signalp", f"{len(planted_secreted)}/{exp['soft']['n_planted_effectors']} "
                    f"planted effectors have a signal peptide "
                    f"({', '.join(sorted(planted_secreted)) or 'none'})")

    # -------------------------------------------- stage 2: EffectorP and WEKA
    # This is the check that catches the commonest broken installation: a copy
    # of EffectorP.py without its bundled WEKA jar beside it. When that is the
    # problem the run dies in stage 2, so reaching here at all is informative.
    ep_tsv = run / "calls_effectorp.tsv"
    ep_rows = read_tsv(ep_tsv) if ep_tsv.exists() else []
    cov = len(ep_rows) / len(secreted) if secreted else 0.0
    hard(ep_rows and cov >= exp["soft"]["effectorp_min_coverage_of_secretome"],
         "effectorp/weka",
         f"scored {len(ep_rows)}/{len(secreted)} secreted sequences ({cov:.0%})"
         if ep_rows else "NO EffectorP calls - EffectorP did not run "
                         "(usually a missing weka-3-8-4/weka.jar)")

    calls = {r.get("call", "") for r in ep_rows}
    n_eff = sum(1 for r in ep_rows
                if r.get("is_effector") in ("1", "Y", "True", "true"))
    hard(len(calls - {"", "NA"}) >= 2, "effectorp/weka",
         f"returned a mix of calls ({', '.join(sorted(c for c in calls if c))}) - "
         f"the classifier is discriminating, not stubbed"
         if len(calls - {"", "NA"}) >= 2
         else f"every sequence got the same call ({calls or 'none'}) - "
              f"EffectorP ran but is not classifying")
    soft(n_eff >= exp["soft"]["effectorp_min_effector_calls"], "effectorp",
         f"{n_eff} sequences called effectors")

    # ------------------------------------------------ stage 3: HMM + classes
    res_tsv = run / "effectorhunt_results.tsv"
    rows = read_tsv(res_tsv) if res_tsv.exists() else []
    by_id = {r["candidate_id"]: r for r in rows}

    def hmm_classes_of(name: str) -> list[str]:
        row = by_id.get(recovered.get(name, ""))
        if row is None:
            # absent from the master table means no class and no EffectorP call,
            # which for a negative control is the correct outcome
            return []
        raw = row.get("hmm_classes", "")
        return sorted(c for c in raw.split(",") if c and c != "NA")

    bad = []
    for name, spec in exp["hard"]["per_protein"].items():
        got, want = hmm_classes_of(name), spec["hmm_classes"]
        if got != want:
            bad.append(f"{name}: expected [{','.join(want) or '-'}], "
                       f"got [{','.join(got) or '-'}]")
    hard(not bad, "hmmsearch/models",
         "every planted protein got exactly its expected HMM classes"
         if not bad else "; ".join(bad))

    # per-class totals over the whole ORF set, HMM evidence only
    totals: dict[str, int] = {}
    for r in rows:
        for c in (r.get("hmm_classes") or "").split(","):
            if c and c != "NA":
                totals[c] = totals.get(c, 0) + 1
    want_totals = exp["hard"]["hmm_class_totals"]
    mism = [f"{c}: expected {want_totals[c]}, got {totals.get(c, 0)}"
            for c in want_totals if totals.get(c, 0) != want_totals[c]]
    extra = sorted(set(totals) - set(want_totals))
    hard(not mism and not extra, "hmmsearch/models",
         f"HMM class totals exact ({', '.join(f'{c}={want_totals[c]}' for c in sorted(want_totals))})"
         if not mism and not extra
         else "; ".join(mism + ([f"unexpected class(es): {', '.join(extra)}"] if extra else [])))

    # negative controls must stay unclassified by HMM
    ctrl_bad = [n for n, s in exp["hard"]["per_protein"].items()
                if s["is_negative_control"] and hmm_classes_of(n)]
    hard(not ctrl_bad, "specificity",
         "both negative controls picked up no HMM class"
         if not ctrl_bad else f"negative control classified: {', '.join(ctrl_bad)}")

    # ------------------------------------------------------- motif engine
    mot_bad, mot_seen = [], 0
    for name, spec in exp["hard"]["per_protein"].items():
        row = by_id.get(recovered.get(name, ""))
        if row is None or "motif_LFLAK" not in row:
            continue
        mot_seen += 1
        want_lflak = bool(spec["motif_LFLAK_pos"])
        got_lflak = row.get("motif_LFLAK") == "Y"
        if want_lflak != got_lflak:
            mot_bad.append(f"{name}: LFLAK expected {want_lflak}, got {got_lflak}")
    hard(mot_seen > 0 and not mot_bad, "motif engine",
         f"LxLFLAK calls agree with the reference on {mot_seen} sequences"
         if mot_seen and not mot_bad
         else "; ".join(mot_bad) or "no motif columns in the results table")

    # RxLR is anchored to the SignalP cleavage site, so it is SignalP-dependent
    rxlr_motif = [n for n, s in exp["hard"]["per_protein"].items()
                  if s["motif_RxLR_pos"]
                  and by_id.get(recovered.get(n, ""), {}).get("motif_RxLR") == "Y"]
    want_rxlr = [n for n, s in exp["hard"]["per_protein"].items() if s["motif_RxLR_pos"]]
    soft(len(rxlr_motif) >= 1, "motif engine (cleavage-anchored)",
         f"{len(rxlr_motif)}/{len(want_rxlr)} proteins carrying R.LR matched inside "
         f"the cleavage-site window")

    # ----------------------------------------------------------- manifests
    for stage, fn in (("1", "stage1_secretome.json"), ("2", "stage2_effectors.json"),
                      ("3", "stage3_classify.json")):
        p = run / fn
        ok = p.exists()
        if ok:
            try:
                json.loads(p.read_text())
            except Exception:
                ok = False
        hard(ok, f"stage {stage} manifest", fn if ok else f"{fn} missing or unreadable")

    # --------------------------------------------------------------- report
    print()
    width = max(len(c) for _, _, c, _ in results) + 1
    n_fail = n_warn = 0
    for level, status, component, message in results:
        if status == "PASS":
            tag = f"{GREEN}PASS{RESET}"
        elif status == "WARN":
            tag = f"{YELLOW}WARN{RESET}"; n_warn += 1
        else:
            tag = f"{RED}FAIL{RESET}"; n_fail += 1
        print(f"  {tag}  {component:<{width}} {message}")

    print()
    if n_fail:
        print(f"{RED}SELFTEST FAILED{RESET}: {n_fail} hard check(s) failed"
              f"{f', {n_warn} warning(s)' if n_warn else ''}.")
        print(f"{DIM}  Each line above names the component to look at. "
              f"Run `python3 scripts/eh_doctor.py` to check the tools.{RESET}")
        return 1
    print(f"{GREEN}SELFTEST PASSED{RESET}: every stage ran and produced the expected "
          f"result{f' ({n_warn} warning(s), see above)' if n_warn else ''}.")
    print(f"{DIM}  This is a plumbing check on a synthetic 10 kb contig, not a "
          f"benchmark - see data/testdata/README.md.{RESET}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
