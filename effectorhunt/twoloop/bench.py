"""Validation harness. Produces numbers; never supplies them.

recall-sweep : recall of one or more HMM libraries on a truth set at MATCHED bitscore
               thresholds, plus decoy hits at each threshold on the same target.
iter-gain    : from a discover run, cumulative recall and decoy load by recruit_iteration
               (does per-genome iteration add true effectors, and at what cost?).
mcnemar      : paired exact test between two call sets on the same truth set.
leakage      : truth sequences near-identical to a library's training sequences.
"""
import math
from pathlib import Path

from .seqio import read_fasta, write_fasta
from .tools import hmmsearch_best, need, shuffle_fasta, _run


def _ids(path):
    """IDs from a plain one-per-line list OR a FASTA.

    FASTA must be detected explicitly. Taking the first token of every line
    counts each SEQUENCE line as an identifier: a 212-sequence truth FASTA
    read as 727 IDs, and every recall denominator downstream was wrong
    without erroring. Sequence strings never collide with real accessions,
    so the intersections stayed correct and only n_truth was visibly absurd
    - which is exactly the kind of bug that ships.
    """
    lines = [l for l in open(path) if l.strip() and not l.startswith("#")]
    if any(l.startswith(">") for l in lines):
        return {l[1:].split()[0] for l in lines if l.startswith(">")}
    return {l.split()[0] for l in lines}


def recall_sweep(libs: dict, target_faa, truth_ids, thresholds, workdir, threads=8, decoy_seed=303):
    wd = Path(workdir); wd.mkdir(parents=True, exist_ok=True)
    truth = _ids(truth_ids)
    seqs = read_fasta(target_faa)
    # A recall denominator of zero used to surface as a ZeroDivisionError deep
    # in the threshold loop, long after the searches had run. The usual cause is
    # an upstream step that produced an empty ID list (a failed grep, a missing
    # drop-list), so say that plainly and stop before doing any work.
    if not truth:
        raise ValueError(
            f"no sequence IDs were read from {truth_ids}.\n"
            f"  The file is empty or unreadable, so recall has no denominator.\n"
            f"  Check the step that produced it - an empty truth list is almost\n"
            f"  always a failed filter upstream, not an intentional empty set.")
    missing = truth - set(seqs)
    if len(missing) == len(truth):
        raise ValueError(
            f"none of the {len(truth)} IDs in {truth_ids} appear in {target_faa}.\n"
            f"  The two files disagree about identifiers - compare\n"
            f"  `head -1 {truth_ids}` against `grep -m1 '^>' {target_faa}`.")
    dec = wd / "sweep_decoy.faa"
    shuffle_fasta(target_faa, dec, seed=decoy_seed)
    rows, scores = [], {}
    for name, lib in libs.items():
        real = hmmsearch_best(Path(lib), Path(target_faa), wd / f"{name}.tbl", threads, evalue=10,
                              Z=len(seqs))
        dcy = hmmsearch_best(Path(lib), dec, wd / f"{name}.decoy.tbl", threads, evalue=10,
                             Z=len(seqs))
        scores[name] = (real, dcy)
    for T in thresholds:
        r = dict(T=T)
        for name, (real, dcy) in scores.items():
            tp = sum(1 for t in truth if t in real and real[t][0] >= T)
            called = sum(1 for v in real.values() if v[0] >= T)
            r[f"{name}_recall"] = round(tp / len(truth), 3)
            r[f"{name}_tp"] = tp
            r[f"{name}_called"] = called
            r[f"{name}_decoy_hits"] = sum(1 for v in dcy.values() if v[0] >= T)
        rows.append(r)
    return rows, dict(n_truth=len(truth), truth_not_in_target=sorted(missing))


def iter_gain(results_tsv, truth_ids, cls, summary_json=None):
    import json
    truth = _ids(truth_ids)
    rows = [l.rstrip("\n").split("\t") for l in open(results_tsv)]
    hdr, rows = rows[0], rows[1:]
    ix = {h: i for i, h in enumerate(hdr)}
    rows = [r for r in rows if r[ix["class"]] == cls]
    maxit = max((int(r[ix["recruit_iteration"]]) for r in rows), default=0)
    dec = {}
    if summary_json:
        its = json.load(open(summary_json))["classes"][cls]["iterations"]
        dec = {x["iteration"]: x["decoy_hits"] for x in its}
    out = []
    for n in range(1, maxit + 1):
        called = {r[ix["seq_id"]] for r in rows if int(r[ix["recruit_iteration"]]) <= n}
        tp = len(called & truth)
        out.append(dict(iteration=n, called=len(called), tp=tp,
                        recall=round(tp / len(truth), 3) if truth else None,
                        non_truth_calls=len(called - truth), decoy_hits=dec.get(n, "NA")))
    return out


def _called(path, threshold=None):
    """IDs in an hmmsearch --tblout. With `threshold`, only those whose
    full-sequence bitscore (field 6) reaches it.

    WITHOUT a threshold this is every hit the search reported, i.e. the sweep's
    permissive E-value - which is almost never the operating point a library is
    shipped at. Comparing two libraries there answers 'does B report more truth
    sequences at all', not 'is B better where it is used'. Always pass the
    threshold you intend to ship."""
    out = set()
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if threshold is None:
            out.add(f[0])
            continue
        if len(f) < 6:
            continue
        try:
            if float(f[5]) >= threshold:
                out.add(f[0])
        except ValueError:
            continue
    return out


def mcnemar(calls_a, calls_b, truth_ids, threshold=None):
    truth = _ids(truth_ids)
    a = _called(calls_a, threshold) & truth
    b = _called(calls_b, threshold) & truth
    only_a, only_b = len(a - b), len(b - a)
    n, k = only_a + only_b, min(only_a, only_b)
    p = min(1.0, 2 * sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n) if n else 1.0
    out = dict(n_truth=len(truth), threshold=threshold, a_tp=len(a), b_tp=len(b),
               only_a=only_a, only_b=only_b, p_exact_two_sided=float(f"{p:.3g}"))
    # The exact test has a floor: with n discordant pairs all favouring one
    # side, the smallest attainable two-sided p is 2/2**n. Below 6 discordant
    # pairs that floor is above 0.05, so a perfectly one-sided result CANNOT
    # reach conventional significance however clean it is. Say so, rather than
    # letting a reader mistake a sample-size limit for weak evidence.
    if n:
        floor = min(1.0, 2 / 2 ** n)
        out["min_attainable_p"] = float(f"{floor:.3g}")
        if floor > 0.05:
            out["note"] = (f"{n} discordant pair(s): p cannot fall below "
                           f"{floor:.4f}, so significance at 0.05 is unreachable "
                           f"at this sample size regardless of direction. "
                           f"{'Strictly dominant' if 0 in (only_a, only_b) else 'Mixed'}.")
        elif 0 in (only_a, only_b):
            out["note"] = f"strictly dominant: one side gains {n}, loses 0."
    if threshold is None:
        out["warning"] = ("no threshold given, so this compares EVERY reported hit "
                          "at the search's permissive E-value, not the operating "
                          "point. Pass --threshold.")
    return out


def leakage(truth_faa, train_faa, workdir, evalue=1e-10, min_pid_proxy=None, threads=8):
    """phmmer each truth sequence against the training set; report those with a hit
    at E <= evalue to a DIFFERENT id. Remove these before quoting held-out recall."""
    need("phmmer")
    wd = Path(workdir); wd.mkdir(parents=True, exist_ok=True)
    tbl = wd / "leak.tbl"
    _run(["phmmer", "--cpu", str(threads), "--noali", "-o", "/dev/null", "-E", str(evalue),
          "--tblout", str(tbl), str(truth_faa), str(train_faa)])
    leaked = {}
    for l in open(tbl):
        if l.startswith("#") or not l.strip():
            continue
        f = l.split()
        tgt, q, ev = f[0], f[2], float(f[4])
        if tgt != q and (q not in leaked or ev < leaked[q][1]):
            leaked[q] = (tgt, ev)

    # Persist the resolved pairing. leak.tbl is a raw phmmer --tblout: field 1
    # is the TARGET (a TRAINING sequence) and field 3 the QUERY (the truth
    # sequence). Reading column 1 as "the leaked truth id" is the obvious
    # mistake, it is silent, and it produces a clean-looking but wrong
    # contaminated-set. Write the pairs and a bare id list so nothing
    # downstream has to know phmmer's column order.
    with open(wd / "leak_pairs.tsv", "w") as fh:
        fh.write("truth_id\ttrain_id\tevalue\n")
        for q, (tgt, ev) in sorted(leaked.items()):
            fh.write(f"{q}\t{tgt}\t{ev:.2e}\n")
    with open(wd / "leaked_ids.txt", "w") as fh:
        fh.write("\n".join(sorted(leaked)) + ("\n" if leaked else ""))
    return leaked
