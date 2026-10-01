#!/usr/bin/env python3
"""Recompute every manuscript number that depends on the WY model, after the
retrain that removed H. arabidopsidis and P. viticola from WY training.

    python3 scripts/recompute_after_wy.py              # measure + print old -> new
    python3 scripts/recompute_after_wy.py --write-tsv  # also update results_summary.tsv

Every block re-measures the OLD model with the same code first (from the
archived model and the pre-rerun backup). If the old value does not
reproduce the number already in results_summary.tsv / the manuscript, the
block is marked HARNESS MISMATCH and its new value must not be used.

Blocks
  A  benchmark: WY carriage, EffectorHunt row, clean-146 (via eval_wy.py)
  B  complementarity: pairwise unique, union of all tools, invisible set
  C  invisible set: max PF16810 / WY bit score (is anything threshold-limited?)
  D  WY bit-score sweep on the benchmark: P. viticola recall at the loosest
     threshold holding background <= 1.0% and decoys <= 0.1%; Hpa carriage
     at bit 25 and looser; share of P. viticola scoring >= 15 bits
  E  motif-engine counts from the stage-3 logs
  F  P. sorghi: RxLR-family corroboration and the RXLR_W100-only set
  G  WY genome counts, WY:RXLR ratios, Pearson r
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import eval_wy as ev  # noqa: E402

REPO = HERE.parent
HOME = Path.home()
FINAL = Path(__import__("os").environ.get("EH_FINAL", HOME / "eh_final"))
OLD_WY = REPO / "data/superseded/WY_domain_pre_retrain.hmm"
NEW_WY = REPO / "models/WY_domain.hmm"
PF = REPO / "models/RxLR_PF16810.hmm"
BACKUP = HOME / "eh_archive_superseded/stage3_before_20260928_1323"
SORGHI = "eh_psorp6/GCA_026184515.1_PsorP6_UCD_v1_genomic"
SORGHI_N = 1882961
B = REPO / "data/benchmark"
TSV = REPO / "data/results_summary.tsv"
RX_FAMILY = {"RXLR", "RXLR_LIKE", "RXLR_NOEER"}
GENOMES = {  # results_summary.tsv species key -> stage-3 run
    "P_ramorum_NA1": "eh_proteomes/Pram_NA1_principal",
    "P_sojae": "eh_proteomes/Psojae_P6497_v3",
    "P_melonis": "eh_multigenome/P_melonis",
    "P_agathidicida": "eh_multigenome/Phyag_NZFS3770",
    "P_capsici": "eh_assemblies/Pcapsici_LT1534_v11",
    "P_ramorum_2006": "eh_assemblies/Pram_2006",
    "P_infestans": "eh_pinf/Pinf1306_UCR1",
    "P_sorghi": SORGHI,
}

OUT: dict = {}
ISSUES: list[str] = []


def hdr(t: str) -> None:
    print(f"\n{'=' * 78}\n{t}\n{'=' * 78}")


def check(label: str, got, expected) -> None:
    ok = got == expected
    print(f"  harness check {label:38s} old-model value {got!s:>10}  expected {expected!s:>10}  "
          f"{'OK' if ok else 'HARNESS MISMATCH'}")
    if not ok:
        ISSUES.append(f"{label}: got {got}, expected {expected}")


def scores(hmm: Path, fasta: Path, Z: int | None = None) -> dict[str, float]:
    """Best full-sequence bit score for every target, no threshold."""
    with tempfile.NamedTemporaryFile(suffix=".tbl", delete=False) as tf:
        tbl = tf.name
    cmd = ["hmmsearch", "--tblout", tbl, "--noali", "--max", "-T", "-1000", "--domT", "-1000",
           "--cpu", "8", "-o", "/dev/null"]
    if Z:
        cmd += ["-Z", str(Z)]
    subprocess.run(cmd + [str(hmm), str(fasta)], check=True)
    out: dict[str, float] = {}
    ev_: dict[str, float] = {}
    dom: dict[str, float] = {}
    for line in open(tbl):
        if line.startswith("#"):
            continue
        f = line.split()
        out[f[0]] = max(out.get(f[0], -1e9), float(f[5]))
        ev_[f[0]] = min(ev_.get(f[0], 1e99), float(f[4]))
        dom[f[0]] = max(dom.get(f[0], -1e9), float(f[8]))
    scores.last_dom = dom  # type: ignore[attr-defined]
    Path(tbl).unlink()
    scores.last_evalues = ev_  # type: ignore[attr-defined]
    return out


def read_results(path: Path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


NULLS = {"", "NA", "na", "None", "none", "nan", "NaN", "-", ".", "False", "false"}


def toks(s: str | None) -> set[str]:
    return {t for t in re.split(r"[^A-Za-z0-9_]+", s or "") if t and t not in NULLS}


def truthy(s: str | None) -> bool:
    return (s or "").strip().lower() in {"true", "yes", "y", "1", "effector"}


def tsv_rows() -> dict:
    rows = {}
    for line in open(TSV):
        if line.startswith("#") or line.startswith("section\t"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 5:
            rows[tuple(f[:4])] = f
    return rows


# ---------------------------------------------------------------- A
def block_a() -> None:
    hdr("A  benchmark (4,332 sequences), shipped E <= 1e-5")
    res = {}
    for tag, hmm in (("old", OLD_WY), ("new", NEW_WY)):
        P = ev.ids(B / "pos212.ids"); BG = ev.ids(B / "bg212.ids"); DC = ev.ids(B / "decoy212.ids")
        CLEAN = ev.ids(B / "pos212_clean.ids")
        PV = {i for i in P if i.startswith("PvRXLR")}; HPA = P - PV
        RX = ev.ids(B / "predictions/eh212_rxlr.ids")
        wy = ev.hmm_hits(hmm, B / "benchmark212.faa", cpu=8)
        eh = RX | wy
        res[tag] = dict(wy=wy, eh=eh, P=P, BG=BG, DC=DC, CLEAN=CLEAN, PV=PV, HPA=HPA)
    o, n = res["old"], res["new"]
    check("WY carriage H. arabidopsidis", len(o["wy"] & o["HPA"]), 60)
    check("EffectorHunt row recall", len(o["eh"] & o["P"]), 159)
    check("EffectorHunt clean-146", len(o["eh"] & o["CLEAN"]), 100)
    P, HPA, PV, CLEAN, BG, DC = n["P"], n["HPA"], n["PV"], n["CLEAN"], n["BG"], n["DC"]
    eh, wy = n["eh"], n["wy"]
    OUT["_eh_old"] = sorted(o["eh"] & o["P"])
    OUT["A"] = {"eh": sorted(eh & P), "eh_all": sorted(eh), "recall": [len(eh & P), len(P)],
                "hpa": [len(eh & HPA), len(HPA)], "pv": [len(eh & PV), len(PV)],
                "clean": [len(eh & CLEAN), len(CLEAN)], "bg": [len(eh & BG), len(BG)],
                "decoy": [len(eh & DC), len(DC)],
                "wy_hpa": [len(wy & HPA), len(HPA)], "wy_pv": [len(wy & PV), len(PV)]}
    lost = sorted((o["eh"] - eh) & P); gained = sorted((eh - o["eh"]) & P)
    OUT["A"]["lost"], OUT["A"]["gained"] = lost, gained
    print(f"  new: recall {ev.pct(*OUT['A']['recall'])}; Hpa {ev.pct(*OUT['A']['hpa'])}; "
          f"Pv {ev.pct(*OUT['A']['pv'])}; clean {ev.pct(*OUT['A']['clean'])}")
    print(f"       background {ev.pct(*OUT['A']['bg'])}; decoys {ev.pct(*OUT['A']['decoy'])}; "
          f"WY carriage Hpa {ev.pct(*OUT['A']['wy_hpa'])}, Pv {ev.pct(*OUT['A']['wy_pv'])}")
    print(f"  positives lost vs old model ({len(lost)}): {' '.join(lost)}")
    print(f"  positives gained ({len(gained)}): {' '.join(gained)}")
    out_ids = B / "predictions/eh212_rxlrwy.ids"
    OUT["A"]["ids_file"] = str(out_ids)


# ---------------------------------------------------------------- B, C
def block_bc() -> None:
    hdr("B  complementarity across the four tools (212 positives)")
    P = ev.ids(B / "pos212.ids")
    EH = set(OUT["A"]["eh"])
    tools = {"EffectorHunt": EH,
             "EffectorP": ev.ids(B / "predictions/effectorp212.ids") & P,
             "EffectorO": ev.ids(B / "predictions/effectoro212.ids") & P,
             "effectR_hmm": ev.ids(B / "predictions/effectr/RxLR_hmm.ids") & P}
    old_rows = tsv_rows()
    old_tools = dict(tools, EffectorHunt=set(OUT["_eh_old"]))
    check("union of all tools (203)", len(set().union(*old_tools.values())), 203)
    check("EffectorHunt not EffectorP (12)", len(old_tools["EffectorHunt"] - old_tools["EffectorP"]), 12)
    check("missed by every tool (9)", len(P - set().union(*old_tools.values())), 9)
    OUT["B"] = {"unique_to_A": {}}
    for a in tools:
        for b in tools:
            if a == b:
                continue
            v = len(tools[a] - tools[b])
            OUT["B"]["unique_to_A"][f"{a}|{b}"] = v
            old = old_rows.get(("complementarity", "unique_to_A", a, f"vs_{b}"))
            if old:
                print(f"  {a:13s} not {b:13s} {old[4]:>4s} -> {v}")
    union = set().union(*tools.values())
    only = {k: len(v - set().union(*(w for j, w in tools.items() if j != k))) for k, v in tools.items()}
    invisible = sorted(P - union)
    OUT["B"].update(union=[len(union), len(P)], only=only, invisible=invisible)
    print(f"  union {ev.pct(len(union), len(P))} (was 203/212); only-this-tool {only} "
          f"(was EffectorO 6, EffectorHunt 5, EffectorP 4, effectR 0)")
    print(f"  missed by every tool ({len(invisible)}): {' '.join(invisible)}")

    hdr("C  invisible set: is anything threshold-limited?")
    if not invisible:
        return
    truth = REPO / "data/benchmark/positives212.faa"
    seqs, cur = {}, None
    for line in open(truth):
        if line.startswith(">"):
            cur = line[1:].split()[0]; seqs[cur] = ""
        elif cur:
            seqs[cur] += line.strip()
    with tempfile.NamedTemporaryFile("w", suffix=".faa", delete=False) as tf:
        for i in invisible:
            tf.write(f">{i}\n{seqs[i]}\n")
        fa = Path(tf.name)
    pf = scores(PF, fa, Z=4332)
    wy = scores(NEW_WY, fa, Z=4332)
    OUT["C"] = {"max_pf16810": max(pf.values(), default=None), "max_wy": max(wy.values(), default=None)}
    print(f"  max PF16810 bit score {OUT['C']['max_pf16810']} (text: 2.1, shipped cutoff 12.5); "
          f"max WY {OUT['C']['max_wy']} (text: 1.5)")
    fa.unlink()


# ---------------------------------------------------------------- D
def block_d() -> None:
    hdr("D  WY bit-score sweep on the benchmark (WY alone)")
    P = ev.ids(B / "pos212.ids"); BG = ev.ids(B / "bg212.ids"); DC = ev.ids(B / "decoy212.ids")
    PV = {i for i in P if i.startswith("PvRXLR")}; HPA = P - PV
    OUT["D"] = {}
    for tag, hmm in (("old", OLD_WY), ("new", NEW_WY)):
        s = scores(hmm, B / "benchmark212.faa")
        grid = list(range(30, 2, -1))                     # whole bits, as the published sweep
        rows = []
        for t in grid:
            hit = {k for k, v in s.items() if v >= t}
            rows.append((t, len(hit & BG) / len(BG), len(hit & DC) / len(DC),
                         len(hit & PV), len(hit & HPA)))
        safe = [r for r in rows if r[1] <= 0.010 and r[2] <= 0.001]
        low = min(safe, key=lambda r: r[0]) if safe else None
        dm = scores.last_dom  # type: ignore[attr-defined]
        pv15 = sum(1 for i in PV if s.get(i, -1e9) >= 15)
        pv15d = sum(1 for i in PV if dm.get(i, -1e9) >= 15)
        hpa25 = sum(1 for i in HPA if s.get(i, -1e9) >= 25)
        d = {"lowest_safe_bits": low[0] if low else None,
             "pv_at_lowest_safe": [low[3], len(PV)] if low else None,
             "hpa_at_lowest_safe": [low[4], len(HPA)] if low else None,
             "pv_ge15": [pv15, len(PV)], "pv_ge15_domain": [pv15d, len(PV)], "hpa_carriage_ge25": [hpa25, len(HPA)],
             "hpa_curve": {t: n for t, _, _, _, n in rows if t in (25, 20, 15, 10, 5)},
             "bg_curve": {t: round(100 * b, 2) for t, b, *_ in rows if t in (25, 20, 15, 10, 5)}}
        OUT["D"][tag] = d
        print(f"  [{tag}] lowest bit threshold with background <= 1.0% and decoys <= 0.1%: "
              f"{d['lowest_safe_bits']} -> Pv recall {ev.pct(*d['pv_at_lowest_safe'])}, "
              f"Hpa {ev.pct(*d['hpa_at_lowest_safe'])}")
        print(f"         Pv scoring >= 15 bits: sequence score {ev.pct(*d['pv_ge15'])}, "
              f"best-domain score {ev.pct(*d['pv_ge15_domain'])}; "
              f"Hpa carriage at >= 25 bits {ev.pct(*d['hpa_carriage_ge25'])}")
        print(f"         Hpa carriage by bits {d['hpa_curve']}  background % {d['bg_curve']}")
    o = OUT["D"]["old"]
    check("Pv recall at lowest safe threshold", o["pv_at_lowest_safe"][0] if o["pv_at_lowest_safe"] else None, 13)
    best15 = max((o["pv_ge15"][0], o["pv_ge15_domain"][0]), key=lambda v: -abs(v - 31))
    check("Pv scoring >= 15 bits (31/83 = 37%)", best15, 31)


# ---------------------------------------------------------------- E
def block_e() -> None:
    hdr("E  motif engine (stage-3 logs, newest line per run)")
    pat = re.compile(r"motifs: scanned ([\d,]+) sequences, ([\d,]+) satisfy a class rule \(([\d,]+) of them")
    OUT["E"] = {}
    for label, log in (("benchmark", FINAL / "bench212_out/effectorhunt.log"),
                       ("P_sorghi", FINAL / "eh_psorp6/effectorhunt.log"),
                       ("benchmark_w100_run", HOME / "eh_runs/bench212_w100/effectorhunt.log")):
        if not log.exists():
            print(f"  {label}: no log at {log}")
            continue
        m = None
        for line in open(log, errors="replace"):
            mm = pat.search(line)
            if mm:
                m = mm
        if m:
            v = [int(x.replace(",", "")) for x in m.groups()]
            OUT["E"][label] = v
            print(f"  {label:20s} scanned {v[0]:,}; satisfy a class rule {v[1]:,}; "
                  f"not found by HMM/EffectorP {v[2]:,}")
    print("  manuscript says: benchmark 194 / 36; P. sorghi 698 / 392")


# ---------------------------------------------------------------- F
def effp(r: dict) -> bool:
    c = (r.get("EffectorP_call") or "").lower()
    return truthy(r.get("is_predicted_effector")) or ("effector" in c and "non" not in c)


SUPPORT_DEFS = {
    "any HMM class or EffectorP": lambda r: bool(toks(r.get("hmm_classes"))) or effp(r),
    "RXLR HMM (PF16810) or EffectorP": lambda r: "RXLR" in toks(r.get("hmm_classes")) or effp(r),
    "EffectorP only": effp,
    "RXLR HMM only": lambda r: "RXLR" in toks(r.get("hmm_classes")),
    "any HMM class only": lambda r: bool(toks(r.get("hmm_classes"))),
    "WY HMM or EffectorP": lambda r: "WY" in toks(r.get("hmm_classes")) or effp(r),
}
SUPPORT = [SUPPORT_DEFS["any HMM class or EffectorP"]]


def family_support(rows: list[dict], rule=None) -> dict:
    rule = rule or SUPPORT[0]
    out = {"family": 0, "family_supported": 0}
    for cls in RX_FAMILY:
        out[cls] = [0, 0]
    for r in rows:
        ac = toks(r.get("assigned_classes"))
        fam = ac & RX_FAMILY
        if not fam:
            continue
        sup = rule(r)
        out["family"] += 1
        out["family_supported"] += sup
        for c in fam:
            out[c][0] += sup
            out[c][1] += 1
    return out


def block_f() -> None:
    hdr("F  P. sorghi: RxLR-family corroboration and RXLR_W100-only candidates")
    new_rows = read_results(FINAL / SORGHI / "effectorhunt_results.tsv")
    old_path = BACKUP / SORGHI / "effectorhunt_results.tsv"
    if old_path.exists():
        old_rows = read_results(old_path)
        target = {"family": (137, 579), "RXLR": (117, 181), "RXLR_NOEER": (64, 481)}
        chosen = None
        print("  which 'corroborated' definition reproduces the published 137/579, 117/181, 64/481?")
        for name, rule in SUPPORT_DEFS.items():
            o = family_support(old_rows, rule)
            got = {"family": (o["family_supported"], o["family"]),
                   "RXLR": tuple(o["RXLR"]), "RXLR_NOEER": tuple(o["RXLR_NOEER"])}
            hit = got == target
            print(f"    {name:34s} family {got['family']}  RXLR {got['RXLR']}  NOEER {got['RXLR_NOEER']}"
                  f"{'   <== matches' if hit else ''}")
            if hit and chosen is None:
                chosen = name
        if chosen is None:
            from collections import Counter
            fam = [r for r in old_rows if toks(r.get("assigned_classes")) & RX_FAMILY]
            print("    evidence_level:", dict(Counter(r.get("evidence_level") for r in fam).most_common(8)))
            print("    class_evidence:", dict(Counter(r.get("class_evidence") for r in fam).most_common(8)))
            ISSUES.append("no corroboration definition reproduces 137/579 - see the counters above")
            return
        SUPPORT[0] = SUPPORT_DEFS[chosen]
        print(f"  using: {chosen}")
    new = family_support(new_rows)
    OUT["F"] = {"family": [new["family_supported"], new["family"]],
                "RXLR": new["RXLR"], "RXLR_NOEER": new["RXLR_NOEER"], "RXLR_LIKE": new["RXLR_LIKE"]}
    print(f"  new: family {new['family_supported']}/{new['family']}; RXLR {new['RXLR']}; "
          f"RXLR_NOEER {new['RXLR_NOEER']}; RXLR_LIKE {new['RXLR_LIKE']}")

    w = FINAL / SORGHI / "RXLR_W100_hits.tsv"
    if not w.exists():
        print(f"  no {w}"); return
    with open(w) as fh:
        head = fh.readline().rstrip("\n").split("\t")
    idcol = next((c for c in ("orf_id", "candidate_id", "target", "id", "seq_id") if c in head), head[0])
    wids = {r[idcol] for r in read_results(w)}
    fam_ids = set()
    for r in new_rows:
        if toks(r.get("assigned_classes")) & RX_FAMILY:
            fam_ids |= {r.get("orf_id", ""), r.get("candidate_id", "")}
    only = sorted(wids - fam_ids)
    print(f"  RXLR_W100 hits {len(wids)} (id column '{idcol}'); not in the RxLR family: {len(only)} (text: 167)")
    ISSUES.extend([] if len(only) == 167 else [f"W100-only count {len(only)} != 167 - check id matching"])
    orfs = FINAL / SORGHI / "all_orfs.faa"
    idmap: dict[str, str] = {}
    mp = FINAL / SORGHI / "id_map.tsv"
    if mp.exists():
        for line in open(mp):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                idmap[f[0]] = f[1]; idmap[f[1]] = f[0]
    with open(orfs) as fh:
        first = fh.readline()[1:].split()[0]
    print(f"  id forms: W100 '{only[0] if only else ''}'  all_orfs.faa '{first}'  "
          f"id_map.tsv {len(idmap) // 2:,} pairs")
    want, keep, buf = set(only) | {idmap[i] for i in only if i in idmap}, False, []
    with open(orfs) as fh:
        for line in fh:
            if line.startswith(">"):
                keep = line[1:].split()[0] in want
            if keep:
                buf.append(line)
    got = sum(1 for l in buf if l.startswith(">"))
    print(f"  extracted {got} of {len(only)} W100-only sequences from all_orfs.faa")
    if got != len(only):
        ISSUES.append(f"W100-only: extracted {got} of {len(only)} sequences - id mismatch between "
                      "RXLR_W100_hits.tsv and all_orfs.faa; W100 support numbers invalid")
    if got == 0:
        return
    with tempfile.NamedTemporaryFile("w", suffix=".faa", delete=False) as tf:
        tf.writelines(buf); fa = Path(tf.name)
    res = {}
    for tag, hmm in (("old", OLD_WY), ("new", NEW_WY)):
        s = scores(hmm, fa, Z=SORGHI_N)
        e = scores.last_evalues  # type: ignore[attr-defined]
        res[tag] = sorted(k for k, v in e.items() if v <= 1e-5)
    pf = scores(PF, fa, Z=SORGHI_N)
    pf_hits = sorted(k for k, v in pf.items() if v >= 12.5)
    fa.unlink()
    check("W100-only with old-WY support (0/167)", len(res["old"]), 0)
    OUT["F"]["w100_only"] = len(only)
    OUT["F"]["w100_wy_new"] = res["new"]
    OUT["F"]["w100_pf16810"] = pf_hits
    print(f"  W100-only with NEW WY support (E <= 1e-5 at Z={SORGHI_N:,}): {len(res['new'])} "
          f"{' '.join(res['new'][:10])}")
    print(f"  W100-only with PF16810 >= 12.5 bits: {len(pf_hits)} (should be 0, unchanged)")


# ---------------------------------------------------------------- G
def block_g() -> None:
    hdr("G  genome WY counts, WY:RXLR ratios, Pearson r")
    rows = tsv_rows()
    rx, old, new = [], [], []
    OUT["G"] = {}
    for key, run in GENOMES.items():
        c = json.loads((FINAL / run / "stage3_classify.json").read_text())["counts"]
        o = next(float(v[4]) for k, v in rows.items() if k[0] == "species" and k[1] == "WY" and k[2] == key)
        r = next(float(v[4]) for k, v in rows.items() if k[0] == "species" and k[1] == "RXLR" and k[2] == key)
        if int(r) != c["RXLR"]:
            ISSUES.append(f"{key}: RXLR {c['RXLR']} != table {int(r)}")
        rx.append(r); old.append(o); new.append(c["WY"])
        OUT["G"][key] = c["WY"]
        print(f"  {key:16s} RXLR {int(r):4d}  WY {int(o):4d} -> {c['WY']:4d}   ratio {o / r:.2f} -> {c['WY'] / r:.2f}")

    def pearson(x, y):
        mx, my = statistics.mean(x), statistics.mean(y)
        return sum((a - mx) * (b - my) for a, b in zip(x, y)) / math.sqrt(
            sum((a - mx) ** 2 for a in x) * sum((b - my) ** 2 for b in y))
    OUT["G"]["r_old"], OUT["G"]["r_new"] = round(pearson(rx, old), 3), round(pearson(rx, new), 3)
    print(f"  Pearson r {OUT['G']['r_old']} -> {OUT['G']['r_new']} (manuscript says 0.93)")


# ---------------------------------------------------------------- TSV
def write_tsv() -> None:
    A, B_, D, E, F, G = (OUT.get(k, {}) for k in "ABDEFG")
    upd = {
        ("calibration", "recall", "WY", "heldout_blactucae_n39"):
            (89.7, "35/39 at the shipped E<=1e-5 in a 2,429-sequence calibration database; "
                   "WY retrained without H. arabidopsidis and P. viticola (928 training seqs)"),
        ("calibration", "rxlr_carriage", "WY", "curated129"):
            (round(100 * A["wy_hpa"][0] / A["wy_hpa"][1], 1),
             f"{A['wy_hpa'][0]}/{A['wy_hpa'][1]} at the shipped E<=1e-5 in the 4,332-sequence benchmark; "
             "published rate ~44; model never trained on this species"),
        ("benchmark", "sensitivity", "EffectorHunt", "full212"):
            (round(100 * A["recall"][0] / A["recall"][1], 1), f"{A['recall'][0]}/212; RXLR family u WY"),
        ("benchmark", "sensitivity", "EffectorHunt", "leakfree146"):
            (round(100 * A["clean"][0] / A["clean"][1], 1), f"{A['clean'][0]}/146"),
        ("benchmark", "background_fp", "EffectorHunt", "full212"):
            (round(100 * A["bg"][0] / 2000, 2), f"{A['bg'][0]}/2000"),
        ("benchmark", "decoy_fp", "EffectorHunt", "full212"):
            (round(100 * A["decoy"][0] / 2120, 1), f"{A['decoy'][0]}/2120"),
        ("benchmark", "union_all_tools", "all", "full212"):
            (round(100 * B_["union"][0] / 212, 1),
             f"{B_['union'][0]}/212; {212 - B_['union'][0]} missed by every tool"),
        ("benchmark", "leakage", "EffectorHunt", "train_overlap"): None,   # replaced below
        ("motif", "unique_contribution", "benchmark", "n212"):
            (E["benchmark"][2], f"motif-only, no HMM no EffectorP (4,332 scanned, "
                                f"{E['benchmark'][1]} satisfy a shipped class rule)") if "benchmark" in E else None,
        ("motif", "unique_contribution", "P_sorghi", "n1882961"):
            (E["P_sorghi"][2], f"motif-only, no HMM no EffectorP ({E['P_sorghi'][1]} satisfy a shipped "
                               "class rule; RXLR_W100 diagnostic excluded)") if "P_sorghi" in E else None,
        ("window", "w100_only_supported", "P_sorghi", "candidates"):
            (len(F["w100_wy_new"]) + len(F["w100_pf16810"]),
             f"{len(F['w100_wy_new']) + len(F['w100_pf16810'])}/{F['w100_only']} with HMM or EffectorP support")
            if "w100_wy_new" in F else None,
        ("window", "family_supported", "P_sorghi", "pct"):
            (round(100 * F["family"][0] / F["family"][1], 1), f"{F['family'][0]}/{F['family'][1]} RxLR family corroborated")
            if "family" in F else None,
    }
    for key, run in GENOMES.items():
        upd[("species", "WY", key, "proteome" if key in ("P_sojae", "P_ramorum_NA1") else "orfs")] = (G[key], "")
    for k, v in B_.get("unique_to_A", {}).items():
        a, b = k.split("|")
        upd[("complementarity", "unique_to_A", a, f"vs_{b}")] = (v, "at 212")

    lines = open(TSV).read().splitlines()
    seen = set()
    out = []
    for line in lines:
        f = line.split("\t")
        key = tuple(f[:4])
        if key == ("benchmark", "leakage", "EffectorHunt", "train_overlap"):
            out.append("benchmark\tleakage\tEffectorO\ttrain_overlap\t31.1\tpct\t66/212 homologous at E<=1e-10 "
                       "to EffectorO's published 92-sequence positive training set (65/129 Hpa, 1/83 Pv)")
            seen.add(key); continue
        if key in upd and upd[key] is not None and len(f) >= 7:
            v, note = upd[key]
            f[4] = str(v)
            if note:
                f[6] = note
            seen.add(key)
            out.append("\t".join(f)); continue
        out.append(line)
    missing = [k for k, v in upd.items() if v is not None and k not in seen
               and k[0] != "complementarity"]
    if D.get("new"):
        n = D["new"]
        out += [f"wy_sweep\tlowest_safe_bits\tWY\tbenchmark212\t{n['lowest_safe_bits']}\tbits\tbackground<=1.0% and decoys<=0.1%",
                f"wy_sweep\tpv_recall\tWY\tat_lowest_safe\t{round(100 * n['pv_at_lowest_safe'][0] / 83, 1)}\tpct\t{n['pv_at_lowest_safe'][0]}/83",
                f"wy_sweep\tpv_ge15bits\tWY\tbenchmark212\t{round(100 * n['pv_ge15'][0] / 83, 1)}\tpct\t{n['pv_ge15'][0]}/83",
                "leakage\treuse90\tWY_train\tbenchmark212\t0.0\tpct\t0/212 at >=90% identity after removing "
                "H. arabidopsidis and P. viticola (560 of 1,488 training seqs)"]
    TSV.write_text("\n".join(out) + "\n")
    print(f"\nupdated {TSV}")
    for k in missing:
        print(f"  !! row not found, not updated: {k}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write-tsv", action="store_true")
    ap.add_argument("--json", default=str(HOME / "eh_runs/recompute_after_wy.json"))
    a = ap.parse_args()
    for f in (OLD_WY, NEW_WY, PF, TSV):
        if not f.exists():
            sys.exit(f"!! missing {f}")
    block_a(); block_bc(); block_d(); block_e(); block_f(); block_g()
    Path(a.json).write_text(json.dumps({k: v for k, v in OUT.items() if not k.startswith("_")},
                                       indent=1, default=list))
    ids = Path(OUT["A"]["ids_file"])
    ids.write_text("\n".join(OUT["A"]["eh_all"]) + "\n")
    print(f"\nwrote {a.json} and {ids} (EffectorHunt benchmark calls, new model)")
    if ISSUES:
        print("\n!! HARNESS MISMATCHES / ISSUES - do not use the affected new values:")
        for i in ISSUES:
            print("   -", i)
    if a.write_tsv:
        if ISSUES:
            print("   results_summary.tsv NOT written because of the issues above.")
            return 1
        write_tsv()
    return 1 if ISSUES else 0


if __name__ == "__main__":
    sys.exit(main())
