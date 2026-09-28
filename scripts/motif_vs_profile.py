#!/usr/bin/env python3
"""The measurement the pipeline has never made: what does the MOTIF find?

    python3 scripts/motif_vs_profile.py --truth-faa T.faa --sweep-wd WD \\
        --lib rxlr_v1.2 --threshold 26.9 --motif 'R.LR' \\
        [--signalp-out sp.signalp5] [--cs-window 40] [--run-signalp]

Every recall number so far has been for the PROFILE arm alone. EffectorHunt
classifies on profile OR motif, and the motif arm has never been benchmarked on
the curated set. That matters most exactly where the profile fails: a sequence
with no detectable profile similarity may still carry a perfectly good
positional RxLR.

Output is the 2x2 that decides whether the system works:

                      motif +     motif -
    profile +            A           B
    profile -            C           D        <- D is the true failure set

  A+B  = profile recall (already known)
  A+C  = motif recall   (this is the new number)
  A+B+C = union recall  = what the pipeline actually reports
  D     = found by neither = the honest ceiling of this design

With --signalp-out the motif is anchored the way the biology is: R.LR within
`--cs-window` residues AFTER the signal peptide cleavage site, which is the
rule the 0.6.0 engine uses and the one `twoloop/motifs.py` cannot yet express.
Without it, the motif is measured in a plain window from residue 1, which is
both less sensitive (long signal peptides push the motif past the window) and
less specific (an R.LR inside the signal peptide counts).
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from effectorhunt.twoloop.seqio import read_fasta  # noqa: E402
from effectorhunt.twoloop.secretome import parse_signalp5  # noqa: E402


def profile_hits(tbl: Path, threshold: float) -> set:
    hits = set()
    for line in open(tbl):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if len(f) < 6:
            continue
        try:
            if float(f[5]) >= threshold:
                hits.add(f[0])
        except ValueError:
            continue
    return hits


def motif_hits_window(seqs: dict, pattern: str, lo: int, hi: int) -> set:
    rx = re.compile(pattern)
    out = set()
    for k, v in seqs.items():
        for m in rx.finditer(v.upper()):
            p = m.start() + 1
            if lo <= p <= hi:
                out.add(k)
                break
    return out


def motif_hits_cleavage(seqs: dict, pattern: str, cs: dict, within: int,
                        offset: int = 0) -> tuple:
    """R.LR starting in (cs + offset, cs + within] - 1-based, window opens just
    after the cleavage site when offset is 0.

    `offset` may be negative, admitting matches that begin BEFORE the predicted
    site. That is not slack for its own sake: SignalP places the boundary a few
    residues late often enough to be worth measuring, and a motif that sits
    across the boundary is a real biological configuration rather than a
    prediction error.

    Returns (hits, n_with_cs). Sequences with no cleavage site cannot match -
    an RxLR effector is defined relative to its signal peptide, so a match on a
    sequence with no signal peptide is not evidence of anything.
    """
    rx = re.compile(pattern)
    out, n_cs = set(), 0
    for k, v in seqs.items():
        c = cs.get(k)
        if c is None:
            continue
        n_cs += 1
        lo, hi = max(0, c + offset), c + within
        for m in rx.finditer(v.upper()):
            p = m.start() + 1
            if lo < p <= hi:
                out.add(k)
                break
    return out, n_cs


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth-faa", required=True)
    ap.add_argument("--sweep-wd", required=True)
    ap.add_argument("--lib", required=True)
    ap.add_argument("--threshold", type=float, required=True)
    ap.add_argument("--motif", default="R.LR")
    ap.add_argument("--windows", default="40,60,100,130,160")
    ap.add_argument("--signalp-out")
    ap.add_argument("--cs-window", type=int, default=40)
    ap.add_argument("--run-signalp", action="store_true")
    ap.add_argument("--org", default="euk")
    ap.add_argument("--workdir", default=None)
    ap.add_argument("--background-faa",
                    help="proteins containing no known effectors of this class. "
                         "Motif RECALL without a motif FALSE-POSITIVE rate is "
                         "half a measurement: a loose regex can reach any recall "
                         "you like. This reports the same windows over the "
                         "background so the two arms can be compared honestly.")
    ap.add_argument("--background-signalp-out",
                    help="SignalP 5.0 short output over --background-faa. Lets the "
                         "ANCHORED rule be scored on background too. Anchoring "
                         "should collapse the background rate, because a rule that "
                         "requires a cleavage site cannot fire on the ~90%% of a "
                         "proteome that has none - the plain-window numbers above "
                         "therefore understate the anchored rule badly.")
    ap.add_argument("--cs-windows", default="20,30,40,60,80",
                    help="cleavage-anchored windows to sweep, when both SignalP "
                         "outputs are given")
    ap.add_argument("--cs-offsets", default="0",
                    help="comma-separated offsets for where the anchored window "
                         "OPENS, relative to the cleavage site. Negative admits "
                         "matches starting before the predicted site. If widening "
                         "the window has saturated but recall is still below the "
                         "unanchored ceiling, the missing matches are UPSTREAM of "
                         "the predicted site and only this sweep can find them.")
    ap.add_argument("--cs-offset", type=int, default=0,
                    help="offset used for the 2x2 at the end (paired with --cs-window)")
    a = ap.parse_args()

    seqs = read_fasta(a.truth_faa)
    n = len(seqs)
    tbl = Path(a.sweep_wd) / f"{a.lib}.tbl"
    if not tbl.exists():
        print(f"no {tbl}", file=sys.stderr)
        return 1
    prof = profile_hits(tbl, a.threshold) & set(seqs)

    print(f"=== {n} truth sequences ===")
    print(f"  profile {a.lib} >= {a.threshold} bits : {len(prof)} ({100*len(prof)/n:.1f}%)")
    print()

    print(f"  motif /{a.motif}/ by plain window from residue 1:")
    for w in [int(x) for x in a.windows.split(",")]:
        h = motif_hits_window(seqs, a.motif, 1, w)
        print(f"    1-{w:<5} {len(h):>4} ({100*len(h)/n:5.1f}%)")
    h_any = motif_hits_window(seqs, a.motif, 1, 10**9)
    print(f"    anywhere {len(h_any):>3} ({100*len(h_any)/n:5.1f}%)   <- absolute ceiling for this regex")

    sp_path = a.signalp_out
    if a.run_signalp and not sp_path:
        if not shutil.which("signalp"):
            print("\n  --run-signalp given but signalp is not on PATH", file=sys.stderr)
        else:
            wd = Path(a.workdir or ".") / "motif_sp"
            wd.mkdir(parents=True, exist_ok=True)
            subprocess.run(["signalp", "-fasta", a.truth_faa, "-org", a.org,
                            "-format", "short", "-prefix", str(wd / "sp")],
                           check=True, capture_output=True)
            sp_path = str(wd / "sp_summary.signalp5")

    motif = motif_hits_window(seqs, a.motif, 1, 100)
    label = f"/{a.motif}/ in 1-100"
    if sp_path and Path(sp_path).exists():
        cs = parse_signalp5(sp_path)
        cs = {k: v for k, v in cs.items() if v is not None}
        motif, n_cs = motif_hits_cleavage(seqs, a.motif, cs, a.cs_window, a.cs_offset)
        label = (f"/{a.motif}/ within {a.cs_window} aa after the SP cleavage site"
                 + (f", window opening {a.cs_offset:+d}" if a.cs_offset else ""))
        print()
        print(f"  signal peptide found in {n_cs}/{n} ({100*n_cs/n:.1f}%) of the truth set")
        print(f"  cleavage-anchored motif: {len(motif)} ({100*len(motif)/n:.1f}%)")
        if n_cs < n:
            print(f"  ({n - n_cs} have no cleavage site and therefore cannot match -"
                  f" that is the rule, not a bug)")

    if a.background_faa:
        bg = read_fasta(a.background_faa)
        nb = len(bg)
        print()
        print(f"  === motif on {nb:,} background proteins (plain window) ===")
        print(f"    {'window':<10}{'truth':>14}{'background':>14}{'enrichment':>12}")
        for w in [int(x) for x in a.windows.split(",")] + [10**9]:
            th = len(motif_hits_window(seqs, a.motif, 1, w))
            bh = len(motif_hits_window(bg, a.motif, 1, w))
            tr, br = th / n, bh / nb
            lab = "anywhere" if w > 10**8 else f"1-{w}"
            enr = f"{tr/br:.1f}x" if br else "inf"
            print(f"    {lab:<10}{th:>6} ({100*tr:4.1f}%){bh:>7} ({100*br:4.1f}%){enr:>12}")
        print()
        print("    Enrichment is recall/background-rate. A rule that finds more")
        print("    truth only by also firing on more background has not improved;")
        print("    pick the window where enrichment peaks, not where recall does.")
        print("    (Anchored-rule background needs SignalP over the background set;")
        print("     run it separately if the anchored rule is the one you ship.)")

    if a.background_faa and a.background_signalp_out and sp_path:
        bg = read_fasta(a.background_faa)
        nb = len(bg)
        bcs = parse_signalp5(a.background_signalp_out)
        bcs = {k: v for k, v in bcs.items() if v is not None}
        tcs = parse_signalp5(sp_path)
        tcs = {k: v for k, v in tcs.items() if v is not None}
        n_bcs = len(set(bcs) & set(bg))
        print()
        print(f"  === CLEAVAGE-ANCHORED rule on the same {nb:,} background ===")
        print(f"    background with a SignalP cleavage site: {n_bcs:,} "
              f"({100*n_bcs/nb:.1f}%)")
        offs = [int(x) for x in a.cs_offsets.split(",")]
        print(f"    {'cs-window':<11}{'truth':>14}{'background':>14}{'enrichment':>12}")
        for off in offs:
            if off:
                print(f"    -- window opening {off:+d} relative to the cleavage site --")
            for w in [int(x) for x in a.cs_windows.split(",")]:
                th, _ = motif_hits_cleavage(seqs, a.motif, tcs, w, off)
                bh, _ = motif_hits_cleavage(bg, a.motif, bcs, w, off)
                tr, br = len(th) / n, len(bh) / nb
                enr = f"{tr/br:.0f}x" if br else "inf"
                lab = f"+{w}" + (f" @{off:+d}" if off else "")
                print(f"    {lab:<11}{len(th):>6} ({100*tr:4.1f}%){len(bh):>7} "
                      f"({100*br:4.1f}%){enr:>12}")
        # The saturation diagnostic. If widening the window has stopped adding
        # truth but the unanchored ceiling is higher, the remaining matches are
        # not further downstream - they are at or before the predicted cleavage
        # site, and no value of `within` will ever reach them.
        widest = max(int(x) for x in a.cs_windows.split(","))
        sat, _ = motif_hits_cleavage(seqs, a.motif, tcs, widest, min(offs))
        ceiling = motif_hits_window(seqs, a.motif, 1, 10 ** 9) & set(tcs)
        if len(ceiling) > len(sat):
            print()
            print(f"    {len(ceiling) - len(sat)} truth sequences carry /{a.motif}/ and have a")
            print(f"    cleavage site, yet no anchored window up to +{widest} reaches them.")
            print( "    Those matches lie AT OR BEFORE the predicted site. Widening")
            print( "    `within` cannot recover them; only a negative --cs-offsets can,")
            print( "    and if it does, the finding is about SignalP's boundary, not")
            print( "    about the motif.")
        print()
        print("    Rates are over ALL background, so this is the practical")
        print("    false-positive load of running the rule on a proteome.")
        print("    Compare directly against the plain-window table above: if")
        print("    enrichment is far higher here, cleavage anchoring is worth")
        print("    building - and the fallback question below decides how.")

        # --- what a window fallback for the CS-less sequences would cost ----
        # An anchored rule cannot fire on a sequence with no predicted cleavage
        # site. It is tempting to fall back to a plain window for those. This
        # prices that: the fallback fires on every CS-less BACKGROUND protein
        # too, and there are vastly more of those than CS-less truth sequences.
        w_fb = [int(x) for x in a.windows.split(",")]
        w_fb = min(w_fb, key=lambda w: abs(w - 60))
        def _rank(w):
            tr = len(motif_hits_cleavage(seqs, a.motif, tcs, w)[0]) / n
            br = len(motif_hits_cleavage(bg, a.motif, bcs, w)[0]) / nb
            # enrichment first; ties (including every zero-background window,
            # which is an artefact of a small background, not a real infinity)
            # broken toward the window with more recall.
            return (round(tr / br, 3) if br else float("inf"), tr)
        cs_w = max([int(x) for x in a.cs_windows.split(",")], key=_rank)
        t_anch, _ = motif_hits_cleavage(seqs, a.motif, tcs, cs_w)
        b_anch, _ = motif_hits_cleavage(bg, a.motif, bcs, cs_w)
        t_nocs = {k for k in seqs if k not in tcs}
        b_nocs = {k for k in bg if k not in bcs}
        t_fb = motif_hits_window({k: seqs[k] for k in t_nocs}, a.motif, 1, w_fb)
        b_fb = motif_hits_window({k: bg[k] for k in b_nocs}, a.motif, 1, w_fb)
        tt, bb = len(t_anch) + len(t_fb), len(b_anch) + len(b_fb)
        print()
        print(f"  === would a plain 1-{w_fb} FALLBACK for the no-cleavage-site "
              f"sequences pay? ===")
        print(f"    truth with no cleavage site      {len(t_nocs):>7,} "
              f"({100*len(t_nocs)/n:.1f}%)")
        print(f"    background with no cleavage site {len(b_nocs):>7,} "
              f"({100*len(b_nocs)/nb:.1f}%)   <- this is the problem")
        print(f"    {'rule':<26}{'truth':>14}{'background':>14}{'enrichment':>12}")
        for lab, th, bh in (
                (f"anchored +{cs_w} only", len(t_anch), len(b_anch)),
                (f"anchored +{cs_w} OR 1-{w_fb}", tt, bb)):
            tr, br = th / n, bh / nb
            enr = f"{tr/br:.0f}x" if br else "inf"
            print(f"    {lab:<26}{th:>6} ({100*tr:4.1f}%){bh:>7} ({100*br:4.1f}%){enr:>12}")
        gained, cost = tt - len(t_anch), bb - len(b_anch)
        print(f"    the fallback buys {gained} curated sequences for {cost:,} "
              f"background calls"
              + (f" ({cost/gained:.0f} each)" if gained else ""))
        print("    Set require_anchor: true unless that trade is one you want.")

        # --- the 2x2 restricted to the sequences the anchored rule gives up --
        p_nocs = prof & t_nocs
        print()
        print(f"  === the {len(t_nocs)} truth sequences an anchored rule CANNOT reach ===")
        print(f"    found by the profile arm   {len(p_nocs):>4}/{len(t_nocs)}")
        print(f"    found by NOTHING           {len(t_nocs) - len(p_nocs):>4}/{len(t_nocs)}")
        print("    The profile arm exists for exactly this population. A large")
        print("    'found by nothing' here is the real cost of require_anchor.")

    A = len(prof & motif)
    B = len(prof - motif)
    C = len(motif - prof)
    D = n - A - B - C

    print()
    print(f"=== profile x motif, motif = {label} ===")
    print(f"  {'':<12}{'motif +':>10}{'motif -':>10}")
    print(f"  {'profile +':<12}{A:>10}{B:>10}")
    print(f"  {'profile -':<12}{C:>10}{D:>10}")
    print()
    print(f"  profile recall        {A+B:>4}/{n} = {100*(A+B)/n:5.1f}%")
    print(f"  motif recall          {A+C:>4}/{n} = {100*(A+C)/n:5.1f}%")
    print(f"  UNION (what EffectorHunt reports)"
          f"  {A+B+C:>4}/{n} = {100*(A+B+C)/n:5.1f}%")
    print(f"  found by NEITHER      {D:>4}/{n} = {100*D/n:5.1f}%   <- the real ceiling")
    print()
    if C > B:
        print(f"  The motif finds {C} sequences the profile misses; the profile finds")
        print(f"  {B} the motif misses. Both arms are carrying weight - report the")
        print( "  union, and report B as the profile arm's specific contribution.")
    elif B:
        print(f"  The profile contributes {B} sequences the motif alone would miss.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
