# Two-loop engine: benchmark results, 2026-09-21

All numbers produced on aryabhatt with the seven-tool stack (CD-HIT 4.8.1,
MAFFT 7.505, HMMER 3.4, EMBOSS 6.6.0.0 getorf, SignalP 5.0, TMHMM 2.0,
EffectorP 3.0 + WEKA 3.8.4). Libraries built with `effectorhunt.twoloop build`,
benchmarked with `bench-sweep`, contamination measured with `bench-leak` +
`scripts/leak_identity.py`.

---

## Headline

**Iterative profile inflation helps where the baseline model is weak and the
family is divergent, and hurts where the baseline is already saturated.**

| class | baseline recall | iterated recall | background calls | verdict |
|---|---|---|---|---|
| RXLR | 4/212 at 26.9 bits | **32/212** | n/a (see below) | **8× — ship it** |
| RXLR, both arms | motif alone 112/212 | **union 135/212 (63.7%)** | — | profile adds 23 the motif cannot find |
| CRN | 165/167 at 24.6 bits | 163/167 | **2.7× worse** | **no gain — do not ship** |

That contrast is the result. It is more useful than either number alone,
because it says *when* the method applies.

---

## RXLR

**Library** `models/rxlr_v1.2.hmmlib`, 57 profiles, 652 seeds → 727 members,
converged in 3 rounds (71 → 4 → 0 recruits). Seeds = PF16810 hits ≥ 12.5 bits
over a 41,995-protein pool (*P. sojae* P6497 + *P. ramorum* NA1).

**Benchmark** 129 HaRxL (Baxter) + 83 PvRXLR functional = 212 curated positives.

**Contamination: zero.** `bench-leak` flagged 30 HaRxL and 2 PvRXLR at phmmer
E ≤ 1e-10, but pairwise identity puts every one of them between **18.7% and
43.8%** — cross-genus orthology (*Hyaloperonospora*, *Plasmopara* vs a
*Phytophthora* training pool), which is the homology a profile method exists to
detect, not leakage. 0/212 at ≥ 90% identity. All 212 usable.
The 30 HaRxL flags map to only 16 distinct training sequences; the homology is
concentrated in conserved family hubs rather than diffuse.

**Recall and decoy false positives** (target: 212 truth + 41,268 background;
decoys are composition-matched shuffles of the same 41,480):

| bitscore | rxlr_v1.2 TP | v1.2 decoy FP | PF16810 TP | PF16810 decoy FP |
|---|---|---|---|---|
| 12.5 | 84 | 10 | 42 | 0 |
| 15.0 | 68 | 2 | 29 | 0 |
| 20.0 | 48 | **0** | 10 | 0 |
| 25.0 | 36 | **0** | 6 | 0 |
| 26.9 | 32 | **0** | 4 | 0 |
| 30.0 | 27 | **0** | 3 | 0 |

**Quotable claim:** at ≥ 20 bits, where both models return zero hits on 41,480
composition-matched decoys, the iterated library recovers 48/212 curated RxLRs
against PF16810's 10 (4.8×); at PF16810's own gathering cutoff of 26.9 bits,
32 against 4 (8×).

**Do not quote the 12.5-bit row without its 10 decoy hits.** The earlier
truth-only sweep showed zero decoys at every threshold; that was an artefact of
a 212-sequence target. At 41,480 shuffles the false positives appear, and they
set the operating point at ≥ 20 bits.

**Do not quote a background false-positive column for RXLR at all.** The seed
set was defined as *PF16810 hits ≥ 12.5 bits over the pool*, so removing the
training sequences from the background also removes PF16810's entire hit set.
Its apparent zero is arithmetic, not precision. There is no unbiased background
available from a pool the library was trained on.

### The non-truth calls are a candidate list, not an error count

At 26.9 bits the library calls 155 sequences: 32 truth, 123 other. Of those 123:

- **0%** carry `R.LR` in residues 1–100
- **37 (30%)** have a SignalP 5.0 signal peptide

The 37 secreted, motif-less, profile-positive proteins are plausible
motif-less RxLR-like effector candidates — the population `models/README.md`
and the *P. viticola* clones already point at. They are the discovery output of
the "called ≠ recruited" design. The remaining 86 are unexplained and should be
reported as such, not as confirmed false positives.

### The motif arm, and what the profile actually contributes

The profile arm is one half of a two-arm classifier, and the motif arm had
never been benchmarked. Measured on the same 212 curated sequences, with the
motif anchored as the biology defines it (`R.LR` within 40 aa after the
SignalP 5.0 cleavage site; 25 sequences have no predicted cleavage site and
therefore cannot match):

|  | motif + | motif − |
|---|---|---|
| **profile +** | 9 | **23** |
| **profile −** | 103 | 77 |

- profile recall 32/212 = 15.1%
- motif recall 112/212 = 52.8%
- **union (what EffectorHunt reports) 135/212 = 63.7%**
- found by neither 77/212 = 36.3% — the honest ceiling of this design

Only 9 of the 32 profile hits also carry the motif. **The two arms are
near-complementary**: the iterated library is not re-finding what the regex
already gets, it is recovering 23 motif-less effectors nothing else in the
pipeline sees. That is cell B, 10.8 percentage points, and it is the specific
contribution the library should be credited with.

### Cleavage anchoring: the largest specificity gain in the pipeline

The motif above is *anchored* — `R.LR` within 40 aa after the SignalP 5.0
cleavage site — which is how the biology defines an RxLR and what the 0.6.0
engine did. The 0.7.x two-loop engine could not express it: `motifs.py` took one
`{regex, window}` measured from residue 1. Measuring both rules on the same
41,480 background settles what that cost.

Background = 41,268 proteins, the pool with the 212 curated positives **removed**.
An earlier version of this table used a 41,480-sequence background that still
contained the truth set, which inflated every background count by the truth
hits themselves and understated enrichment roughly two-fold (+40 read 106×
there, 229× here). Do not mix numbers between the two constructions. A residual
10-sequence discrepancy between the two files at the 1–60 window is unexplained
and was not chased; the truth-free construction is the one reported.

| rule | recall | background | enrichment |
|---|---|---|---|
| plain window 1–60 (best plain) | 58.5% (124) | 4.3% (1,774) | 13.6× |
| anchored, +20 | 16.5% (35) | 0.1% (58) | 117× |
| anchored, +30 | 42.5% (90) | 0.2% (86) | 204× |
| **anchored, +40** | **52.8% (112)** | **0.2% (95)** | **229×** |
| anchored, +60 | 54.7% (116) | 0.3% (112) | 202× |
| anchored, +80 | 57.5% (122) | 0.3% (133) | 179× |

**Anchoring costs 12 curated sequences and removes 1,679 background calls —
17× the enrichment of the best plain window.** +40 maximises enrichment, and it
happens to be the value 0.6.0 already used; that is now evidence rather than
inheritance. This is the single largest specificity gain available here, larger
than anything the profile library contributes, and it is why `motifs.py` was
rewritten for 0.8.0.

Peak enrichment is not automatically the right operating point. Widening +40 →
+80 buys 10 more curated RxLRs for 38 background proteins — **3.8 background per
true positive**, which is cheap by any standard in this document. +40 is the
conservative choice for a recruitment gate, where a bad recruit trains a profile
that recruits more bad things; +80 is defensible for the reported arm.

**No window fallback for the sequences SignalP cannot call**, measured rather
than assumed. Only **8.7%** of the background (3,572 of 41,268) has a predicted
cleavage site, so a `window: [1, 60]` fallback fires on the other 37,696:

| rule | recall | background | enrichment |
|---|---|---|---|
| anchored +40 only | 52.8% (112) | 0.2% (95) | **229×** |
| anchored +40 OR plain 1–60 | 59.0% (125) | 4.2% (1,736) | 14× |

The fallback buys **13 curated sequences for 1,641 background calls — 126
each**, and returns enrichment to the plain-window level. `require_anchor: true`.

**The honest cost of that decision:** of the 25 curated RxLRs with no predicted
cleavage site, the profile arm finds 4 and **21 are found by nothing at all**.
That is 9.9% of the curated set which this design, as configured, cannot reach
by any route. It is a real limitation and belongs in the paper, not a rounding
error — but 126 background proteins per rescued sequence is not the price to pay
for it. A better signal-peptide predictor would be; a looser motif would not.

An RxLR is *defined* relative to its signal peptide. A match on a sequence with
no signal peptide is not weak evidence of an RxLR; it is evidence of nothing.

### The degenerate pattern, re-measured under anchoring — still rejected

`[RQGHKN].LR` was rejected on plain-window enrichment (4.8× against 13.6×). That
verdict was provisional, because anchoring is exactly the mechanism that would
supply the specificity it lacks. Re-measured anchored, it reaches 108× at +40 —
a 22-fold improvement on its own plain-window figure, and it lifts the reported
union from 63.7% to 67.5%.

It is still rejected, because 108× against `R.LR`'s 229× is not the comparison
that matters. **Two motif rules can only be compared at matched recall:**

| rule | recall | background |
|---|---|---|
| `[RQGHKN].LR` anchored +40 | 57.1% (121) | 218 |
| **`R.LR` anchored +80** | **57.5% (122)** | **133** |

The canonical pattern at a wider anchored window **dominates** the degenerate
pattern at the narrow one — very slightly more recall for 39% less background.
Loosening the alphabet is simply a worse way to buy recall than widening the
window: 13.7 background per extra curated RxLR against 3.8.

This is the trap the enrichment column sets. Sweeping one knob while holding the
other fixed makes whichever knob you swept look responsible for the gain. The
degenerate pattern's 22-fold improvement was real and was entirely anchoring's
doing.

**Resolved by the extended sweep, and not in the direction expected.** `R.LR`
anchored saturates hard:

| cs-window | truth | background | enrichment |
|---|---|---|---|
| +40 | 52.8% (112) | 95 | 229× |
| +80 | 57.5% (122) | 133 | 179× |
| +100 | 59.0% (125) | 155 | 157× |
| +120 | 59.0% (125) | 176 | 138× |
| +150 | 59.0% (125) | 202 | 120× |
| +200 | **59.0% (125)** | 262 | 93× |

**125 is a hard ceiling** — +100 through +200 add background and not one more
curated sequence. So the matched-recall picture is now complete:

| recall | `R.LR` cost | `[RQGHKN].LR` cost | winner |
|---|---|---|---|
| ~121–122 (57%) | 133 (+80) | 218 (+40) | `R.LR` |
| 125 (59.0%) | 155 (+100) | 300 (+60) | `R.LR`, by 2× |
| 133 (62.7%) | **unreachable** | 368 (+80) | only the degenerate pattern |

`R.LR` dominates everywhere it can go, and then stops. The degenerate pattern is
not a better rule at any shared operating point; it is the only rule that
reaches the last 8 sequences, at 27 background each. **Recruitment gate: `R.LR`
+40, unchanged.** Whether the reported arm buys those 8 is a separate decision
from whether the gate does, and the engine now supports answering it separately.

### The cleavage-offset hypothesis, tested and rejected

Prediction: since `R.LR` occurs anywhere in 149/212 but the anchored rule tops
out at 125, ~24 curated RxLRs must carry the motif *upstream* of the predicted
cleavage site, and SignalP is placing the boundary late.

**Wrong, and the arithmetic behind it was wrong.** The 149 − 125 gap is almost
entirely the sequences with no cleavage site at all, not upstream matches. Only
**4** curated sequences carry `R.LR`, have a cleavage site, and fall outside
every window — and opening the window up to 30 residues *before* the site
recovers none of them while adding background:

| offset | +40 truth | +40 background | enrichment |
|---|---|---|---|
| 0 | 112 | 95 | 229× |
| −5 / −10 / −15 | 112 | 96 | 227× |
| −20 | 112 | 110 | 198× |
| −30 | 112 | 132 | 165× |

Identical at +60 and +100. **`offset` is pure cost for RXLR; leave it at 0.**
SignalP's cleavage boundary is not the problem. The feature stays in
`motifs.py` because the measurement was worth making and another class may
differ, but do not re-run this sweep for RXLR.

### Full accounting of the 212, which closes motif-space

| population | n | reachable by |
|---|---|---|
| `R.LR` present, has CS, within +100 | **125** | the anchored motif arm |
| `R.LR` present, has CS, >30 aa upstream | 4 | nothing positional |
| `R.LR` present, no CS | 20 | profile arm only |
| **`R.LR` absent from the entire sequence** | **63** | profile arm or a looser pattern |

The anchored arm at +100 captures 125 of the 129 sequences that are reachable
in principle — **96.9% of its own ceiling**. Window, offset and anchoring are
exhausted *for `R.LR`*.

**The binding constraint is that 63 curated RxLRs (29.7%) do not contain the
string `R.LR` anywhere.** No positional rule using that pattern can ever reach
them. Only two instruments can: the profile library, and a looser pattern.

### What the degenerate pattern is actually worth (corrected)

`[RQGHKN].LR` was rejected three times in this document: on plain-window
enrichment, then on matched recall against `R.LR` at +80, then again at +100.
Every one of those rejections was correct **within the recall range `R.LR` can
reach**, which ends at 129. Measured at +100, where `R.LR` is already at its
ceiling, it goes further than `R.LR` can:

| rule (anchored, +100) | motif recall | union with the profile arm | neither |
|---|---|---|---|
| `R.LR` | 59.0% (125) | 68.9% (146) | 31.1% |
| `[RQGHKN].LR` | **67.0% (142)** | **75.5% (160)** | **24.5%** |

**63.7% → 75.5%**, from two changes: the window (+40 → +100, worth 5.2 points)
and the pattern (worth 6.6 more). Neither touches the recruitment gate.

The uncomfortable part, and the reason this belongs in the results rather than
the methods: at +100 with the degenerate pattern the profile library's *unique*
contribution is cell B = 18 sequences, 8.5 points. **Changing one character
class in a regex is worth 6.6 points — 78% of what the entire iterated profile
library adds to the pipeline.** The library's 8× advantage over PF16810 is a
profile-versus-profile result and remains true; it is not a claim about how much
the library contributes to EffectorHunt's recall, and the two should never be
quoted as if they were the same thing.

Note also that B shrinks as the motif arm improves — 23 at `R.LR`+40, 21 at
`R.LR`+100, 18 at `[RQGHKN].LR`+100. A better motif arm does not just add
recall; it erodes the profile arm's distinctiveness.

**Cost, measured** (the estimate was 440; it is 424):

| rule | truth | background | enrichment |
|---|---|---|---|
| `R.LR` +100 | 59.0% (125) | 0.4% (155) | 157× |
| `[RQGHKN].LR` +80 | 62.7% (133) | 0.9% (368) | 70× |
| **`[RQGHKN].LR` +100** | **67.0% (142)** | **1.0% (424)** | **65×** |
| `[RQGHKN].LR` +120 | 68.4% (145) | 1.2% (479) | 59× |
| `[RQGHKN].LR` +150 | 69.3% (147) | 1.3% (549) | 52× |

Marginal cost per extra curated RxLR: **15.8** from `R.LR`+100 to
`[RQGHKN].LR`+100, **18.3** for +120, then **35** for +150. +150 is off the
frontier; +120 is still on it. **+100 is shipped** — it holds background at
1.0% of the proteome for 67.0% recall — with +120 available if the extra 1.4
points are worth more than the round number.

### Motif work is closed

Every knob is now measured, not argued: pattern (`R.LR` vs `[RQGHKN].LR`),
window (+20 to +200), offset (0 to −30), anchored vs plain, and the no-cleavage
fallback. Nothing further in motif-space is unexplored for this class.

Final RXLR configuration, and the two rules must not be confused:

| | rule | recall | background |
|---|---|---|---|
| **recruitment gate** | `R.LR` anchored +40, `require_anchor` | 52.8% (112) | 0.2% (95) |
| **reported arm** | `[RQGHKN].LR` anchored +100, `require_anchor` | 67.0% (142) | 1.0% (424) |

**Union with the profile arm: 160/212 = 75.5%.** Found by neither: 52 (24.5%),
of which 21 have no predicted cleavage site.

0.8.0 adds `report_motif` to the class config and a `motif_reported` column to
the per-sequence TSV, because until now **the measured 75.5% was not what the
pipeline produced** — the TSV reported the gate rule and therefore 63.7%. The
two columns stay separate: collapsing them would make the reported recall
unreproducible from the library and make the gate look looser than it is.

### rxlr_v1.3: the anchored gate, isolated

Same seeds, same pool, same everything except the recruitment gate, so the
comparison attributes cleanly.

| | v1.2 (plain 1–60 gate) | v1.3 (anchored +40 gate) |
|---|---|---|
| members | 727 | 707 |
| recruits | 75 | 55 |
| profiles | 57 | 57 |
| rounds to converge | 3 | 2 |

**v1.3's recruits are a strict subset of v1.2's** — 55 in both, 20 dropped, **0
found**. The anchored gate discovered nothing; it filtered. It also found none
of the 95 sequences the headroom analysis said were motif-reachable, which
locates the binding constraint on the E-value threshold and the profiles, not
on the motif.

Benchmarked on a target built by removing the **union** of both training sets,
so neither library is scored against a background containing its own members
(41,268 background, 212 truth):

| bits | v1.2 tp | v1.2 bg | v1.3 tp | v1.3 bg | Δtp | Δbg |
|---|---|---|---|---|---|---|
| 10 | 90 | 299 | 95 | 299 | **+5** | 0 |
| 12 | 87 | 276 | 92 | 278 | +5 | +2 |
| 16 | 61 | 192 | 62 | 193 | +1 | +1 |
| 18 | 51 | 172 | 52 | 172 | +1 | 0 |
| 20 | 48 | 159 | 49 | 161 | +1 | +2 |
| 25 | 36 | 132 | 37 | 132 | +1 | 0 |
| 30 | 27 | 118 | 27 | 117 | 0 | −1 |

**v1.3 is non-worse everywhere and marginally better, at identical background.**
That it gains recall at all while training on 20 *fewer* sequences is worth
stating: profiles are not monotone in their training set, and removing divergent
members can sharpen the remaining alignments. A prediction recorded because it
was wrong: I expected recall flat-or-down and precision up; it is the reverse,
with precision flat.

**McNemar, at both thresholds, because the answer differs:**

| threshold | a_tp | b_tp | only_a | only_b | p (two-sided exact) |
|---|---|---|---|---|---|
| none (search E ≤ 10) | 91 | 96 | **0** | **5** | 0.0625 |
| 20 bits (operating point) | 48 | 49 | **0** | **1** | 1.0 |

**v1.3 never loses a sequence at either threshold.** It is strictly dominant —
5–0 permissively, 1–0 where the library is shipped.

Two things must be said about that 0.0625, or it will be misread. It is the
**minimum attainable** p for 5 discordant pairs: the exact two-sided test gives
2/2⁵ = 0.0625, so significance at 0.05 is unreachable below 6 discordant pairs
however one-sided the result. It is a sample-size limit, not weak evidence, and
it is not "a trend toward significance". And it is measured at the search's
permissive E-value, not at the operating point, where the margin collapses to
1–0. `bench-mcnemar` now takes `--threshold`, warns when it is omitted, and
reports `min_attainable_p` so this cannot be quoted loosely; before this it
silently compared every reported hit, which is the wrong question.

**Report both rows.** "Strictly dominant, 5–0 at E ≤ 10 and 1–0 at the 20-bit
operating point, never worse" is accurate. Quoting only the first would be the
kind of thing a reviewer catches.

**Do not claim v1.3 is an improvement.** The case for shipping it is provenance,
not performance: **every member is motif-confirmed under the biologically
correct rule**, which is a defensible sentence in a methods section in a way
that "within the first 60 residues" is not. The gate change was worth making for
correctness, and it cost nothing.

Decoy hits are marginally worse at ≤14 bits (22 vs 21 at 10 bits, 18 vs 16 at
12) and zero for both at ≥18, which is where the operating point sits.

### Where effort goes now

Three things now point at the same place:

1. The profile arm contributes 18 unique sequences (8.5 points), less than one
   character class in a regex.
2. The loop can recruit at most **95 more sequences from this pool, ever**.
3. The anchored gate found **0** of those 95 — the pool has no further
   candidates the profiles can reach.

**The pool is the constraint.** 41,995 proteins from two *Phytophthora* species
is thin for a family this divergent, and every other lever has now been measured
and found small. A multi-species pool — *P. infestans*, *P. capsici*,
*P. parasitica*, *H. arabidopsidis*, *Pl. viticola* — is the next experiment,
and unlike the gate change it has a plausible path to a large effect: more
species means more divergent family members that cluster into profiles the
current library cannot form at all.

### Operating points: gate and reported arm should differ

`+40` maximises enrichment (229×); `+100` buys 13 more curated sequences for 60
more background — **4.6 each**, cheap. The two uses have different tolerances:

- **Recruitment gate: +40.** A bad recruit trains a profile that recruits more
  bad things; error compounds across rounds, so buy specificity.
- **Reported arm: +100.** Nothing compounds at report time, and 4.6 background
  per curated effector is a trade worth taking.

### Motif window and pattern, chosen on measured enrichment

Enrichment = recall ÷ background rate, over 41,480 proteins. The background is
not effector-free (the pool contains real RxLRs outside the training set), so
these are lower bounds; the comparison between rows is unaffected.

| window | `R.LR` recall | bg | enrich | `[RQGHKN].LR` recall | bg | enrich |
|---|---|---|---|---|---|---|
| 1–40 | 17.0% | 3.2% | 5.3× | 20.3% | 9.0% | 2.3× |
| **1–60** | 58.5% | 4.6% | **12.8×** | 63.7% | 13.4% | 4.7× |
| 1–100 | 65.6% | 6.8% | 9.6× | 72.6% | 20.2% | 3.6× |
| 1–130 | 67.9% | 8.3% | 8.2× | 78.3% | 24.4% | 3.2× |
| anywhere | 70.3% | 19.4% | 3.6× | 84.4% | 48.2% | 1.8× |

Marginal cost of widening the canonical window, in background proteins
admitted per extra curated RxLR: 60→100 costs 63, 100→130 costs 122, 130→160
costs 482, 160→anywhere costs 1,028. 1–60 is the best *plain* window; it is
superseded by the anchored rule above and survives only as the reference the
anchored numbers are compared against.

The degenerate `[RQGHKN].LR` is **not** adopted as the recruitment rule. On the
plain window its 11 extra curated hits cost 333 background proteins each. That
verdict is provisional: it has only ever been measured *un*anchored, and
anchoring is exactly the mechanism that would supply the specificity it lacks.
Re-run the enrichment with `--motif '[RQGHKN].LR'` and the anchored background
before dismissing it permanently. Until then it stays what
`config/models.yaml` already makes it: a separate `RXLR_LIKE` diagnostic
column, explicitly a superset.

Ceiling caveat: recall tops out at 42.9% even at 5 bits. Both models miss most
curated RxLRs. The positional motif remains the primary RXLR instrument; the
profile library supports it.

---

## CRN — negative result

**Library** `models/crn_v1.0.hmmlib`, 31 profiles, 482 seeds → 578 members,
converged in 2 rounds (96 → 0). Seeds = `crn_training_482.faa`.

**Benchmark** 213 curated CRNs (Pcin supplement, BMC Genomics 2024). 46 dropped
at ≥ 90% identity to training → **167 usable**. Note 82 of the 213 sit in the
70–90% band; a profile trained on an 85%-identical sibling finds its partner
almost trivially, so this benchmark should also be reported at `--cutoff 70`
(≈ 85 sequences).

**Three-way comparison** (target: 167 truth + 41,899 background; only 96 of the
578 training sequences were present in the pool, so unlike RXLR this background
is intact and the column is interpretable):

| bitscore | crn_v1.0 TP / bg / decoy | PF20147 TP / bg / decoy | CRN_128 TP / bg / decoy |
|---|---|---|---|
| 10.0 | 165 / 526 / 10 | 165 / 133 / 1 | 165 / 125 / 0 |
| 15.0 | 165 / 379 / 1 | 165 / 128 / 0 | 165 / 117 / 0 |
| 20.0 | 165 / 292 / 0 | 165 / 110 / 0 | 165 / 105 / 0 |
| 24.6 | 163 / 251 / 0 | 163 / 102 / 0 | **165 / 93 / 0** |
| 30.0 | 163 / 226 / 0 | 163 / 83 / 0 | 163 / 83 / 0 |
| 40.0 | 163 / 194 / 0 | 158 / 56 / 0 | 162 / 65 / 0 |

**All three models saturate at 98.8% recall.** The iterated library gives no
recall advantage over an off-the-shelf Pfam model, and at PF20147's gathering
cutoff of 24.6 bits it calls **2.7× the background of `128_CRN_model.hmm` for
lower recall** (163 vs 165). It also produces 10 decoy hits at 10 bits where
`CRN_128` produces none.

**Conclusion: `crn_v1.0` is not used.** The CRN N-terminal domain (LFLAK/DWL) is
genuinely conserved, so a single well-built HMM already finds essentially every
CRN. There is no headroom for iteration to exploit; widening the profiles only
admits background. `models.yaml` points CRN at `128_CRN_model.hmm` with
`iterate: false`. `crn_v1.0` is retained in `models/` as the evidence for this
finding, not as a production library.

A prediction that failed, recorded because it cost a build cycle: CRN clusters
far better than RXLR (83% seed coverage at c=0.50 against 37%), and that was
taken as evidence the loop would suit it. Clusterability does not imply
headroom. The baseline's recall is what decides whether iteration can help.

---

## Open

- `min_gate_rate` is `null` for both builds. Ceilings measured at 79.0% (RXLR,
  `R.LR`) and 67.8% (CRN, `L.LFLAK`); the shipped 0.80 default was unreachable
  for both and aborted the first RXLR build at iteration 1. Set a floor from the
  observed per-round `gate_rate` before the production build.
- ~~`twoloop/motifs.py` supports one motif per class, measured from residue 1.~~
  **Done in 0.8.0.** `motifs.py` now takes a chain of elements with
  `anchor: start | cleavage | after:<name>`, `within`, `required` and
  `require_anchor`; `inflate()` takes a `cleavage` map (a `DECOY|` sequence
  inherits its parent's cleavage position, or the drift guard would read zero
  for every anchored class); `build` refuses to run a cleavage-anchored class
  without SignalP output rather than gating on an anchor that never resolves.
  dEER and HVLVVVP are now expressible and are configured `required: false` —
  reported in the motif column as `yes(+dEER)`, gating nothing, because neither
  has been measured for enrichment here. **Consequence: the recruitment rule has
  changed, so `rxlr_v1.2` is not reproducible from the 0.8.0 `models.yaml`.
  Rebuild as `rxlr_v1.3` and keep v1.2 — the comparison is a result.**
- CRN is deliberately **not** cleavage-anchored. CRN secretion is
  non-classical and a signal peptide is often absent or unpredicted, so
  anchoring would discard most real CRNs. The same change that helps RXLR most
  would hurt CRN most; that asymmetry is itself worth a sentence in the paper.
- `hmmbuild` stamps a `DATE` line, so a library's sha256 is a tamper-check, not
  a build-reproducibility check. See TWOLOOP.md.
- WY is untested: no seed set exists on the server, and it has no string motif.
  `iterate: false` on the in-house `WY_domain.hmm` until both are resolved.
- The class-discovery outer loop — inflate until no novel *class* appears — is
  not implemented. Only per-class recruitment converges today.
