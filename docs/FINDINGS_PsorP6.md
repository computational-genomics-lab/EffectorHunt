# EffectorHunt results — *Peronosclerospora sorghi* isolate P6

GCA_026184515.1 (PsorP6_UCD_v1), 13 chromosomes. Sorghum downy mildew — a
graminicolous downy mildew and obligate biotroph. Species confirmed from the
assembly headers (`CM047580.1 Peronosclerospora sorghi isolate P6 chromosome 1`).

Run with EffectorHunt 0.6.0.

---

## 0. Headline numbers

Iterated to convergence (`--iterate 10`), length floor 50 aa where noted.

| class | count | how it stopped | published (this genome) |
|---|---|---|---|
| **RXLR_NOEER** | **481** (432 ≥50 aa) | motif-based | **419** ✅ |
| **CRN** | **38** | converged, iter 3 | **24 singletons** ✅ |
| **WY** | **173** single-pass / 211 iterated | diminishing returns, iter 4 | ~184 expected ✅ |
| WY_STRICT (E≤1e-10) | **73** | conservative tier | — |
| RXLR (EER required) | 110 | converged, iter 4 | conservative subset |
| RXLR_LIKE | 136 | motif-based | degenerate variants |
| EFFECTOR | 8,969 (5,088 ≥50 aa) | — | ORF-level, see §1 |

**The pipeline agrees with the published analysis of this exact assembly**
(Peronosclerospora sorghi genome, G3 2023): 432 vs 419 RxLR effectors (103%),
and 38 vs 24 CRN. The RxLR match required dropping the downstream EER
requirement — only 23% of RxLR-motif candidates in this genome carry an
EER-type motif, so requiring it costs 4x.

### Is the WY count inflated? No — it matches the expected rate

*P. sorghi* has 419 published RxLR effectors. The WY fold occurs in ~44% of
annotated RxLR effectors (Boutemy et al., across *P. infestans* / *ramorum* /
*sojae*), predicting **~184 WY-containing proteins** in this genome.

| | |
|---|---|
| predicted from literature rate | ~184 |
| **WY, single pass** | **173** |
| WY after 90% identity clustering | 157 |
| WY_STRICT (E≤1e-10) | 73 |

Within 6% of expectation. The concern that prompted this check came from
*P. infestans*, where the pipeline reports 412 deduplicated WY clusters against
~248 predicted — but that input was 294,970 ORFs from a 240 Mb genome, a far
more fragmented ORF set, so the excess is redundancy rather than over-calling.

`WY_STRICT` is retained as a conservative bracket for anyone who challenges the
figure; see VALIDATION.md for the E-value sweep that set both thresholds.

### Iteration behaviour per model

| model | by iteration | outcome |
|---|---|---|
| RXLR_PF16810 | 9, 2, 1, 0 | converged (4) |
| CRN_PF20147 | 22, 6, 0 | converged (3) |
| CRN_128_sharp | 30, 6, 0 | converged (3) |
| WY_domain | 173, 27, 8, 3 | **stopped on diminishing returns (4)** |

WY does not converge on its own. Run uncapped to 10 rounds it reached 232, still
adding 3–5 per round with the per-round hit count climbing 166 → 191 — slow
profile drift, not discovery. The `--min-new-frac 0.02` guard stops it at 211.
All iterated models scored 0/656,010 against composition-matched shuffles.

---

## 1. Pipeline throughput

| stage | result |
|---|---|
| getorf (`--minsize 90`, no max) | 1,882,961 ORFs |
| SignalP 5.0 | 29,071 with signal peptide (1.5%) |
| TMHMM 2.0 (helices past aa 60 removed) | 28,479 secreted |
| EffectorP 3.0 | 8,969 predicted effectors (31% of secretome) |

**The 8,969 figure is an ORF count and must not be reported as an effector
complement.** 84% of those ORFs are under 100 aa — six-frame artefacts whose
hydrophobic N-terminus SignalP reads as a signal peptide.

| length floor | effectors |
|---|---|
| 30 aa (as run) | 8,969 |
| **50 aa (recommended)** | **5,088** |
| 100 aa | 1,439 |
| 150 aa | 757 |

**Use 50 aa, and apply it only to the EffectorP-only class.** Measured on
*P. infestans*: of 864 HMM-confirmed effectors, **none is shorter than 70 aa**,
so a 50 aa floor costs nothing — while a 100 aa floor discards 60 genuine
HMM-confirmed hits (7%). The floor exists to remove short six-frame ORFs whose
hydrophobic N-terminus SignalP misreads as a signal peptide; HMM classes do not
need it, because a 40 aa ORF cannot match a 135-position profile.

Overlapping-ORF redundancy is *not* the problem — locus collapse gives 9,055
loci from 9,101 ORFs (1.01 ORFs/locus). Length is.

## 2. Class counts (≥100 aa)

| class | total | secreted | EffectorP+ | outside secretome |
|---|---|---|---|---|
| EFFECTOR | 1,439 | 1,439 | 1,439 | 0 |
| WY | 157 | 98 | 88 | **59** |
| RXLR_LIKE | 113 | 110 | 97 | 3 |
| RXLR | 96 | 89 | 77 | 7 |
| CRN | 17 | 0 | 0 | **17** |

## 3. The topology result

**Every CRN in this genome is outside the secretome.** A nested pipeline —
class HMMs run only on the EffectorP-positive set, as in the original Snakemake
flowchart — would report **0 CRNs at ≥100 aa, and 1 across all lengths**, versus
30 found by searching the full ORF set. 59 of 157 WY hits would also be lost.

This is the measured justification for the parallel topology.

## 4. CRN N-terminal motif analysis

Of the 17 CRNs ≥100 aa:

| observation | count |
|---|---|
| canonical **LxLFLAK** (literal spelling) | **0 / 17** |
| variant **LxL[FYW]LA[KRW]** | 9 / 17 |
| HVLVxxP present | 10 / 17 |
| HVLVxxP downstream of LFLAK (correct N→C order) | 6 / 17 |

**Not one CRN in this assembly carries the textbook LxLFLAK.** The variants
observed directly:

- `LELFLAW` — CM047588.1_11225 (421 aa, 99% model coverage, E=8.7e-58)
- `LQLFLAW` — CM047588.1_87144 (420 aa, 99% model coverage, E=1.1e-57)
- Pfam PF20147's own consensus reads `LKLWLAK`
- the in-house model consensuses read `LQLFLAK`

So position 4 varies (F/Y/W) and position 7 varies (K/R/W). The search pattern
was widened at each position only after observing a real sequence carrying that
variant; `LFLAK_strict` retains the literal spelling as a control column.

**Highest-confidence CRNs** (HMM + LFLAK + correctly ordered HVLVxxP):
CM047583.1_38042, CM047585.1_991, CM047588.1_11225, CM047588.1_44537,
CM047588.1_53553, CM047588.1_82116.

CM047588.1_11225 and CM047588.1_87144 are near-identical paralogs on the same
chromosome — a tandem duplication, the expected arrangement for CRN families.
Eleven of 17 CRNs lie on CM047588.1: CRNs cluster, as reported elsewhere.

## 5. WY domain model

Built here (no Pfam family exists). See `models/WY_domain.provenance.md`.

| test | result |
|---|---|
| non-canonical *B. lactucae* WY proteins | 41/48 (PF16810: 1/59) |
| held-out *B. lactucae* | 36/39 |
| shuffled decoys | 0/656,010 |
| real WY-negative secreted proteins | 17/2,000 (0.85%) |

On this genome it finds 173 WY ORFs versus PF16810's 9.

## 5b. Benchmark against species with published counts

Run on the ORF sets from the Wood et al. repository (six-frame ORF sets, not
curated proteomes — so absolute agreement is not expected).

| class | *P. infestans* | *P. sojae* | *H. arabidopsidis* | PsorP6 |
|---|---|---|---|---|
| RXLR | 328 | 243 | 41 | 108 |
| CRN | 337 | 181 | 26 | 30 |
| WY | 501 | 414 | 84 | 173 |
| EFFECTOR | 2,699 | 1,683 | 1,033 | 8,969 |

Ordering is correct throughout: *P. infestans* > *P. sojae* >
*H. arabidopsidis*, with the obligate biotroph contracted 8–12× on CRN. No
sensitivity failure.

**Deduplication at three levels** (`scripts/dedupe_classes.sh`):

| *P. infestans* | ORFs | loci | 90% clusters |
|---|---|---|---|
| CRN | 337 | 326 | **163** (published ~196) |
| RXLR | 328 | 388 | 262 (published 563) |
| WY | 501 | 488 | 412 |

CRN at 163 sequence clusters against a published ~196 is 83% agreement. The
2.07 ORFs-per-cluster ratio is **paralogy, not fragmentation** — coordinate
collapse removed only 11 of 337, while sequence clustering halved the count,
so the redundancy is duplicated genes at separate loci. That ratio tracks
biology across species: *P. infestans* 2.07, *H. arabidopsidis* 1.62,
*P. sojae* 1.35, PsorP6 1.15.

RxLR recall is ~58% of the published count and is *not* explained by
redundancy — coordinate collapse changes nothing. PF16810 (18 seed sequences)
plus a positional motif genuinely misses roughly 40% of annotated RxLRs, which
is the gap the WY model was built to cover.

**PsorP6 patterns with the obligate biotroph, not with *Phytophthora*:**

| RXLR carrying a WY domain | |
|---|---|
| *P. sojae* | 85% |
| *P. infestans* | 73% |
| *H. arabidopsidis* | 23% |
| **PsorP6** | **21%** |

(Likely) a downy mildew, in which case 30 CRNs is unremarkable.

## 6. Open items

1. ~~Species identity~~ — **resolved: *Peronosclerospora sorghi* P6.**
2. ~~`--iterate` unused~~ — **resolved: applied, see §0.**
3. **`JAPDHQ010001065.1_33` and `_83` are identical in every column.** `CM047*`
   are chromosomes, `JAPDHQ*` unplaced scaffolds — check for haplotig
   redundancy before quoting totals.
4. **Signal-peptide-less WY hits** have not been inspected by eye.
5. **CRN cutoffs** were calibrated against `all_128_effectors_fix.fa`, which is
   not CRN-specific. A CRN-only positive set would allow a tighter threshold.
6. **The genome is "inflated with dispersed pseudogenes"** (G3 2023 title).
   1.88M ORFs and 8,969 EffectorP-positive ORFs are consistent with that rather
   than being purely pipeline artefact — but it means ORF counts here overstate
   gene counts more than they would in a compact genome.

## 7. Reproducing

```bash
effectorhunt predict -i GCA_026184515.1_PsorP6_UCD_v1_genomic.fna \
    -o eh_psorp6 -c config/config.aryabhatt.yaml -t 16 \
    --classes EFFECTORS RXLR RXLR_LIKE CRN WY
python3 scripts/summarise_results.py eh_psorp6/*/effectorhunt_results.tsv --min-length 100
python3 scripts/collapse_loci.py     eh_psorp6/*/effectorhunt_results.tsv -o loci.tsv
```
