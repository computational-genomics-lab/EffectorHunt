# Exact McNemar tests on the 4,332-sequence benchmark

Regenerated 2026-12-30 against the **shipped (post-retrain) call lists**. The previous
contents of this directory were produced before the 2026-09-28 WY retrain and reported
EffectorHunt at 159/212 — the figure recorded in `data/superseded/README.md` as the
pre-retrain Table 2 value. They disagreed with the manuscript; these do not.

Every file is written by the shipped harness, one invocation each:

```bash
python3 -m effectorhunt.twoloop bench-mcnemar \
  --a <A.ids> --b <B.ids> --truth <truth.ids> > <out>.json
```

| file | A | B | truth |
|---|---|---|---|
| `eh_vs_effectoro.json` | `predictions/eh212_rxlrwy.ids` | `predictions/effectoro212.ids` | `pos212.ids` |
| `eh_vs_effectorp.json` | `predictions/eh212_rxlrwy.ids` | `predictions/effectorp212.ids` | `pos212.ids` |
| `eh_vs_effectr_hmm.json` | `predictions/eh212_rxlrwy.ids` | `predictions/effectr/RxLR_hmm.ids` | `pos212.ids` |
| `eh_vs_effectr_regex.json` | `predictions/eh212_rxlrwy.ids` | `predictions/effectr/RxLR_regex.ids` | `pos212.ids` |
| `ehstrict_vs_effectr_hmm.json` | `predictions/eh212_strict.ids` | `predictions/effectr/RxLR_hmm.ids` | `pos212.ids` |
| `ehstrict_vs_effectr_regex.json` | `predictions/eh212_strict.ids` | `predictions/effectr/RxLR_regex.ids` | `pos212.ids` |
| `clean_eh_vs_effectoro.json` | `predictions/eh212_rxlrwy.ids` | `predictions/effectoro212.ids` | `pos212_clean.ids` |
| `clean_eh_vs_effectorp.json` | `predictions/eh212_rxlrwy.ids` | `predictions/effectorp212.ids` | `pos212_clean.ids` |
| `clean_eh_vs_effectr_hmm.json` | `predictions/eh212_rxlrwy.ids` | `predictions/effectr/RxLR_hmm.ids` | `pos212_clean.ids` |

`eh212_rxlrwy.ids` is the RxLR family ∪ WY union reported as EffectorHunt's row in Table 2.
`eh212_strict.ids` is the canonical RXLR class used for the like-for-like comparison against
effectR's regex arm.

## What these reproduce

| manuscript | file | p |
|---|---|---|
| EH vs EffectorO, 3.4 × 10⁻⁶ | `eh_vs_effectoro.json` | 3.39e-06 |
| EH vs EffectorP 3.0, 3.6 × 10⁻⁵ | `eh_vs_effectorp.json` | 3.59e-05 |
| EH vs effectR HMM stage, 6.9 × 10⁻⁷ | `eh_vs_effectr_hmm.json` | 6.92e-07 |
| EH vs effectR regex alone, 9.7 × 10⁻²³ | `eh_vs_effectr_regex.json` | 9.67e-23 |
| canonical RXLR vs effectR regex, 3.6 × 10⁻⁵ | `ehstrict_vs_effectr_regex.json` | 3.59e-05 |

`data/benchmark_stats.tsv` carries the same three headline values, derived independently by
`scripts/benchmark_stats.py` from the same call lists. The two agree.

## On the `warning` key

Each file carries:

> *"no threshold given, so this compares EVERY reported hit at the search's permissive
> E-value, not the operating point. Pass --threshold."*

**That warning does not apply here.** `bench-mcnemar` emits it whenever `--threshold` is
absent, because its usual input is an `hmmsearch --tblout` file, where omitting a threshold
means comparing at the sweep's permissive E-value instead of the shipped one. The inputs
above are not tblout files — they are final, already-thresholded per-tool call lists, one
ID per line. There is no score column to threshold and nothing to pass. The two comparators
have no bit scores at all.

The pre-2026-12-30 contents of this directory are the case the warning was written for, and
are the reason it is being spelled out here rather than left for the next reader to work out.
