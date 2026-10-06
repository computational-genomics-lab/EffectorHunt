#!/usr/bin/env python3
"""apply_iteration_edits.py IN.md OUT.md

Closes three manuscript gaps found on 6 Oct 2026:
  1. Implementation: adds "A model library built once, then frozen" (Loop 1).
  2. Results: adds "Iterative recruitment does not improve the models" (Sept ablation + 6 Oct test).
  3. Discussion: adds a fourth practice; Fig. 2 legend rewritten for the two-loop figure.
Every edit is anchored on existing text; the script stops and names any anchor it cannot find,
so it can be pointed at the BMC markdown or at the source manuscript before a rebuild.
"""
import re, sys

LOOP1 = """## A model library built once, then frozen

Model building is separated from classification. In-house models are built
offline from curated seed sequences, aligned with MAFFT [@katoh2013] and
converted to profiles with `hmmbuild`, then frozen in a versioned registry
(`models/`, `models.yaml`) that classification reads but never modifies. Each
entry records the model's threshold and the calibration data supporting it. The
WY model was refined iteratively, but only within its curated training set: the
current profile re-searched the 928 training sequences and was rebuilt, and the
round released was fixed before evaluation. No sequence outside a curated
training set entered any shipped model.

The build tool can also recruit sequences from an unlabelled pool. A hit is
recruited only if it also carries the class motif, and building stops when a
round adds no recruits or when fewer than half of its hits pass this motif gate.
Classification offers the same idea per genome as `--iterate N` (off by
default), guarded by a separate inclusion threshold, a growth cap and a
diminishing-returns stop. Neither is used for any result reported here; both
were tested and rejected (see "Iterative recruitment does not improve the
models").

"""

RESULTS = """## Iterative recruitment does not improve the models

We tested whether rebuilding profiles from their own hits, and iterating until
a round finds nothing new, recovers more effectors. It does not, either when
the model library is built or when a genome is classified.

**Library building.** For an in-house RxLR library, motif-gated recruitment
converged after two rounds (652 → 707 members, 55 recruits) and left recall
unchanged on a 41,480-sequence cross-genus target: 4.3% against 4.2% for the
seeds alone at the zero-decoy operating point (18 bits), with identical
enrichment (10.3×). Recruiting from a four-species pool of 82,826 proteins
tripped the gate-rate floor (0.41) and gave a library with 3.7× lower
enrichment. Without the motif gate the library grew from 652 to 36,273 members
in 15 rounds without converging, by which point 43.8% of the pool was called
RxLR. Pfam PF16810 outperformed every in-house library (42 of 42 correct calls
at 12.5 bits, against 89 of 350), and no in-house RxLR library is shipped.

**Per-genome iteration.** Each shipped model was iterated to convergence in
three ways: rebuilding from the previous round's hits at E ≤ 10⁻¹⁰ with the
default guards, the same without guards, and rebuilding from every hit found
so far. The test used the 4,332-sequence benchmark and all 1,882,961
*P. sorghi* ORFs, with pass criteria fixed beforehand, and was run with a
stand-alone HMMER script distributed with the software so that it does not
depend on the `--iterate` implementation. With the default rebuild, WY gained
2 of 212 benchmark effectors (exact McNemar p = 0.50) and no other model gained
any. Rebuilding from every hit raised WY to 120 of 212 with no decoys, but the
gain came from rebuilding on the benchmark itself, the same circularity noted
for effectR's `hmm.search` above. A model iterated on the 129
*H. arabidopsidis* effectors (+20 within that set, p = 1.9 × 10⁻⁶) recovered 5
of 83 unseen *P. viticola* effectors, against 10 for the shipped model
(p = 0.125). On *P. sorghi*, hits added by iteration carried independent
support (a signal peptide, an EffectorP call or a motif rule) in 6 of 36 cases
(16.7%), against 220 of 376 (58.5%) for single-pass hits (one-sided Fisher
p = 1.0 × 10⁻⁶). Rebuilding from every hit, PF16810 grew from 126 to 33,526
hits over 30 rounds without converging, and 2.2% of the added hits were
supported, close to the 1.5% of all ORFs. All reported runs are therefore
single-pass.

"""

DISCUSSION = """**Profile iteration should be judged on held-out sequences.** Rebuilding the
WY profile from its own hits raised benchmark recall from 31% to 57%, yet on a
genus the loop never saw it recovered 5 effectors where the shipped model
recovers 10. A gain measured on the sequences that
rebuilt a model is not evidence of sensitivity, which is why EffectorHunt
confines iteration to curated training data and ships frozen models.

"""

FIG2 = ("**Fig. 2** **Pipeline design.** Loop 1 builds each in-house profile HMM once from curated "
        "seeds; sequences recruited from a pool are admitted only if they carry the class motif. Each "
        "model's threshold is calibrated on held-out species, decoys and background, or marked "
        "uncalibrated, and the model is frozen in the library. Loop 2 classifies each genome in three "
        "resumable, manifest-tracked stages using the frozen library, so changing a classification "
        "threshold re-runs only stage 3. Class models search all ORFs, not just the secretome; "
        "`--strict` restores the nested design.")


def main(src, dst):
    s = open(src, encoding='utf-8').read()
    if '## Iterative recruitment does not improve the models' in s or 'Iterative recruitment does not improve the models\n' in s:
        sys.exit('!! edits already applied')
    done, warn = [], []

    def heading(title):
        # tolerant: any level, optional section number ("4.5 ", "4.5. ")
        return re.search(r'^(#+)[ \t]*(?:\d+(?:\.\d+)*\.?[ \t]+)?' + re.escape(title) + r'[ \t]*$', s, flags=re.M)

    def insert_before_heading(title, text, label, level_from=None):
        nonlocal s
        m = heading(title)
        if not m:
            sys.exit(f'!! heading not found for {label}: "{title}"')
        lvl = (heading(level_from).group(1) if level_from and heading(level_from) else '##')
        text = re.sub(r'^## ', lvl + ' ', text, count=1)
        s = s[:m.start()] + text + s[m.start():]
        done.append(label)

    insert_before_heading('Results', LOOP1, 'Implementation: Loop 1 subsection (before Results)',
                          level_from='Database-size-independent thresholds')
    insert_before_heading('Application to eight genomes', RESULTS, 'Results: iteration subsection',
                          level_from='Application to eight genomes')

    m = re.search(r'^\*\*Limitations\.\*\*', s, flags=re.M)
    if not m:
        sys.exit('!! anchor not found: paragraph starting "**Limitations.**"')
    s = s[:m.start()] + DISCUSSION + s[m.start():]; done.append('Discussion: fourth practice (before Limitations)')

    s, n = re.subn(r'Three practices follow from the\s+results above', 'Four practices follow from the\nresults above', s)
    (done if n == 1 else warn).append('Discussion: "Three practices" -> "Four practices"')

    s, n = re.subn(r'^\*\*Fig(?:ure|\.)? ?2\*\*.*$', lambda m: FIG2, s, count=1, flags=re.M)
    (done if n == 1 else warn).append('Fig. 2 legend rewritten for the two-loop figure')

    open(dst, 'w', encoding='utf-8').write(s)
    print('\n'.join('applied: ' + d for d in done))
    print('\n'.join('NOT FOUND (edit by hand): ' + w for w in warn))
    words = len(re.findall(r'\w+', LOOP1 + RESULTS + DISCUSSION))
    print(f'about {words} words added; wrote {dst}')


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
