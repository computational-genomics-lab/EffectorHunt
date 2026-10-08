#!/usr/bin/env python3
"""iterate_convergence.py - iterate one EffectorHunt profile HMM until no new hits appear.

Tests the idea "keep iterating, add what each round finds, stop when nothing new is found",
and measures what the added sequences are. It runs HMMER directly, so the result does not
depend on how `--iterate` is wired inside EffectorHunt.

Round 1 searches with the shipped model; that is exactly the single-pass result. Each later
round rebuilds the profile from the previous round's included hits (hmmsearch -A, then
hmmbuild --hand, which keeps the model's match columns) and searches again. Every round uses
the model's shipped reporting threshold.

Stops when:
  converged         - a round adds no new hits (the stop rule you asked for)
  max rounds        - --max-rounds reached without converging (runaway signal)
  growth cap        - hits > max-growth x round-1 hits      (--guards on only)
  diminishing       - new hits / hits < min-new-frac        (--guards on only)
  gate floor        - motif gate passes < min-gate-rate     (--gate-regex with --guards on)
  empty             - nothing left to rebuild from

Labels (optional): --pos/--decoy/--bg take FASTA or ID-list files. With them it reports TP,
decoy and background per round, an exact McNemar test of final vs round 1 on the positives,
and the pre-registered criteria. --corroborate takes IDs with independent evidence (SignalP,
EffectorP or a motif rule from the master table) for genome runs, where no truth exists.
--streme runs STREME on each round's new recruits against round-1 hits: the "does each
round bring a new motif" question.

Outputs in --out: rounds.tsv, recruits.tsv, summary.json, report.md, round_XX/ work files.
Requires HMMER 3.x on PATH (hmmsearch, hmmbuild); STREME (MEME suite) only for --streme.
"""
import argparse, json, math, os, re, shutil, subprocess, sys, time

# ---------------------------------------------------------------- helpers

def die(msg):
    sys.exit(f'!! {msg}')


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('>'):
                if name is not None:
                    seqs[name] = ''.join(buf)
                name, buf = line[1:].split()[0], []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = ''.join(buf)
    return seqs


def read_ids(path):
    """FASTA headers or one ID per line (first whitespace token)."""
    if path is None:
        return None
    with open(path) as fh:
        first = fh.read(1)
    if first == '>':
        return set(read_fasta(path))
    with open(path) as fh:
        return {l.split()[0] for l in fh if l.strip() and not l.startswith('#')}


def write_fasta(path, ids, seqs):
    with open(path, 'w') as fh:
        for i in sorted(ids):
            if i in seqs:
                fh.write(f'>{i}\n{seqs[i]}\n')


def run(cmd, log):
    with open(log, 'a') as lf:
        lf.write('$ ' + ' '.join(cmd) + '\n')
        r = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
    if r.returncode:
        die(f'command failed ({r.returncode}): {" ".join(cmd)}  -- see {log}')


def parse_tbl(path):
    """hmmsearch --tblout -> {target: (full E-value, full bit score)}"""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split()
            if len(f) >= 6:
                e, s = float(f[4]), float(f[5])
                if f[0] not in out or s > out[f[0]][1]:
                    out[f[0]] = (e, s)
    return out


COORD = re.compile(r'^(.*)/\d+-\d+$')


def base_id(name):
    m = COORD.match(name)
    return m.group(1) if m else name


def filter_stockholm(src, dst, keep):
    """Keep only rows whose sequence (minus /start-end) is in `keep`. Returns rows kept."""
    kept = set()
    with open(src) as fi, open(dst, 'w') as fo:
        for line in fi:
            s = line.rstrip('\n')
            if not s or s.startswith('# STOCKHOLM') or s == '//' or s.startswith('#=GC') or s.startswith('#=GF'):
                fo.write(line)
                continue
            if s.startswith('#=GS') or s.startswith('#=GR'):
                if base_id(s.split()[1]) in keep:
                    fo.write(line)
                continue
            if s.startswith('#'):
                fo.write(line)
                continue
            nm = s.split()[0]
            if base_id(nm) in keep:
                fo.write(line)
                kept.add(nm)
    return len(kept)


def mcnemar_exact(b, c):
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    p = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2 * p)


def fisher_less(a, b, c, d):
    """One-sided Fisher: is a/(a+b) lower than c/(c+d)?  P(X <= a)."""
    r1, r2, c1, n = a + b, c + d, a + c, a + b + c + d
    lo = max(0, c1 - r2)
    denom = math.comb(n, c1)
    return sum(math.comb(r1, x) * math.comb(r2, c1 - x) for x in range(lo, a + 1)) / denom


def gate_pass(seq, rx, window):
    region = seq[:window] if window else seq
    return rx.search(region) is not None


def streme_motifs(work, new_fa, ctrl_fa, log):
    """STREME on this round's new recruits vs round-1 hits. None if STREME is not installed."""
    exe = shutil.which('streme')
    if not exe:
        return None
    outd = os.path.join(work, 'streme')
    run([exe, '--p', new_fa, '--n', ctrl_fa, '--protein', '--nmotifs', '5', '--oc', outd, '--verbosity', '1'], log)
    txt, motifs, cur = os.path.join(outd, 'streme.txt'), [], None
    if os.path.exists(txt):
        for line in open(txt):
            m = re.match(r'^MOTIF\s+(\S+)', line)
            if m:
                cur = {'motif': m.group(1), 'E': None}
                motifs.append(cur)
            m = re.search(r'letter-probability matrix:.*?\b[EPS]=\s*(\S+)', line)
            if m and cur is not None:
                try:
                    cur['E'] = float(m.group(1))
                except ValueError:
                    pass
    return motifs


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--hmm', required=True, help='shipped model (round-1 profile)')
    ap.add_argument('--target', required=True, help='FASTA to search (benchmark or genome ORFs)')
    ap.add_argument('--out', required=True)
    thr = ap.add_mutually_exclusive_group(required=True)
    thr.add_argument('--T', type=float, help='bit-score threshold (-T)')
    thr.add_argument('--E', type=float, help='E-value threshold (-E)')
    thr.add_argument('--cut-ga', action='store_true', help='Pfam gathering threshold (round 1 only; later rounds use the round-1 GA bit score as -T)')
    ap.add_argument('--Z', type=float, help='fixed database size for E-values (-Z)')
    ap.add_argument('--incE', type=float, default=1e-10, help='inclusion E-value: what may rebuild the model (default 1e-10)')
    ap.add_argument('--inc-at-threshold', action='store_true',
                    help='every reported hit may rebuild the model (most generous inclusion)')
    ap.add_argument('--cumulative', action='store_true',
                    help='rebuild from ALL sequences included in any round so far (the "inflate the dataset" mode), '
                         'realigned to the current model with hmmalign, instead of the last round only')
    ap.add_argument('--seed-faa', help='curated seed/training sequences added to every rebuild, so the model '
                                       'never forgets where it started (e.g. the model\'s own training set)')
    ap.add_argument('--max-rounds', type=int, default=30)
    ap.add_argument('--guards', choices=['on', 'off'], default='on')
    ap.add_argument('--max-growth', type=float, default=2.0)
    ap.add_argument('--min-new-frac', type=float, default=0.02)
    ap.add_argument('--min-gate-rate', type=float, default=0.50)
    ap.add_argument('--gate-regex', help='Loop-1 style motif gate: only matching hits rebuild the model, e.g. "R.LR"')
    ap.add_argument('--gate-window', type=int, default=0, help='search the gate motif in the first N residues (0 = whole sequence)')
    ap.add_argument('--pos'); ap.add_argument('--decoy'); ap.add_argument('--bg')
    ap.add_argument('--corroborate', help='IDs with independent (non-HMM) evidence, for genome runs')
    ap.add_argument('--streme', action='store_true', help='run STREME on each round\'s new recruits vs round-1 hits')
    ap.add_argument('--cpu', type=int, default=4)
    ap.add_argument('--name', help='label for the report (default: HMM file name)')
    a = ap.parse_args()

    for exe in ('hmmsearch', 'hmmbuild', 'hmmalign'):
        if not shutil.which(exe):
            die(f'{exe} not on PATH')
    for p in (a.hmm, a.target):
        if not os.path.exists(p):
            die(f'missing file: {p}')

    os.makedirs(a.out, exist_ok=True)
    log = os.path.join(a.out, 'commands.log')
    open(log, 'w').close()
    name = a.name or os.path.basename(a.hmm).rsplit('.', 1)[0]
    seqs = read_fasta(a.target)
    if not seqs:
        die('target FASTA is empty')
    pos, dec, bg, cor = (read_ids(x) for x in (a.pos, a.decoy, a.bg, a.corroborate))
    for lab, s in (('pos', pos), ('decoy', dec), ('bg', bg)):
        if s is not None and not (s & set(seqs)):
            die(f'none of the --{lab} IDs occur in the target; check ID formats')
    gate_rx = re.compile(a.gate_regex) if a.gate_regex else None
    guards = a.guards == 'on'

    def label(ids):
        d = {'n': len(ids)}
        if pos is not None: d['tp'] = len(ids & pos)
        if dec is not None: d['decoy'] = len(ids & dec)
        if bg is not None: d['bg'] = len(ids & bg)
        if pos is not None or dec is not None or bg is not None:
            known = (pos or set()) | (dec or set()) | (bg or set())
            d['unlabelled'] = len(ids - known)
        if cor is not None: d['corroborated'] = len(ids & cor)
        return d

    model = a.hmm
    thr_args = (['-T', str(a.T)] if a.T is not None else ['-E', str(a.E)] if a.E is not None else ['--cut_ga'])
    if a.Z:
        thr_args += ['-Z', str(a.Z)]
    first_seen, best, cum_gated = {}, {}, set()
    seed_seqs = read_fasta(a.seed_faa) if a.seed_faa else {}
    rounds, union, r1_hits, prev_hits = [], set(), set(), set()
    stop, t0 = 'max rounds (not converged)', time.time()

    for k in range(1, a.max_rounds + 1):
        work = os.path.join(a.out, f'round_{k:02d}')
        os.makedirs(work, exist_ok=True)
        tbl, sto = os.path.join(work, 'hits.tbl'), os.path.join(work, 'included.sto')
        # --cut_ga also sets inclusion, and HMMER refuses --incE alongside it; the inclusion E-value
        # is applied below in Python in every round, so the rebuild set is identical either way.
        inc_args = [] if '--cut_ga' in thr_args else ['--incE', str(a.incE), '--incdomE', str(a.incE)]
        run(['hmmsearch', '--cpu', str(a.cpu), '--noali', '-o', os.devnull, '--tblout', tbl, '-A', sto]
            + inc_args + thr_args + [model, a.target], log)
        hits = parse_tbl(tbl)
        H = set(hits)
        if k == 1 and a.cut_ga:
            # later rounds rebuild the model, which has no GA line: carry round-1's lowest passing score
            ga = min((s for _, s in hits.values()), default=None)
            if ga is None:
                stop = 'empty'
                rounds.append({'round': 1, **label(set()), 'new': 0, 'lost': 0})
                break
            thr_args = ['-T', f'{ga:.2f}'] + (['-Z', str(a.Z)] if a.Z else [])
        for i, (e, s) in hits.items():
            first_seen.setdefault(i, k)
            best.setdefault(i, {})[k] = s
        new, lost = H - union, prev_hits - H
        union |= H
        if k == 1:
            r1_hits = set(H)
        incl = set(hits) if a.inc_at_threshold else {i for i, (e, s) in hits.items() if e <= a.incE}
        if gate_rx is not None:
            gated = {i for i in incl if gate_pass(seqs.get(i, ''), gate_rx, a.gate_window)}
            gate_rate = len(gated) / len(incl) if incl else 0.0
        else:
            gated, gate_rate = incl, None
        row = {'round': k, **label(H), 'new': len(new), 'lost': len(lost),
               'new_' + 'labels': label(new), 'included': len(incl), 'rebuild_from': len(gated),
               'gate_rate': None if gate_rate is None else round(gate_rate, 4),
               'cum': label(union), 'secs': round(time.time() - t0, 1)}
        if a.streme and k >= 2 and len(new) >= 5 and r1_hits:
            nf, cf = os.path.join(work, 'new.faa'), os.path.join(work, 'round1.faa')
            write_fasta(nf, new, seqs); write_fasta(cf, r1_hits, seqs)
            row['streme'] = streme_motifs(work, nf, cf, log)
        rounds.append(row)
        print(f'[{name}] round {k}: hits {len(H)}  new {len(new)}  lost {len(lost)}  '
              f'rebuild-from {len(gated)}' + (f'  gate {gate_rate:.2f}' if gate_rate is not None else ''), flush=True)
        prev_hits = H

        # ---- stop rules (checked from round 2: round 1 is the single-pass baseline)
        if k >= 2 and not new:
            stop = 'converged'; break
        if guards and k >= 2:
            if r1_hits and len(H) > a.max_growth * len(r1_hits):
                stop = f'growth cap (> {a.max_growth}x round 1)'; break
            if H and len(new) / len(H) < a.min_new_frac:
                stop = f'diminishing returns (new < {a.min_new_frac:.0%})'; break
        if guards and gate_rate is not None and gate_rate < a.min_gate_rate:
            stop = f'gate floor ({gate_rate:.2f} < {a.min_gate_rate})'; break
        if not gated:
            stop = 'empty (nothing passes inclusion/gate)'; break
        if k == a.max_rounds:
            break
        # ---- rebuild for the next round
        nxt = os.path.join(work, 'next.hmm')
        cum_gated |= gated
        sto_use = os.path.join(work, 'rebuild.sto')
        if a.cumulative or a.seed_faa or a.inc_at_threshold:
            # realign the rebuild set to the current model (hmmalign keeps the RF match columns)
            rb_ids = cum_gated if a.cumulative else gated
            rb_fa = os.path.join(work, 'rebuild.faa')
            write_fasta(rb_fa, rb_ids, seqs)
            if seed_seqs:
                with open(rb_fa, 'a') as fh:
                    for sid, sq in seed_seqs.items():
                        fh.write(f'>seed|{sid}\n{sq}\n')
            run(['hmmalign', '--amino', '--trim', '-o', sto_use, model, rb_fa], log)
            row['rebuild_from'] = len(rb_ids) + len(seed_seqs)
        elif filter_stockholm(sto, sto_use, gated) == 0:
            stop = 'empty (nothing left to rebuild from)'; break
        run(['hmmbuild', '--amino', '--hand', '-n', f'{name}_r{k + 1}', nxt, sto_use], log)
        model = nxt

    # ---------------------------------------------------------- summarise
    added = union - r1_hits
    summ = {'model': name, 'hmm': a.hmm, 'target': a.target, 'n_target': len(seqs),
            'threshold': ' '.join(thr_args), 'incE': a.incE, 'guards': a.guards,
            'gate': a.gate_regex, 'cumulative': a.cumulative, 'inc_at_threshold': a.inc_at_threshold,
            'seed_faa': a.seed_faa, 'rounds_run': len(rounds), 'stop': stop,
            'round1': label(r1_hits), 'final_union': label(union), 'added_after_round1': label(added),
            'runtime_s': round(time.time() - t0, 1)}
    crit = {}
    if pos is not None:
        b = len((union - r1_hits) & pos)            # positives found only after iterating
        c = len((r1_hits - union) & pos)            # always 0 for a union; kept for clarity
        summ['mcnemar_gain'] = {'b_gained': b, 'c_lost': c, 'p_exact': mcnemar_exact(b, c)}
        crit['C1 recall gain significant (McNemar p < 0.05)'] = mcnemar_exact(b, c) < 0.05
    if dec is not None:
        crit['C2 no decoys added'] = len(added & dec) == 0
    if pos is not None and bg is not None:
        p1 = len(r1_hits & pos) / max(1, len(r1_hits & (pos | bg)))
        pa = len(added & pos) / max(1, len(added & (pos | bg))) if added & (pos | bg) else None
        summ['precision_round1'], summ['precision_added'] = round(p1, 4), (None if pa is None else round(pa, 4))
        crit['C3 added hits at least as precise as round 1'] = (pa is not None and pa >= p1)
    if cor is not None:
        a1, n1 = len(r1_hits & cor), len(r1_hits)
        a2, n2 = len(added & cor), len(added)
        summ['corroboration'] = {'round1': f'{a1}/{n1}', 'added': f'{a2}/{n2}',
                                 'p_added_lower': fisher_less(a2, n2 - a2, a1, n1 - a1) if n2 and n1 else None}
        crit['C4 added recruits not less corroborated than round 1 (Fisher p >= 0.05)'] = (
            n2 > 0 and fisher_less(a2, n2 - a2, a1, n1 - a1) >= 0.05)
    crit['C5 converged before the round cap'] = stop == 'converged' or stop.startswith('diminishing')
    summ['criteria'] = crit

    with open(os.path.join(a.out, 'summary.json'), 'w') as fh:
        json.dump({'summary': summ, 'rounds': rounds}, fh, indent=2)
    cols = ['round', 'n', 'new', 'lost', 'tp', 'decoy', 'bg', 'unlabelled', 'corroborated', 'included', 'rebuild_from', 'gate_rate', 'secs']
    with open(os.path.join(a.out, 'rounds.tsv'), 'w') as fh:
        fh.write('\t'.join(cols + ['new_tp', 'new_decoy', 'new_bg', 'new_corroborated', 'cum_n', 'cum_tp']) + '\n')
        for r in rounds:
            nl, cl = r.get('new_labels', {}), r.get('cum', {})
            fh.write('\t'.join(str(r.get(c, '')) if r.get(c) is not None else '' for c in cols) + '\t' +
                     '\t'.join(str(x) for x in (nl.get('tp', ''), nl.get('decoy', ''), nl.get('bg', ''),
                                                nl.get('corroborated', ''), cl.get('n', ''), cl.get('tp', ''))) + '\n')
    with open(os.path.join(a.out, 'recruits.tsv'), 'w') as fh:
        fh.write('id\trecruited_at_iter\tlabel\tcorroborated\tscores_by_round\n')
        for i in sorted(first_seen, key=lambda x: (first_seen[x], x)):
            lab = ('pos' if pos and i in pos else 'decoy' if dec and i in dec else 'bg' if bg and i in bg else '')
            sc = ';'.join(f'r{k}:{v:.1f}' for k, v in sorted(best[i].items()))
            fh.write(f'{i}\t{first_seen[i]}\t{lab}\t{"" if cor is None else int(i in cor)}\t{sc}\n')

    lines = [f'# {name}: iterate until no new hits', '',
             f'- target: `{a.target}` ({len(seqs):,} sequences)', f'- threshold: `{" ".join(thr_args)}`, inclusion E ≤ {a.incE:g}',
             f'- guards: {a.guards}' + (f', motif gate `{a.gate_regex}`' if a.gate_regex else ''),
             f'- **stop: {stop}** after {len(rounds)} round(s), {summ["runtime_s"]} s', '',
             '| round | hits | new | lost | TP | decoy | bg | corroborated | rebuilt from |', '|---|---|---|---|---|---|---|---|---|']
    for r in rounds:
        lines.append('| {round} | {n} | {new} | {lost} | {tp} | {decoy} | {bg} | {corroborated} | {rebuild_from} |'.format(
            **{c: r.get(c, '–') if r.get(c) is not None else '–' for c in
               ('round', 'n', 'new', 'lost', 'tp', 'decoy', 'bg', 'corroborated', 'rebuild_from')}))
    lines += ['', f'- round 1 (= single pass): {summ["round1"]}', f'- added by iterating: {summ["added_after_round1"]}']
    if 'mcnemar_gain' in summ:
        m = summ['mcnemar_gain']; lines.append(f'- positives gained: {m["b_gained"]} (exact McNemar p = {m["p_exact"]:.3g})')
    if 'precision_round1' in summ:
        lines.append(f'- precision vs background: round 1 {summ["precision_round1"]}, added {summ["precision_added"]}')
    if 'corroboration' in summ:
        c = summ['corroboration']; lines.append(f'- corroborated: round 1 {c["round1"]}, added {c["added"]} (p lower = {c["p_added_lower"]})')
    st = [r for r in rounds if r.get('streme')]
    if st:
        lines += ['', '## New motifs per round (STREME, new recruits vs round-1 hits)']
        for r in st:
            lines.append(f'- round {r["round"]}: ' + ', '.join(f'{m["motif"]} (E={m["E"]})' for m in r['streme']))
    lines += ['', '## Pre-registered criteria'] + [f'- {"PASS" if v else "FAIL"}: {k}' for k, v in crit.items()]
    verdict = all(crit.values()) if crit else None
    lines += ['', f'**Verdict for this model: {"iteration earns its place" if verdict else "keep single-pass"}**']
    open(os.path.join(a.out, 'report.md'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines[-(len(crit) + 3):]))


if __name__ == '__main__':
    main()
