"""Output writing: master TSV with provenance columns, per-class FASTA, HTML.

Motif columns are generated from whatever is in the motif registry, so a
user-defined motif gets its own column with no code change.
"""
from __future__ import annotations

import json
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Set

from .motifs import MotifRegistry
from .utils import LOG, Record, read_fasta, write_fasta

BASE_COLUMNS = [
    "candidate_id", "orf_id", "contig", "orf_start", "orf_end", "strand",
    "length_aa",
    "has_SP", "SP_type", "SP_score", "SP_cleavage_site", "SP_tool",
    "n_TM_helices", "TM_topology", "TM_tool",
    "passes_secretion_funnel",
    "EffectorP_call", "EffectorP_cytoplasmic", "EffectorP_apoplastic",
    "is_predicted_effector",
    "hmm_classes", "hmm_best_model", "hmm_best_evalue", "hmm_best_score",
    "hmm_coverage", "recruited_at_iter",
]
TAIL_COLUMNS = ["assigned_classes", "class_evidence", "evidence_level"]


def _fmt(v) -> str:
    if v is None:
        return "NA"
    if isinstance(v, bool):
        return "Y" if v else "N"
    return str(v)


def build_columns(registry: MotifRegistry) -> List[str]:
    cols = list(BASE_COLUMNS)
    cols += [f"motif_{n}" for n in registry.names]
    cols += [f"motif_pos_{n}" for n in registry.names]
    cols += [f"motif_class_{c}" for c in registry.classes()]
    cols += TAIL_COLUMNS
    return cols


# ==========================================================================
def write_outputs(*, outdir: Path, faa: Path, id_map, coords, sp_calls, tm_calls,
                  ep_calls, hmm_hits, motif_calls, motif_classes,
                  registry: MotifRegistry, secreted: Set[str],
                  effector_ids: Set[str], candidate_ids: Set[str], cfg,
                  classes: List[str], want_effectors: bool,
                  genome_name: str) -> Dict[str, int]:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    seqs = {r.id: r.seq for r in read_fasta(faa) if r.id in candidate_ids}
    columns = build_columns(registry)
    motif_assign = getattr(cfg.params, "motif_assign", True)

    rows: List[Dict[str, object]] = []
    class_members: Dict[str, List[str]] = {}

    for sid in sorted(candidate_ids):
        orig_id, _ = id_map.get(sid, (sid, ""))
        c = coords.get(orig_id, {})
        sp = sp_calls.get(sid)
        tm = tm_calls.get(sid)
        ep = ep_calls.get(sid)
        mhits = motif_calls.get(sid, {})
        mclasses = motif_classes.get(sid, [])
        hits = sorted(hmm_hits.get(sid, []), key=lambda h: h.dom_ievalue)

        hmm_classes = sorted({h.cls for h in hits})
        best = hits[0] if hits else None

        # --- class assignment + where the evidence came from ---------------
        assigned: List[str] = []
        evidence: List[str] = []
        for cls_name in sorted(set(hmm_classes) | (set(mclasses) if motif_assign else set())):
            in_hmm = cls_name in hmm_classes
            in_mot = cls_name in mclasses
            assigned.append(cls_name)
            evidence.append(f"{cls_name}:"
                            + ("both" if in_hmm and in_mot else "hmm" if in_hmm else "motif"))
        if want_effectors and sid in effector_ids:
            assigned.append("EFFECTOR")
            evidence.append("EFFECTOR:effectorp")

        # --- evidence tiers -------------------------------------------------
        # A decisive HMM match counts as its own line of evidence. Without
        # this, classes that are legitimately NOT secreted - CRN above all,
        # and much of WY - can never exceed "weak" however good the profile
        # match, because two of the four criteria are secretion-based. A CRN
        # hitting a 423-position model at E=1e-57 with 99% coverage is not
        # weak evidence.
        strong_hmm = bool(best) and (best.evalue <= 1e-20 or best.coverage >= 0.5)
        n_lines = sum([sid in secreted, sid in effector_ids, bool(hits),
                       bool(mclasses), strong_hmm])
        level = {0: "none", 1: "weak", 2: "moderate",
                 3: "strong"}.get(n_lines, "very_strong")

        row: Dict[str, object] = {
            "candidate_id": sid,
            "orf_id": orig_id,
            "contig": c.get("contig"),
            "orf_start": c.get("orf_start"),
            "orf_end": c.get("orf_end"),
            "strand": c.get("strand"),
            "length_aa": len(seqs.get(sid, "")),
            "has_SP": bool(sp.has_sp) if sp else None,
            "SP_type": sp.sp_type if sp else None,
            "SP_score": sp.sp_score if sp else None,
            "SP_cleavage_site": sp.cs_position if sp else None,
            "SP_tool": sp.tool if sp else cfg.params.sp_tool,
            "n_TM_helices": tm.n_helices if tm else None,
            "TM_topology": tm.topology if tm else None,
            "TM_tool": tm.tool if tm else cfg.params.tm_tool,
            "passes_secretion_funnel": sid in secreted,
            "EffectorP_call": ep.call if ep else None,
            "EffectorP_cytoplasmic": ep.cytoplasmic if ep else None,
            "EffectorP_apoplastic": ep.apoplastic if ep else None,
            "is_predicted_effector": sid in effector_ids,
            "hmm_classes": ",".join(hmm_classes) or None,
            "hmm_best_model": best.model if best else None,
            "hmm_best_evalue": f"{best.evalue:.2e}" if best else None,
            "hmm_best_score": round(best.score, 1) if best else None,
            "hmm_coverage": best.coverage if best else None,
            "recruited_at_iter": best.iteration if best else None,
            "assigned_classes": ",".join(assigned) or None,
            "class_evidence": ",".join(evidence) or None,
            "evidence_level": level,
        }
        for n in registry.names:
            h = mhits.get(n)
            row[f"motif_{n}"] = bool(h.found) if h else None
            row[f"motif_pos_{n}"] = (h.position if h and h.found else None)
        for cls_name in registry.classes():
            row[f"motif_class_{cls_name}"] = cls_name in mclasses

        rows.append(row)
        for a in assigned:
            class_members.setdefault(a, []).append(sid)

    # ---- master table ----------------------------------------------------
    master = outdir / "effectorhunt_results.tsv"
    with open(master, "w") as fh:
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            fh.write("\t".join(_fmt(r.get(c)) for c in columns) + "\n")
    LOG.info("Master table -> %s (%s rows, %d columns)", master.name,
             f"{len(rows):,}", len(columns))

    # ---- per-class FASTA + TSV -------------------------------------------
    fadir = outdir / "fasta"
    fadir.mkdir(exist_ok=True)
    counts: Dict[str, int] = {}
    index = {r["candidate_id"]: r for r in rows}
    for cls_name, members in sorted(class_members.items()):
        counts[cls_name] = len(members)
        recs = []
        for sid in members:
            orig_id, _ = id_map.get(sid, (sid, ""))
            r = index[sid]
            recs.append(Record(sid, (
                f"{orig_id} evidence={r['evidence_level']} "
                f"source={r['class_evidence']} "
                f"hmm={r['hmm_best_model'] or 'NA'} E={r['hmm_best_evalue'] or 'NA'} "
                f"iter={r['recruited_at_iter'] or 'NA'} "
                f"effectorP={r['EffectorP_call'] or 'NA'}"), seqs.get(sid, "")))
        write_fasta(fadir / f"{cls_name}.faa", recs)

        with open(outdir / f"{cls_name}_hits.tsv", "w") as fh:
            fh.write("\t".join(columns) + "\n")
            for sid in members:
                fh.write("\t".join(_fmt(index[sid].get(c)) for c in columns) + "\n")

    # ---- iteration breakdown ---------------------------------------------
    by_iter: Dict[int, int] = {}
    for r in rows:
        it = r.get("recruited_at_iter")
        if it:
            by_iter[int(it)] = by_iter.get(int(it), 0) + 1

    summary = {
        "genome": genome_name,
        "generated": datetime.now().isoformat(timespec="seconds"),
        "mode": "strict (nested)" if cfg.params.strict else "sensitive (parallel + provenance)",
        "requested_classes": classes,
        "n_candidates": len(rows),
        "n_secreted": len(secreted),
        "n_predicted_effectors": len(effector_ids),
        "class_counts": counts,
        "hmm_hits_by_iteration": by_iter,
        "motifs": registry.names,
        "motif_class_rules": {k: vars(v) for k, v in registry.rules.items()},
        "params": dict(vars(cfg.params)),
        "models": [m.as_dict() for m in
                   cfg.models_for([c for c in classes if c.upper() != "EFFECTORS"])],
    }
    with open(outdir / "summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, default=str)
    _write_html(outdir / "report.html", summary, rows, registry)
    return counts


# ==========================================================================
def _write_html(path: Path, summary: Dict, rows: List[Dict],
                registry: MotifRegistry) -> None:
    order = {"very_strong": 0, "strong": 1, "moderate": 2, "weak": 3, "none": 4}
    top = sorted(rows, key=lambda r: order.get(r["evidence_level"], 5))[:500]
    show = (["candidate_id", "orf_id", "contig", "strand", "length_aa", "has_SP",
             "n_TM_helices", "EffectorP_call", "hmm_classes", "hmm_best_evalue",
             "recruited_at_iter"]
            + [f"motif_class_{c}" for c in registry.classes()]
            + ["assigned_classes", "class_evidence", "evidence_level"])
    head = "".join(f"<th>{c.replace('motif_class_', 'motif:')}</th>" for c in show)
    body = "".join("<tr>" + "".join(f"<td>{_fmt(r.get(c))}</td>" for c in show) + "</tr>"
                   for r in top)
    counts_html = "".join(f"<li><b>{k}</b>: {v:,}</li>"
                          for k, v in summary["class_counts"].items())
    it = summary.get("hmm_hits_by_iteration") or {}
    iter_html = ("".join(f"<li>iteration {k}: {v:,} hits</li>"
                         for k, v in sorted(it.items()))
                 if len(it) > 1 else "")
    iter_block = (f"<div class='warn'><b>Profile iteration was on.</b> Hits first "
                  f"seen in later rounds are progressively less reliable - check "
                  f"<code>recruited_at_iter</code> before quoting counts."
                  f"<ul>{iter_html}</ul></div>" if iter_html else "")

    html = f"""<!doctype html><meta charset="utf-8">
<title>EffectorHunt - {summary['genome']}</title>
<style>
body{{font-family:system-ui,sans-serif;margin:2rem;color:#1a1a1a}}
h1{{margin-bottom:0}} .sub{{color:#666;font-size:.9rem}}
table{{border-collapse:collapse;font-size:.78rem;margin-top:1rem;width:100%}}
th,td{{border:1px solid #ddd;padding:.25rem .5rem;text-align:left}}
th{{background:#f4f4f4;position:sticky;top:0}}
.box{{background:#f8f8f8;border-left:4px solid #666;padding:.75rem 1rem;margin:1rem 0}}
.warn{{background:#fff6e5;border-left:4px solid #d08700;padding:.75rem 1rem;margin:1rem 0}}
</style>
<h1>EffectorHunt</h1>
<div class="sub">{summary['genome']} &middot; {summary['generated']} &middot; mode: {summary['mode']}</div>
<div class="box">
<b>Candidates:</b> {summary['n_candidates']:,} &nbsp;|&nbsp;
<b>Secreted:</b> {summary['n_secreted']:,} &nbsp;|&nbsp;
<b>EffectorP-positive:</b> {summary['n_predicted_effectors']:,}
<ul>{counts_html}</ul>
</div>
{iter_block}
<p class="sub">Up to 500 highest-evidence candidates. Full table:
<code>effectorhunt_results.tsv</code> ({len(rows):,} rows)</p>
<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>
"""
    path.write_text(html, encoding="utf-8")
