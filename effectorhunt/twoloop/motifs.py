"""Class motif rules: positional, cleavage-anchored, and chained.

A rule is one dict, or a LIST of dicts evaluated as a chain:

    {regex, name, anchor, within, window, required, require_anchor}

  regex           the pattern. Required.
  name            label for this element; other elements anchor to it by name.
                  Defaults to m1, m2, ... in list order.
  anchor          where the window is measured FROM:
                    "start"        (default) residue 1 of the sequence
                    "cleavage"     the SignalP signal-peptide cleavage site
                    "after:<name>" the END of an earlier element's match
  within          window LENGTH after the anchor, in residues. Required for
                  "cleavage" and "after:", ignored for "start".
  offset          "cleavage" only, default 0. Shifts where the window OPENS,
                  relative to the cleavage site. A negative value admits
                  matches that begin BEFORE the predicted site - SignalP places
                  the boundary a few residues late often enough that this is a
                  measurement worth making, not a fudge.
  window          [lo, hi], 1-based inclusive, on the START of the match.
                  Used by anchor "start". null = anywhere.
  required        default true. A false element is evaluated and reported but
                  does not gate recruitment - use it for secondary motifs whose
                  absence is normal (dEER in RxLRs, HVLVVVP in CRNs).
  require_anchor  default false. Only meaningful for anchor "cleavage".
                  true  = a sequence with no predicted cleavage site CANNOT
                          match. This is the biologically correct reading: an
                          RxLR is defined relative to its signal peptide.
                  false = fall back to `window` from residue 1 when the
                          cleavage site is unknown.

The old form `{regex, window}` still means exactly what it always meant, so
libraries built before 0.8.0 are reproducible from their manifests.

WHY ANCHORING EXISTS, measured on 212 curated RxLRs vs 41,480 background
proteins (docs/FINDINGS_twoloop.md, 2026-09-21). Enrichment = recall/background-rate:

    plain window 1-60,  no anchor      58.5% recall,  4.6% bg    12.8x
    cleavage-anchored, within 40       52.8% recall,  0.5% bg   106x

Anchoring costs 12 curated sequences and removes 1,701 background calls. It is
the single largest specificity gain available to this pipeline.

WHY require_anchor MATTERS, same measurement: only 9.1% of the background has a
predicted cleavage site. A `window` fallback therefore fires on the other 90.9%
- roughly 1,700 extra background proteins at the 1-60 window - which cancels the
whole anchoring gain and returns enrichment to ~12.8x. For a class whose
definition includes secretion, set require_anchor: true and accept that the
sequences SignalP cannot call are out of reach of the motif arm. They are what
the profile arm is for.
"""
from __future__ import annotations

import re
from typing import Dict, List, Optional, Tuple, Union

Rule = Union[dict, List[dict], None]


def _as_chain(rule: Rule) -> List[dict]:
    """Normalise any accepted rule form into a list of element dicts."""
    if not rule:
        return []
    if isinstance(rule, dict):
        if "chain" in rule:                      # {chain: [...]} yaml convenience
            elements = list(rule["chain"])
        else:
            elements = [rule]
    else:
        elements = list(rule)
    out = []
    for i, e in enumerate(elements, 1):
        if not isinstance(e, dict) or "regex" not in e:
            raise ValueError(f"motif element {i} has no 'regex': {e!r}")
        e = dict(e)
        e.setdefault("name", f"m{i}")
        e.setdefault("anchor", "start")
        e.setdefault("required", True)
        e.setdefault("require_anchor", False)
        out.append(e)
    names = [e["name"] for e in out]
    if len(set(names)) != len(names):
        raise ValueError(f"duplicate motif element names: {names}")
    return out


def _resolve_anchor(e: dict, cs: Optional[int],
                    found: Dict[str, Tuple[int, int]]) -> Optional[Tuple[int, int]]:
    """Return the (lo, hi) 1-based inclusive window for this element's match
    START, or None if the element cannot be evaluated at all."""
    anchor = e["anchor"]

    if anchor == "start":
        win = e.get("window")
        return (1, 10 ** 9) if win is None else (int(win[0]), int(win[1]))

    if anchor == "cleavage":
        within = e.get("within")
        if within is None:
            raise ValueError(f"motif {e['name']}: anchor 'cleavage' needs 'within'")
        if cs is None:
            if e["require_anchor"]:
                return None                      # no cleavage site -> no match
            win = e.get("window")
            if win is None:
                return None                      # no anchor and no fallback
            return (int(win[0]), int(win[1]))
        # `offset` shifts where the window OPENS relative to the cleavage site.
        # Negative values let the match begin BEFORE the predicted site, which
        # is not a fudge: SignalP routinely places the boundary a few residues
        # late, and the RxLR motif is known to sit at or across it in some
        # families. 0 = the strict reading.
        lo = cs + 1 + int(e.get("offset", 0))
        return (max(1, lo), cs + int(within))

    if anchor.startswith("after:"):
        target = anchor.split(":", 1)[1]
        within = e.get("within")
        if within is None:
            raise ValueError(f"motif {e['name']}: anchor '{anchor}' needs 'within'")
        prev = found.get(target)
        if prev is None:
            return None                          # the element it follows did not match
        _, end = prev
        return (end + 1, end + int(within))

    raise ValueError(f"motif {e['name']}: unknown anchor {anchor!r}")


def _first_in_window(seq: str, pattern: str,
                     window: Tuple[int, int]) -> Optional[Tuple[int, int]]:
    lo, hi = window
    if hi < lo:
        return None
    for m in re.compile(pattern).finditer(seq.upper()):
        start = m.start() + 1                    # 1-based
        if lo <= start <= hi:
            return (start, m.end())              # end is 1-based inclusive
    return None


def motif_match(seq: str, rule: Rule,
                cs: Optional[int] = None) -> Dict[str, Optional[Tuple[int, int]]]:
    """Evaluate every element. Returns {name: (start, end) or None}.

    Elements are evaluated in order so that `after:` can see what came before.
    An element whose anchor cannot be resolved is None, exactly like one whose
    pattern did not match - the distinction never changes the gate, and keeping
    it out of the return type keeps the reporting column simple.
    """
    found: Dict[str, Optional[Tuple[int, int]]] = {}
    for e in _as_chain(rule):
        win = _resolve_anchor(e, cs, {k: v for k, v in found.items() if v})
        found[e["name"]] = None if win is None else _first_in_window(seq, e["regex"], win)
    return found


def motif_ok(seq: str, rule: Rule, cs: Optional[int] = None) -> bool:
    """True if every REQUIRED element matches. No rule = no gate = True."""
    chain = _as_chain(rule)
    if not chain:
        return True
    found = motif_match(seq, rule, cs)
    return all(found[e["name"]] is not None for e in chain if e["required"])


def motif_needs_cleavage(rule: Rule) -> bool:
    """True if any element is cleavage-anchored, i.e. this rule cannot be
    evaluated correctly without SignalP output. Callers use it to REFUSE to run
    rather than to gate on nothing - a silently un-anchored build looks
    successful and produces a library trained on the wrong recruits."""
    return any(e["anchor"] == "cleavage" for e in _as_chain(rule))


def motif_label(rule: Rule) -> str:
    """One-line human description, for reports and manifests."""
    chain = _as_chain(rule)
    if not chain:
        return "none"
    parts = []
    for e in chain:
        a = e["anchor"]
        if a == "start":
            win = e.get("window")
            where = "anywhere" if win is None else f"in {win[0]}-{win[1]}"
        elif a == "cleavage":
            off = int(e.get("offset", 0))
            where = (f"within {e['within']} aa after the SP cleavage site"
                     + (f" (window opens {abs(off)} aa "
                        f"{'before' if off < 0 else 'after'} the site)" if off else ""))
            if not e["require_anchor"] and e.get("window"):
                w = e["window"]
                where += f" (fallback {w[0]}-{w[1]} when no cleavage site)"
            elif e["require_anchor"]:
                where += " (required; no cleavage site = no match)"
        else:
            where = f"within {e['within']} aa after {a.split(':', 1)[1]}"
        opt = "" if e["required"] else ", optional"
        parts.append(f"{e['name']}=/{e['regex']}/ {where}{opt}")
    return " THEN ".join(parts)


def motif_column(seq: str, rule: Rule, cs: Optional[int] = None) -> str:
    """Value for the per-sequence `motif` column: 'yes'/'no' for the gate, with
    the optional elements that also fired appended, e.g. 'yes(+dEER)'."""
    chain = _as_chain(rule)
    if not chain:
        return "NA"
    found = motif_match(seq, rule, cs)
    gate = all(found[e["name"]] is not None for e in chain if e["required"])
    extras = [e["name"] for e in chain if not e["required"] and found[e["name"]]]
    return ("yes" if gate else "no") + (f"(+{'+'.join(extras)})" if extras else "")
