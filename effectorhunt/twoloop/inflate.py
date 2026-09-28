"""The one iterative-inflation loop, shared by both panels.

`build.py` (panel a, library preparation) and `genome.py` (panel b, per-genome
discovery) used to carry two copies of this loop. They are the same cycle:

    cluster members -> align -> hmmbuild -> hmmsearch(target + decoy)
        -> motif gate -> guards -> merge recruits -> repeat

and the recruitment rule is *identical* in both, once written down:

    recruit = real hit AND passes the class motif AND not already a member

What differs between the two is only (i) which guards fire and in what order,
(ii) how the per-round counters are named in the report, and (iii) where the
work files land. Those three live in `LIBRARY_GUARDS` / `DISCOVERY_GUARDS` and
in the `Layout` passed by each caller. Everything else is this file.

Loop shape
----------
Profiles for round N are built at the *end* of round N-1 (or, for the library
loop, once before round 1). That is what lets one loop serve both callers: the
library loop starts from a seed FASTA and has to cluster before it can search,
while the discovery loop starts from a frozen library and has nothing to
cluster until its first round has recruited something.

    bootstrap:  profiles <- cluster(members)        [library only; discovery
                                                     starts with members = {}]
    round N:    lib      <- frozen + profiles
                hits     <- hmmsearch(lib, db)
                calls    <- real hits                (motif NOT required)
                recruits <- real hits, motif-passing, not already members
                guards   -> stop?
                members |= recruits
                profiles <- cluster(members)         [for round N+1]

Called vs recruited
-------------------
A sequence is *called* on score alone, so motif-less family members are still
reported. Only motif-confirmed calls are *recruited* into the profiles. The
library loop does not report calls, but it computes them identically; the
distinction simply collapses there because every recruit is also a call.

Decoys
------
`db` always carries one composition-matched shuffled copy of the real targets,
prefixed `DECOY|`. A decoy that passes the motif gate and would have been
recruited is the drift alarm: it means the profiles have widened enough to hit
sequence that carries no signal at all. Callers pass *different* shuffle seeds
for the two loops on purpose, so the discovery guard is independent of the one
the library was built under.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

from .motifs import motif_ok
from .seqio import write_fasta
from .tools import (build_profiles, cdhit_clusters, concat_hmms, count_profiles,
                    hmmsearch_best)

DECOY_PREFIX = "DECOY|"


def _cs(cleavage: Optional[Dict[str, int]], seq_id: str) -> Optional[int]:
    """Cleavage position for a target. A DECOY| sequence inherits its parent's,
    so an anchored motif rule has a window to test on the null as well as on
    the real target - see the `cleavage` argument of inflate()."""
    if not cleavage:
        return None
    if seq_id.startswith(DECOY_PREFIX):
        seq_id = seq_id[len(DECOY_PREFIX):]
    return cleavage.get(seq_id)


LIBRARY = "library"
DISCOVERY = "discovery"

# Every stop reason the loop can produce. The strings are part of the reports
# and of the test suite - do not reword them without updating both.
STOP = dict(
    no_cluster="no cluster reached min_cluster_size",
    decoy="decoy recruited",
    decoy_iter1="decoy recruited at iteration 1: threshold too permissive for this target",
    decoy_rollback="decoy recruited (round rolled back)",
    growth="growth above cap",
    gate="gate rate below floor",
    converged_new="converged: no new confirmed sequences",
    converged_recruits="converged: no new motif-confirmed recruits",
    converged_cluster="converged: recruits form no cluster >= min_cluster_size",
    converged_signature="converged: working profiles unchanged",
    max_iters="max iterations reached",
    single_pass="single pass (iterate: false)",
)


# ==========================================================================
# records
# ==========================================================================
@dataclass
class Round:
    """One pass of the loop. Both callers project this onto their own keys."""
    iteration: int
    n_members: int          # members at the START of the round
    n_clusters: int         # clusters the round's profiles came from
    n_profiles: int         # profiles actually searched (frozen + rebuilt)
    n_hits: int             # reported hits, decoys included
    n_decoy_hits: int
    gate_rate: float        # fraction of hits passing the motif gate
    n_calls_total: int      # distinct real sequences called so far
    n_calls_new: int        # first called in this round
    n_recruits: int         # new, motif-confirmed, non-decoy
    n_decoy_recruits: int   # decoys that would have been recruited
    growth: float           # n_recruits / n_members at round start
    rolled_back: int = 0


@dataclass
class InflateResult:
    profiles: Optional[Path] = None     # last profile set actually searched
    members: Dict[str, str] = field(default_factory=dict)
    calls: Dict[str, dict] = field(default_factory=dict)
    rounds: List[Round] = field(default_factory=list)
    stop: str = ""

    @property
    def converged(self) -> bool:
        return self.stop.startswith("converged")


@dataclass
class Guards:
    max_iterations: int = 20
    min_cluster_size: int = 3
    cdhit_c: float = 0.9
    aligner: str = "mafft"
    growth_cap: Optional[float] = None      # None = guard disabled
    min_gate_rate: Optional[float] = None   # None = guard disabled
    single_pass: bool = False               # stop after round 1
    # Legacy asymmetry, preserved deliberately: the discovery loop fed each
    # cluster to the aligner in sorted-ID order, the library loop in CD-HIT
    # order. MAFFT output can depend on input order, so flipping either one
    # changes trained profiles and therefore results. Unify only behind a
    # deliberate library version bump.
    sort_cluster_members: bool = False


@dataclass
class Layout:
    """Where a caller wants this round's files. `idx` is the rebuild index -
    see `rebuild_index` in `inflate()`."""
    search_lib: Callable[[int], Path]     # concatenated library searched in round N
    search_tbl: Callable[[int], Path]     # hmmsearch --tblout for round N
    members_faa: Callable[[int], Path]    # member dump that gets clustered
    cdhit_dir: Callable[[int], Path]
    hmm_dir: Callable[[int], Path]
    profile_name: Callable[[int, int], str]   # (idx, cluster ordinal) -> HMM NAME
    working_prefix: str = ""                  # names minted here start with this;
                                              # anything else came from the frozen library


# ==========================================================================
# guard policies
# ==========================================================================
def _library_guards(r: Round, g: Guards, it: int) -> Optional[str]:
    """Panel (a). A round that trips a guard is reported but NOT merged, so the
    frozen library is always the last clean profile set."""
    if r.n_decoy_recruits:
        return STOP["decoy"]
    if g.growth_cap is not None and r.growth > g.growth_cap:
        return STOP["growth"]
    if g.min_gate_rate is not None and r.gate_rate < g.min_gate_rate:
        return STOP["gate"]
    if not r.n_recruits:
        return STOP["converged_new"]
    if it >= g.max_iterations:
        return STOP["max_iters"]
    return None


def _discovery_guards(r: Round, g: Guards, it: int) -> Optional[str]:
    """Panel (b). Differs from the library policy in three places, all
    deliberate:

    * a decoy-tripped round is ROLLED BACK (the caller drops the calls that
      only this round's working profiles made) rather than merely not merged,
      because those calls would otherwise be reported;
    * iteration 1 tripping the decoy guard means the calibrated threshold is
      too permissive for this target, which is a different diagnosis from
      profile drift and gets its own message;
    * `single_pass` short-circuits everything, for baseline runs.

    The growth cap is available here and disabled by default (`growth_cap
    = None`), so enabling it in models.yaml is a config change, not a code
    change. At iteration 1 `n_members` is 0 - nothing has been recruited yet -
    and `growth` is reported as 0.0, so the cap cannot fire on the first,
    legitimate round of recruitment from the frozen library.
    """
    if r.n_decoy_recruits:
        return STOP["decoy_rollback"] if it > 1 else STOP["decoy_iter1"]
    if g.growth_cap is not None and r.growth > g.growth_cap:
        return STOP["growth"]
    if g.single_pass:
        return STOP["single_pass"]
    if not r.n_recruits:
        return STOP["converged_recruits"]
    if it >= g.max_iterations:
        return STOP["max_iters"]
    return None


GUARDS = {LIBRARY: _library_guards, DISCOVERY: _discovery_guards}

# Stop reason used when the post-merge rebuild finds no usable cluster. The two
# loops phrase the same event differently: for the library it is a failure to
# train, for discovery it is a normal end of recruitment.
_NO_CLUSTER = {LIBRARY: STOP["no_cluster"], DISCOVERY: STOP["converged_cluster"]}

# Stop reason when a rebuild reproduces the previous round's clusters exactly.
# Discovery stops there; the library loop deliberately does NOT, and instead
# runs one more full search to confirm zero new recruits.
#
# Both are defensible and they are NOT equivalent: at CD-HIT c=0.9 a round that
# recruits only divergent sequences leaves them as singletons, so the kept
# clusters - and therefore the trained profiles - can be byte-identical while
# the member set has grown fivefold. Discovery treats that as convergence.
# The library loop pays for one more hmmsearch over the whole pool and reports
# "no new confirmed sequences" instead, which is the stronger claim and the one
# the frozen manifest carries. Enabling the shortcut here would change the
# stop reason, the profile names and the .hmmlib sha256 of every library ever
# built, so it belongs behind a deliberate version bump, not a refactor.
_SIGNATURE_STOP = {LIBRARY: None, DISCOVERY: STOP["converged_signature"]}


# ==========================================================================
# rebuild
# ==========================================================================
def _rebuild(members: Dict[str, str], idx: int, layout: Layout, g: Guards,
             threads: int) -> Tuple[Optional[Path], int, Tuple]:
    """Cluster the member set and train one profile per surviving cluster.

    Returns (profiles or None, n_clusters, signature). The signature is the
    sorted tuple of kept clusters; an unchanged signature means another round
    would train byte-identical profiles and search them against the same
    database, so there is nothing left to find.
    """
    if not members:
        return None, 0, ()
    faa = layout.members_faa(idx)
    faa.parent.mkdir(parents=True, exist_ok=True)
    write_fasta(faa, members.items())
    clusters = cdhit_clusters(faa, layout.cdhit_dir(idx), g.cdhit_c, threads)
    keep = [sorted(m) if g.sort_cluster_members else m
            for m in clusters if len(m) >= g.min_cluster_size]
    if not keep:
        return None, len(clusters), ()
    named = {layout.profile_name(idx, i): [(s, members[s]) for s in m]
             for i, m in enumerate(keep)}
    profiles = build_profiles(named, layout.hmm_dir(idx), g.aligner, threads)
    signature = tuple(sorted(tuple(sorted(m)) for m in keep))
    return profiles, len(clusters), signature


# ==========================================================================
# the loop
# ==========================================================================
def inflate(*, mode: str,
            members: Dict[str, str],
            db: Path,
            all_seqs: Dict[str, str],
            threshold: Tuple[str, float],
            Z: int,
            motif: Optional[dict],
            guards: Guards,
            layout: Layout,
            rebuild_index: Callable[[int], int],
            frozen_profiles: Optional[Path] = None,
            cleavage: Optional[Dict[str, int]] = None,
            threads: int = 8,
            on_round: Optional[Callable[[Round, "InflateResult"], None]] = None
            ) -> InflateResult:
    """Run the inflation loop to a fixpoint or a guard.

    mode            LIBRARY or DISCOVERY - selects the guard policy only.
    members         starting member set. Library: the seeds. Discovery: {} -
                    it fills with this run's recruits.
    db              real targets + one DECOY| shuffled copy, one FASTA.
    all_seqs        id -> sequence for everything in `db`, decoys included.
    threshold       ('evalue', v) or ('bits', v).
    Z               asserted database size for E-values: the number of REAL
                    sequences, so adding decoys to `db` does not move the
                    threshold.
    frozen_profiles searched alongside the rebuilt profiles every round and
                    never written. Discovery passes the frozen library here.
    cleavage        id -> SignalP cleavage position, for cleavage-anchored
                    motif rules. None (or a missing id) means "no cleavage
                    site", which under `require_anchor: true` means the
                    sequence cannot pass the gate. A DECOY| sequence inherits
                    its parent's cleavage position: the decoy is a
                    composition-matched null for "does this motif fall in the
                    anchored window by chance", and it can only answer that
                    question if it is given the same window. Without this the
                    decoy guard would silently read zero for every anchored
                    class, because shuffling destroys the signal peptide.
    rebuild_index   maps a completed round number to the index the Layout
                    should use for the profiles it just built. The library loop
                    names profiles for the round that will search them
                    (`n -> n + 1`, bootstrap 0 -> 1); the discovery loop names
                    them after the round that produced them (`n -> n`).
    on_round        called as (round, result) once the round's guards have been
                    applied and any rollback has happened, but before the loop
                    breaks - the point at which `result.calls` is the state to
                    snapshot or log for that round.
    """
    kind, cutoff = threshold
    guard_fn = GUARDS[mode]
    res = InflateResult(members=dict(members))

    # --- bootstrap: the library loop must cluster before it can search;
    #     the discovery loop has a frozen library and nothing to cluster yet.
    profiles, n_clusters, signature = _rebuild(
        res.members, rebuild_index(0), layout, guards, threads)
    if res.members and profiles is None:
        res.stop = _NO_CLUSTER[mode]
        return res

    recruited_seen: set = set(res.members)

    for it in range(1, guards.max_iterations + 1):
        # ---- search ---------------------------------------------------
        lib = concat_hmms([p for p in (frozen_profiles, profiles) if p],
                          layout.search_lib(it))
        kw = {"bitscore": cutoff} if kind == "bits" else {"evalue": cutoff}
        hits = hmmsearch_best(lib, db, layout.search_tbl(it), threads, Z=Z, **kw)

        real = {h: v for h, v in hits.items() if not h.startswith(DECOY_PREFIX)}
        decoys = {h: v for h, v in hits.items() if h.startswith(DECOY_PREFIX)}

        # ---- calls (score alone; the motif gate does NOT apply here) ---
        new_calls = [h for h in real if h not in res.calls]
        for h, (score, ev, prof) in real.items():
            source = ("working" if layout.working_prefix
                      and prof.startswith(layout.working_prefix) else "frozen")
            if h not in res.calls:
                res.calls[h] = dict(bitscore=score, evalue=ev, profile=prof,
                                    profile_source=source, recruit_iteration=it)
            elif score > res.calls[h]["bitscore"]:
                res.calls[h].update(bitscore=score, evalue=ev, profile=prof,
                                    profile_source=source)

        # ---- recruits (call AND motif AND not already a member) -------
        motif_pass = {h for h in hits
                      if motif_ok(all_seqs[h], motif, _cs(cleavage, h))}
        recruits = sorted(h for h in real
                          if h in motif_pass and h not in recruited_seen)
        decoy_recruits = sorted(h for h in decoys if h in motif_pass)

        n_members = len(res.members)
        rnd = Round(
            iteration=it, n_members=n_members, n_clusters=n_clusters,
            n_profiles=count_profiles(lib), n_hits=len(hits),
            n_decoy_hits=len(decoys),
            gate_rate=round(len(motif_pass) / len(hits), 4) if hits else 0.0,
            n_calls_total=len(res.calls), n_calls_new=len(new_calls),
            n_recruits=len(recruits), n_decoy_recruits=len(decoy_recruits),
            growth=round(len(recruits) / n_members, 4) if n_members else 0.0)
        res.rounds.append(rnd)
        res.profiles = lib if frozen_profiles else profiles

        # ---- guards ----------------------------------------------------
        stop = guard_fn(rnd, guards, it)
        if stop == STOP["decoy_rollback"]:
            # Drop the calls this round introduced: the only thing that made
            # them was a profile set we have just decided not to trust.
            for h in new_calls:
                res.calls.pop(h, None)
            rnd.rolled_back = len(new_calls)
        if on_round:
            on_round(rnd, res)
        if stop:
            res.stop = stop
            break

        # ---- merge, then train the next round's profiles ---------------
        res.members.update({h: all_seqs[h] for h in recruits})
        recruited_seen.update(recruits)

        idx = rebuild_index(it)
        new_profiles, n_clusters, new_sig = _rebuild(
            res.members, idx, layout, guards, threads)
        if new_profiles is None:
            res.stop = _NO_CLUSTER[mode]
            break
        sig_stop = _SIGNATURE_STOP[mode]
        if sig_stop and new_sig and new_sig == signature:
            res.stop = sig_stop
            break
        profiles, signature = new_profiles, new_sig

    return res
