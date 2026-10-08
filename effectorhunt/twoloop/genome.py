"""Panel (b): per-genome discovery, iterative until convergence.

Stage 1  genome (.fna) -> getorf -find 1 -> ORFs; or proteome (.faa) as-is.
         SignalP OR Phobius, AND NOT TM helix -> 'secreted' (annotation only).
Stage 2  EffectorP 3.0 flag (optional, annotation only, removes nothing).
Stage 3  per class, over ALL ORFs (CRNs mostly lack a signal peptide):
           search with frozen library (+ this run's working profiles)
           call      = bitscore >= T                       (motif NOT required to be called)
           recruit   = call AND class motif AND not yet recruited
           continue  = new recruits > 0 AND NOT decoy recruited AND NOT max iterations
           cluster/align/hmmbuild recruits -> working library for THIS genome only
The frozen library is sha256-checked before and after; it is never written.

The loop itself lives in `inflate.py` and is shared with panel (a); this module
is the discovery-side adapter. Working profiles exist only for the duration of
one run: `inflate()` is called with `frozen_profiles=<the .hmmlib>` and a
member set that starts EMPTY and fills with this run's recruits, so nothing it
trains can reach the frozen artefact.
"""
import json
from pathlib import Path

import yaml

from . import __version__
from .inflate import DISCOVERY, Guards, Layout, inflate
from .motifs import motif_column, motif_label, motif_needs_cleavage
from .secretome import annotate, effectorp_positive, run_tool
from .seqio import looks_nucleotide, read_fasta, write_fasta
from .tools import calibrate_threshold, getorf, sha256, shuffle_fasta

CLASS_DEFAULTS = dict(iterate=True, max_iterations=10, cdhit_c=0.9, min_cluster_size=3,
                      bitscore=None, motif=None, aligner="mafft",
                      # A SECOND motif rule, reported only, never used to
                      # recruit. The gate and the report have different
                      # tolerances: a bad recruit trains a profile that recruits
                      # more bad things, so the gate buys specificity, while a
                      # reported call costs only a line in a TSV. For RXLR the
                      # difference is worth 6.6 points of union recall
                      # (docs/FINDINGS_twoloop.md). None = report the gate rule only.
                      report_motif=None,
                      # None = off. The library loop has always had this brake;
                      # discovery did not, so slow creep (a handful of recruits a
                      # round, indefinitely) was invisible here. Set a float to arm it.
                      growth_cap=None)


def load_models(path):
    cfg = yaml.safe_load(open(path))
    base = Path(path).parent
    d = cfg.get("defaults", {})
    classes = {}
    for name, c in cfg["classes"].items():
        c = {**CLASS_DEFAULTS, **c}
        c["library"] = str((base / c["library"]).resolve())
        if c.get("manifest"):
            c["manifest"] = str((base / c["manifest"]).resolve())
        classes[name] = c
    return d, classes


def _verify_frozen(c):
    lib = Path(c["library"])
    digest = sha256(lib)
    if c.get("manifest") and Path(c["manifest"]).exists():
        m = json.load(open(c["manifest"]))
        if m.get("sha256") and m["sha256"] != digest:
            raise RuntimeError(f"{lib} does not match its manifest sha256 - library was modified")
    return digest


def discover(inp, models_yaml, outdir, classes=None, threads=8, signalp_out=None,
             phobius_out=None, tm_out=None, tm_format="tmhmm", effectorp_out=None,
             run_secretome=False, orf_minsize_nt=210, force_single_pass=False):
    defaults, cfgs = load_models(models_yaml)
    if classes:
        cfgs = {k: v for k, v in cfgs.items() if k in classes}
    out = Path(outdir)
    work = out / "work"
    work.mkdir(parents=True, exist_ok=True)
    summary = dict(tool_version=__version__, input=str(inp), classes={})

    # ---------------- Stage 1: sequences
    if looks_nucleotide(inp):
        orfs = getorf(Path(inp), work / "orfs.faa", orf_minsize_nt)
        summary["input_type"] = "genome assembly (getorf -find 1)"
    else:
        orfs = work / "orfs.faa"
        write_fasta(orfs, read_fasta(inp).items())
        summary["input_type"] = "proteome"
    seqs = read_fasta(orfs)
    summary["n_sequences_searched"] = len(seqs)

    if run_secretome:
        signalp_out = signalp_out or run_tool("signalp", orfs, work)
        if not signalp_out:
            phobius_out = phobius_out or run_tool("phobius", orfs, work)
        tm_out = tm_out or run_tool("tmhmm", orfs, work)
        effectorp_out = effectorp_out or run_tool("effectorp", orfs, work)
    ann = annotate(seqs, signalp_out, phobius_out, tm_out, tm_format, effectorp_out)
    # id -> cleavage position, for cleavage-anchored motif rules. Phobius fills
    # this in too (annotate already merges the two), so a run with Phobius and
    # no SignalP still anchors.
    cleavage = {i: a["cleavage_site"] for i, a in ann.items()
                if a.get("cleavage_site") is not None}
    for cls, c in cfgs.items():
        for key in ("motif", "report_motif"):
            if motif_needs_cleavage(c.get(key)) and not cleavage:
                raise RuntimeError(
                    f"class {cls}: the {key} rule is cleavage-anchored "
                    f"({motif_label(c[key])}) but this run has no signal-peptide "
                    f"predictions. Pass --signalp-out/--phobius-out, or --run-secretome; "
                    f"running without them would gate on an anchor that never resolves.")
    summary["secretome"] = dict(
        signalp=str(signalp_out) if signalp_out else None,
        phobius=str(phobius_out) if phobius_out else None,
        tm=str(tm_out) if tm_out else None, effectorp=str(effectorp_out) if effectorp_out else None,
        n_secreted=sum(a["secreted"] == "yes" for a in ann.values()))

    # discovery decoy: independent seed from the calibration shuffles
    decoy = work / "decoy.faa"
    shuffle_fasta(orfs, decoy, seed=int(defaults.get("discovery_decoy_seed", 202)))
    db = work / "search_db.faa"
    db.write_text(orfs.read_text() + decoy.read_text())
    dseqs = read_fasta(decoy)

    all_seqs = {**seqs, **dseqs}

    all_calls = {}   # (id, cls) -> row
    snapshots = {}   # cls -> list of per-iteration call dicts
    for cls, c in cfgs.items():
        digest_before = _verify_frozen(c)
        cw = work / cls
        cw.mkdir(exist_ok=True)
        T = c["bitscore"]
        if T is None:
            T = calibrate_threshold(Path(c["library"]), orfs, cw / "calib", threads,
                                    int(defaults.get("calibration_shuffles", 5)),
                                    int(defaults.get("max_expected_fp", 0)))
        iterate = c["iterate"] and not force_single_pass

        its, snaps = [], []

        def record(r, result, _its=its, _snaps=snaps):
            row = dict(iteration=r.iteration, profiles=r.n_profiles,
                       calls_total=r.n_calls_total, calls_new=r.n_calls_new,
                       decoy_hits=r.n_decoy_hits, decoy_recruitable=r.n_decoy_recruits,
                       new_recruits=r.n_recruits)
            if r.rolled_back:
                # calls_total stays at the PRE-rollback count, as it always has:
                # the pair (calls_total, rolled_back) is what tells you how much
                # of the round was discarded.
                row["rolled_back"] = r.rolled_back
            _its.append(row)
            _snaps.append({h: dict(v) for h, v in result.calls.items()})

        res = inflate(
            mode=DISCOVERY,
            members={},                         # fills with THIS run's recruits
            frozen_profiles=Path(c["library"]),  # read-only, never written
            db=db,
            all_seqs=all_seqs,
            threshold=("bits", T),
            Z=len(seqs),                        # decoys must not move the threshold
            motif=c["motif"],
            guards=Guards(max_iterations=c["max_iterations"],
                          min_cluster_size=c["min_cluster_size"],
                          cdhit_c=c["cdhit_c"], aligner=c["aligner"],
                          growth_cap=c.get("growth_cap"),   # None = off, see inflate.py
                          single_pass=not iterate,
                          sort_cluster_members=True),
            layout=Layout(
                search_lib=lambda i: cw / f"lib_iter{i}.hmm",
                search_tbl=lambda i: cw / f"iter{i}.tbl",
                members_faa=lambda i: cw / f"recruits_iter{i}.faa",
                cdhit_dir=lambda i: cw / f"cdhit_iter{i}",
                hmm_dir=lambda i: cw / f"hmm_iter{i}",
                profile_name=lambda i, k: f"{cls}_g{i}_c{k}",
                working_prefix=f"{cls}_g"),
            rebuild_index=lambda n: n,          # profiles are named after the round
            cleavage=cleavage,                  # that produced them
            threads=threads,
            on_round=record,
        )

        if sha256(c["library"]) != digest_before:
            raise RuntimeError(f"frozen library {c['library']} changed during the run")
        snapshots[cls] = snaps
        for h, v in res.calls.items():
            all_calls[(h, cls)] = v
        summary["classes"][cls] = dict(library=c["library"], library_sha256=digest_before,
                                       motif_rule=motif_label(c["motif"]),
                                       report_motif_rule=motif_label(c.get("report_motif")),
                                       threshold_bits=T, threshold_mode="fixed" if c["bitscore"] is not None else "auto",
                                       iterate=iterate, stop_reason=res.stop, iterations=its,
                                       n_calls=len(res.calls), n_recruited=len(res.members))

    # ---------------- outputs
    # `motif` is the RECRUITMENT rule - what gated this sequence into the
    # profiles. `motif_reported` is the wider reported rule where a class
    # defines one, and 'NA' where it does not. They are separate columns on
    # purpose: collapsing them would make the reported recall unreproducible
    # from the library, and make the gate look looser than it is.
    cols = ["seq_id", "class", "bitscore", "evalue", "profile", "profile_source", "motif",
            "motif_reported",
            "recruit_iteration", "multi_class", "length", "signal_peptide", "tm_helices",
            "secreted", "effectorp"]
    per_seq = {}
    for (h, cls) in all_calls:
        per_seq.setdefault(h, set()).add(cls)

    def rows_from(calls_by_cls):
        rows = []
        for cls, calls in calls_by_cls.items():
            for h, v in sorted(calls.items()):
                a = ann[h]
                rows.append([h, cls, v["bitscore"], v["evalue"], v["profile"], v["profile_source"],
                             motif_column(seqs[h], cfgs[cls]["motif"], cleavage.get(h)),
                             motif_column(seqs[h], cfgs[cls].get("report_motif"),
                                          cleavage.get(h)),
                             v["recruit_iteration"], "yes" if len(per_seq.get(h, ())) > 1 else "no",
                             len(seqs[h]), a["signal_peptide"], a["tm_helices"], a["secreted"],
                             a["effectorp"]])
        return rows

    def write_tsv(path, rows):
        with open(path, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(str(x) for x in r) + "\n")

    n_iter = max((len(s) for s in snapshots.values()), default=0)
    for n in range(1, n_iter + 1):
        write_tsv(out / f"results_iter{n}.tsv",
                  rows_from({cls: s[min(n, len(s)) - 1] for cls, s in snapshots.items() if s}))
    final = {cls: (s[-1] if s else {}) for cls, s in snapshots.items()}
    write_tsv(out / "results_final.tsv", rows_from(final))
    for cls, calls in final.items():
        write_fasta(out / f"{cls}.faa", ((h, seqs[h]) for h in sorted(calls)))
    classified = set(per_seq)
    unc = [(h, seqs[h]) for h in sorted(seqs) if h not in classified and
           (ann[h]["secreted"] == "yes" or effectorp_positive(ann[h]["effectorp"]))]
    write_fasta(out / "EFFECTORS_unclassified.faa", unc)
    summary["n_unclassified"] = len(unc)
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    return summary
