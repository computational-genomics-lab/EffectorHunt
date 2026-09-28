"""python -m effectorhunt.twoloop {build,discover,bench-sweep,bench-iter,bench-mcnemar,bench-leak,verify}"""
import argparse
import json
import sys
from pathlib import Path


def _tsv(rows, fh=sys.stdout):
    if not rows:
        return
    keys = list(rows[0])
    fh.write("\t".join(keys) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[k]) for k in keys) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="effectorhunt-twoloop")
    sub = ap.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build", help="panel (a): iterative offline library build")
    b.add_argument("--models", required=True); b.add_argument("--cls", required=True)
    b.add_argument("--seeds"); b.add_argument("--pool"); b.add_argument("--outdir", required=True)
    b.add_argument("--name", required=True); b.add_argument("--threads", type=int, default=8)
    b.add_argument("--species", nargs="*", default=[])
    b.add_argument("--signalp-out", help="SignalP 5.0 *_summary.signalp5 covering the "
                                         "pool and the seeds. REQUIRED when the class "
                                         "motif is cleavage-anchored; cache it, the "
                                         "pool does not change between builds.")

    d = sub.add_parser("discover", help="panel (b): per-genome discovery")
    d.add_argument("input", help="genome .fna or proteome .faa")
    d.add_argument("--models", required=True); d.add_argument("--outdir", required=True)
    d.add_argument("--classes", nargs="*"); d.add_argument("--threads", type=int, default=8)
    d.add_argument("--signalp-out"); d.add_argument("--phobius-out"); d.add_argument("--tm-out")
    d.add_argument("--tm-format", choices=["tmhmm", "deeptmhmm"], default="tmhmm")
    d.add_argument("--effectorp-out"); d.add_argument("--run-secretome", action="store_true")
    d.add_argument("--orf-minsize-nt", type=int, default=210)
    d.add_argument("--single-pass", action="store_true", help="override iterate: true (baseline runs)")

    s = sub.add_parser("bench-sweep", help="matched-threshold recall + decoy hits")
    s.add_argument("--lib", action="append", required=True, help="name=path.hmm (repeat)")
    s.add_argument("--target", required=True); s.add_argument("--truth", required=True)
    s.add_argument("--thresholds", default="10,12,14,16,18,20,21,22,25,30")
    s.add_argument("--workdir", required=True); s.add_argument("--threads", type=int, default=8)

    g = sub.add_parser("bench-iter", help="recall gain per per-genome iteration")
    g.add_argument("--results", required=True); g.add_argument("--truth", required=True)
    g.add_argument("--cls", required=True); g.add_argument("--summary")

    m = sub.add_parser("bench-mcnemar"); m.add_argument("--a", required=True)
    m.add_argument("--b", required=True); m.add_argument("--truth", required=True)
    m.add_argument("--threshold", type=float,
                   help="bitscore to compare AT. Omit and every reported hit counts, "
                        "which is the search's permissive E-value and not where any "
                        "library is shipped.")

    l = sub.add_parser("bench-leak"); l.add_argument("--truth-faa", required=True)
    l.add_argument("--train-faa", required=True); l.add_argument("--workdir", required=True)
    l.add_argument("--evalue", type=float, default=1e-10)

    v = sub.add_parser("verify", help="check a frozen library against its manifest")
    v.add_argument("--manifest", required=True)

    a = ap.parse_args(argv)
    if a.cmd == "build":
        import yaml
        from .build import build_library
        cfg = yaml.safe_load(open(a.models))["classes"][a.cls]
        bc = cfg.get("build", {})
        base = Path(a.models).parent
        seeds = a.seeds or str(base / bc["seeds"]); pool = a.pool or str(base / bc["pool"])
        keys = ("cdhit_c", "min_cluster_size", "evalue", "max_iterations", "growth_cap",
                "min_gate_rate", "aligner")
        m_ = build_library(a.cls, Path(seeds), Path(pool), Path(a.outdir), a.name,
                           motif=cfg.get("motif"), threads=a.threads, training_species=a.species,
                           signalp_out=(a.signalp_out or
                                        (str(base / bc["signalp_out"]) if bc.get("signalp_out") else None)),
                           **{k: bc.get(k) for k in keys})
        print(json.dumps({k: m_[k] for k in ("name", "n_profiles", "stop_reason", "per_iteration")}, indent=2))
    elif a.cmd == "discover":
        from .genome import discover
        s_ = discover(a.input, a.models, a.outdir, a.classes, a.threads, a.signalp_out,
                      a.phobius_out, a.tm_out, a.tm_format, a.effectorp_out, a.run_secretome,
                      a.orf_minsize_nt, a.single_pass)
        for c, v_ in s_["classes"].items():
            print(f"{c}\tT={v_['threshold_bits']}\tcalls={v_['n_calls']}\t{v_['stop_reason']}")
    elif a.cmd == "bench-sweep":
        from .bench import recall_sweep
        libs = dict(x.split("=", 1) for x in a.lib)
        rows, meta = recall_sweep(libs, a.target, a.truth,
                                  [float(t) for t in a.thresholds.split(",")], a.workdir, a.threads)
        print(json.dumps(meta), file=sys.stderr); _tsv(rows)
    elif a.cmd == "bench-iter":
        from .bench import iter_gain
        _tsv(iter_gain(a.results, a.truth, a.cls, a.summary))
    elif a.cmd == "bench-mcnemar":
        from .bench import mcnemar
        print(json.dumps(mcnemar(a.a, a.b, a.truth, a.threshold), indent=2))
    elif a.cmd == "bench-leak":
        from .bench import leakage
        lk = leakage(a.truth_faa, a.train_faa, a.workdir, a.evalue)
        print(f"# {len(lk)} truth sequences have a training hit at E<={a.evalue}")
        for q, (t, e) in sorted(lk.items()):
            print(f"{q}\t{t}\t{e:.2e}")
    elif a.cmd == "verify":
        from .tools import sha256
        man = Path(a.manifest)
        m_ = json.load(open(man))
        # The library is normally <manifest dir>/<manifest name field>.hmmlib.
        # If the file has been renamed since freezing, fall back to the
        # manifest's OWN basename before giving up - a rename does not change
        # the bytes, so such a library still verifies. Reporting that clearly
        # beats a FileNotFoundError traceback.
        lib = man.with_name(m_.get("name", man.stem) + ".hmmlib")
        if not lib.exists():
            alt = man.with_name(man.name.replace(".manifest.json", "") + ".hmmlib")
            if alt.exists():
                print(f"NOTE     library was renamed: manifest names "
                      f"'{m_.get('name')}.hmmlib', checking {alt.name}")
                lib = alt
            else:
                print(f"MISSING  {lib}\n         (manifest {man} names library "
                      f"'{m_.get('name')}'; neither that nor {alt.name} is on disk)")
                sys.exit(2)
        if "sha256" not in m_:
            print(f"NO-HASH {lib}: manifest predates hashing; sha256={sha256(lib)}"); sys.exit(2)
        ok = sha256(lib) == m_["sha256"]
        print(("OK " if ok else "MODIFIED ") + str(lib)); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
