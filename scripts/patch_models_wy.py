#!/usr/bin/env python3
"""Bring the WY / WY_STRICT comments in config/models.yaml in line with the
retrained WY model (r3, 2026-09-28). Comments only - no key or value changes.

    python3 scripts/patch_models_wy.py          # dry run
    python3 scripts/patch_models_wy.py --go     # write (original: models.yaml.pre_wycfg)

The comment still described the model trained WITH H. arabidopsidis and
P. viticola sequences: its score table (92% at 17.5 bits), its F1 sweep against
the curated w/Y annotation, its carriage figure (42% 'against ~44%', a check
the manuscript no longer makes) and its genome-scale recall (~69%). Only
numbers measured on the shipped r3 model are kept (Table 1, section 3.5.2).
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
YML = REPO / "config/models.yaml"

OLD_WY = """  # --- WY: the OOMYCETE effector fold ------------------------------------
  # A three-helix alpha-helical fold in the C-terminal effector domain of
  # cytoplasmic oomycete effectors, named for conserved Trp and Tyr in its
  # hydrophobic core (Boutemy et al. 2011). Present in ~44% of annotated RxLR
  # effectors across P. infestans / ramorum / sojae - AND in host-recognised
  # effectors that carry no RXLR motif at all (Wood et al. 2020, Bremia).
  # Those are invisible to PF16810 and to the RxLR-EER regex, which is why
  # this class is the biggest single recall gain available.
  #
  # There is no Pfam entry. Either obtain the published HMM (see
  # models/README.md) or build one with `effectorhunt build-model`.
"""
NEW_WY = """  # --- WY: the OOMYCETE effector fold ------------------------------------
  # A three-helix alpha-helical fold in the C-terminal effector domain of
  # cytoplasmic oomycete effectors, named for conserved Trp and Tyr in its
  # hydrophobic core (Boutemy et al. 2011, who estimate by HMM that ~44% of
  # annotated RxLRs in P. infestans / ramorum / sojae carry it). It also occurs
  # in host-recognised effectors with no RXLR motif at all (Wood et al. 2020,
  # Bremia), which PF16810 and the RxLR-EER regex cannot see.
  #
  # There is no Pfam entry. WY_domain.hmm was built here (models/PROVENANCE.md).
  #
"""

OLD_CAL_START = "  # Sensitive tier. E<=1e-5 chosen by measurement, not preference: swept\n"
OLD_CAL_END = "  # benchmark. Quote 92% only for benchmark-scale claims.\n"
NEW_CAL = """  # RETRAINED 2026-09-28 (round r3, fixed in advance): 928 WY proteins from 11
  # species. H. arabidopsidis and P. viticola - the two benchmark species - are
  # excluded, and no benchmark positive is within 90% identity of a training
  # sequence (0/212). scripts/retrain_wy_clean.sh rebuilds it; the model it
  # replaced had been trained with sequences from both benchmark species.
  #
  # Measured at the shipped E<=1e-5 (scripts/eval_wy.py; manuscript Table 1):
  #   held-out B. lactucae WY recall   90% (35/39), 2,429-sequence database
  #   composition-matched decoys       0/390
  #   WY-negative background           0.95% (19/2,000)
  #   carriage, curated RxLRs          43.4% H. arabidopsidis (56/129)
  #                                    12.0% P. viticola
  #
  # Carriage is lineage-dependent and is NOT a calibration target: no carriage
  # rate is known independently of a model. The threshold rests on held-out
  # recall, decoys and background. Relaxing to 15 bits raises H. arabidopsidis
  # carriage to 78% while background calls double (1.95%); on P. viticola the
  # lowest threshold holding background <=1% and decoys <=0.1% (22 bits) only
  # lifts carriage to 16.9%. The E-value is kept.
  #
  # E-values scale with database size (sensitivity must be quoted with its
  # operating scale). Set min_score for a database-size-independent threshold,
  # or pass --db-size to fix the E-value scale.
"""

OLD_STRICT = """  # Why both are reported rather than one being chosen: on the curated set,
  # 1e-10 gives 23 curator-annotated hits against 2 unannotated (11:1), while
  # 1e-5 gives 50 against 35 (1.4:1). The strong hits are overwhelmingly
  # curator-supported; the marginal ones are not. Since the 2008 annotation is
  # manual and incomplete, an unannotated hit is not necessarily wrong - so
  # neither threshold is defensible as the single right answer.
  #
  # Report WY for recall and WY_STRICT as the conservative subset. If a
  # reviewer challenges the WY count, WY_STRICT is the number that survives.
"""
NEW_STRICT = """  # Report WY for recall and WY_STRICT as the conservative subset. (The
  # curator-agreement ratios once quoted here were measured on the pre-retrain
  # model and have been removed.)
"""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--go", action="store_true")
    a = ap.parse_args()
    t = YML.read_text(encoding="utf-8")
    bad = []
    for name, old in (("WY header", OLD_WY), ("WY_STRICT paragraph", OLD_STRICT),
                      ("calibration start", OLD_CAL_START), ("calibration end", OLD_CAL_END)):
        c = t.count(old)
        print(f"  {'ok' if c == 1 else '!!'} {name}: matched {c}x")
        if c != 1:
            bad.append(name)
    if bad:
        print("!! nothing written")
        return 1
    before = yaml.safe_load(t)
    i = t.index(OLD_CAL_START)
    j = t.index(OLD_CAL_END) + len(OLD_CAL_END)
    t = t[:i] + NEW_CAL + t[j:]
    t = t.replace(OLD_WY, NEW_WY).replace(OLD_STRICT, NEW_STRICT)
    if yaml.safe_load(t) != before:
        print("!! parsed YAML changed - only comments may change; nothing written")
        return 1
    print("parsed YAML identical before and after (comments only) - OK")
    if not a.go:
        print("DRY RUN - re-run with --go to write")
        return 0
    shutil.copy2(YML, YML.with_name(YML.name + ".pre_wycfg"))
    YML.write_text(t, encoding="utf-8")
    print(f"wrote {YML.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
