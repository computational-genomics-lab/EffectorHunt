"""The shipped config files must parse and be self-consistent.

Why this file exists: 106 tests passed against a config/models.yaml that
PyYAML refused to load, because nothing in the suite ever opened the file the
tool actually ships with. A YAML indentation error made every real invocation
fail while the tests stayed green. Unit tests that only exercise synthetic
fixtures cannot catch that class of bug.

These tests deliberately read the REAL files, not fixtures.
"""
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")

from effectorhunt.config import DEFAULT_MODELS_YAML, load_models
from effectorhunt.motifs import load_registry

REPO = Path(__file__).resolve().parent.parent
MODELS_YAML = REPO / "config" / "models.yaml"
MOTIFS_YAML = REPO / "config" / "motifs.yaml"


def test_models_yaml_parses():
    """The exact failure this file was written for."""
    with open(MODELS_YAML) as fh:
        data = yaml.safe_load(fh)
    assert isinstance(data, dict) and data.get("classes")


def test_motifs_yaml_parses():
    with open(MOTIFS_YAML) as fh:
        assert yaml.safe_load(fh)


def test_models_yaml_loads_through_the_real_loader():
    """Parsing is not enough; the loader must also build ModelSpecs from it."""
    specs = load_models(MODELS_YAML)
    assert specs, "no models loaded from the shipped registry"


def test_every_model_entry_has_name_and_path():
    data = yaml.safe_load(open(MODELS_YAML))
    for cls, entries in (data.get("classes") or {}).items():
        assert entries, f"class {cls} has no enabled models"
        for e in entries:
            assert e.get("path"), f"{cls}: entry without a path: {e}"
            assert e.get("name"), f"{cls}: entry without a name: {e}"


def test_class_names_are_unique_per_model():
    specs = load_models(MODELS_YAML)
    names = [s.name for s in specs]
    dupes = {n for n in names if names.count(n) > 1}
    assert not dupes, f"duplicate model names would double-count hits: {dupes}"


def test_thresholds_are_sane():
    """A negative or absurd cutoff silently changes what the tool reports."""
    for s in load_models(MODELS_YAML):
        if s.evalue is not None:
            assert 0 < s.evalue <= 10, f"{s.name}: implausible evalue {s.evalue}"
        if s.min_score is not None:
            assert 0 < s.min_score < 1000, \
                f"{s.name}: implausible min_score {s.min_score}"


def test_use_ga_is_tristate_not_coerced():
    """Absent must stay None (auto). See the PF16810 GA regression."""
    data = yaml.safe_load(open(MODELS_YAML))
    specs = {s.name: s for s in load_models(MODELS_YAML)}
    for cls, entries in (data.get("classes") or {}).items():
        for e in entries:
            spec = specs.get(e.get("name"))
            if spec is None:
                continue
            if "use_ga" not in e:
                assert spec.use_ga is None, \
                    f"{spec.name}: absent use_ga became {spec.use_ga!r}, not None"
            else:
                assert spec.use_ga is bool(e["use_ga"])


def test_motif_registry_loads():
    reg = load_registry()
    assert reg.classes(), "motif registry has no class rules"


def test_default_models_yaml_constant_points_at_the_shipped_file():
    assert Path(DEFAULT_MODELS_YAML).resolve() == MODELS_YAML.resolve()
