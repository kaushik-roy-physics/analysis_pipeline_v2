"""
Measurement v3 end to end on the synthetic experiment (tests/synthetic_fields.py):
per-image measurement → assemble → measurement audit → thresholds → report,
under the default preset (v3) and under ``legacy_v2``.

Known answers: SOX2 is a nuclear marker on a flat DAPI (no division, read as
background-subtracted core); its positive fractions stay at the truth. b-CAT,
declared ``nc``, is read as N:C = BCAT[dose] (nucleus 500 × BCAT above a floor of
100, cytoplasm 500 above it), 1 / 2 / 4 relative to the control. ``legacy_v2``
reads exactly what the pipeline read before the v3 columns existed.
"""

from __future__ import annotations

import json
import logging
import shutil
import sys
import tempfile
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
for p in (ROOT / "src", ROOT / "tests", ROOT):
    sys.path.insert(0, str(p))

import synthetic_fields as sf  # noqa: E402

_CACHE: dict = {}


def _run(cfg: Path) -> int:
    import main as pipeline_main
    args = ["--config", str(cfg), "--log-level", "WARNING"]
    assert pipeline_main.main(["manifest"] + args) == 0
    code = pipeline_main.main(["downstream"] + args)
    logging.getLogger().handlers.clear()
    return code


def _measure_all(root: Path, cfg_path: Path) -> None:
    from image_processing import measurement as ms
    cfg = yaml.safe_load(cfg_path.read_text())
    img_cfg = {**cfg["defaults"], "measurement": {"background": {"min_free_px": 200,
                                                                 "min_free_region_um2": 20}}}
    for res in sorted((root / "zmax").glob("Point*_Seq*")):
        if res.is_dir():
            assert ms.measure(res, img_cfg, "2d", saturation_value=65535)


def _experiments():
    if "v3" not in _CACHE:
        base = Path(tempfile.mkdtemp())
        cfg = sf.make_experiment(base / "v3")
        _measure_all(base / "v3", cfg)
        shutil.copytree(base / "v3", base / "legacy")
        assert _run(cfg) == 0
        lcfg = base / "legacy" / "config.yaml"
        c = yaml.safe_load(lcfg.read_text())
        c["downstream"]["measurement"] = {"preset": "legacy_v2"}
        lcfg.write_text(yaml.safe_dump(c, sort_keys=False))
        assert _run(lcfg) == 0
        _CACHE.update(v3=base / "v3", legacy=base / "legacy")
    return _CACHE["v3"], _CACHE["legacy"]


def _t(root, name):
    return pd.read_csv(root / "analysis_2d" / "tables" / name)


def test_v3_audit_decisions_and_report():
    v3, _ = _experiments()
    a = _t(v3, "measurement_audit.csv").set_index("marker")
    assert a.loc["SOX2", "class"] == "nuclear"
    assert a.loc["SOX2", "space"] == "bgsub"                 # flat DAPI: nothing to divide by
    assert a.loc["b-CAT", "class"] == "shuttling" and a.loc["b-CAT", "space"] == "nc"
    res = json.loads((v3 / "analysis_2d" / "measurement_resolved.json").read_text())
    assert res["SOX2"]["space"] == "bgsub"
    assert (v3 / "measurement_frozen.yaml").exists()
    html = (v3 / "analysis_2d" / "report.html").read_text()
    assert "Measurement decisions and their consequences" in html
    for name in ("background.csv", "measurement_regimes.csv", "sensitivity_summary.csv",
                 "tissue_floor.csv"):
        assert (v3 / "analysis_2d" / "tables" / name).exists(), name
    assert list((v3 / "analysis_2d" / "figures" / "measurement").glob("*.png"))
    thr = _t(v3, "thresholds.csv")
    assert set(thr.loc[thr["marker"] == "SOX2", "space"]) == {"bgsub"}


def test_v3_known_answers():
    v3, _ = _experiments()
    c = _t(v3, "conditions.csv").set_index(["marker", "condition"])
    for dose, truth in sf.POS_FRAC.items():
        got = c.loc[("SOX2", dose), "positive_fraction"]
        assert abs(got - truth) < 0.08, (dose, got, truth)
    for dose, truth in sf.BCAT.items():
        got = c.loc[("b-CAT", dose), "median"]
        assert abs(got - truth) / truth < 0.12, (dose, got, truth)


def test_legacy_preset_reads_v2_values():
    v3, legacy = _experiments()
    assert not (legacy / "analysis_2d" / "measurement_resolved.json").exists()
    thr = _t(legacy, "thresholds.csv")
    assert set(thr.loc[thr["marker"] == "SOX2", "space"]) == {"raw"}   # the config's default_space
    html = (legacy / "analysis_2d" / "report.html").read_text()
    assert "legacy_v2" in html
