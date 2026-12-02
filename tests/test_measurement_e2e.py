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


def _flatfield_experiment():
    """The same synthetic experiment, dimmed by a known illumination map and run
    with ``flatfield: apply`` pointing at that map by a path relative to the config."""
    if "ff" not in _CACHE:
        import numpy as np
        import tifffile
        from image_processing import measurement as ms
        base = Path(tempfile.mkdtemp())
        root = base / "ff"
        cfg_path = sf.make_experiment(root)
        shape = None
        for res in sorted((root / "zmax").glob("Point*_Seq*")):
            if not res.is_dir():
                continue
            for c in range(4):
                a = tifffile.imread(res / f"ch{c}.tif").astype(np.float32)
                if shape is None:
                    shape = a.shape
                    yy, xx = np.indices(shape)
                    cy, cx = (shape[0] - 1) / 2, (shape[1] - 1) / 2
                    f = 1.0 - 0.35 * (((yy - cy) / cy) ** 2 + ((xx - cx) / cx) ** 2) / 2
                    f = (f / f.mean()).astype(np.float32)
                tifffile.imwrite(res / f"ch{c}.tif", 100.0 + (a - 100.0) * f)
        (root / "maps").mkdir()
        np.savez(root / "maps" / "ff.npz", **{f"ch{c}": f for c in range(4)})
        cfg = yaml.safe_load(cfg_path.read_text())
        cfg["defaults"]["measurement"] = {"flatfield": "apply", "flatfield_map": "maps/ff.npz"}
        cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False))
        img_cfg = {**cfg["defaults"], "_root": str(root),
                   "measurement": {**cfg["defaults"]["measurement"],
                                   "background": {"min_free_px": 200, "min_free_region_um2": 20}}}
        for res in sorted((root / "zmax").glob("Point*_Seq*")):
            if res.is_dir():
                assert ms.measure(res, img_cfg, "2d", saturation_value=65535)
        assert _run(cfg_path) == 0
        _CACHE["ff"] = root
    return _CACHE["ff"]


def test_flatfield_corrected_values_are_the_ones_used():
    """With ``flatfield: apply`` the audit reads the corrected values, keeps the
    uncorrected ones beside them (``v3_unc``, ``m_<comp>_unc``), and reports the
    uncorrected alternative in the sensitivity table (MEASUREMENT.md 5.4)."""
    root = _flatfield_experiment()
    out = root / "analysis_2d"
    inten = pd.read_parquet(out / "intensities.parquet")
    assert inten["flatfield_applied"].all()
    assert "v3_unc" in inten and inten["v3_unc"].notna().any()
    unc_cols = [c for c in inten.columns if c.endswith("_unc") and c.startswith("m_")]
    assert unc_cols and "floor_unc" in inten
    sox = inten[inten["marker"] == "SOX2"]
    # corrected and uncorrected differ per cell, and the primary column is the corrected one
    d = (sox["v3"] - sox["v3_unc"]).abs()
    assert d.notna().any() and d.max() > 1.0
    sens = pd.read_csv(out / "tables" / "sensitivity_SOX2.csv")
    off = sens[sens["alternative"].str.startswith("flat field off")]
    assert len(off) == 1 and not off["is_primary"].any()
    # the gate is the readout the correction is for: it must actually move
    primary = sens[sens["alternative"].str.endswith("(primary compartment)")]
    assert abs(float(off["gate_negative_p99"].iloc[0]) -
               float(primary["gate_negative_p99"].iloc[0])) > 1.0


def test_flatfield_keeps_the_known_answers():
    """Correcting a dimmed image must return the truth the even field gives."""
    root = _flatfield_experiment()
    c = pd.read_csv(root / "analysis_2d" / "tables" / "conditions.csv") \
        .set_index(["marker", "condition"])
    for dose, truth in sf.POS_FRAC.items():
        got = c.loc[("SOX2", dose), "positive_fraction"]
        assert abs(got - truth) < 0.08, (dose, got, truth)
