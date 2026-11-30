# Changelog

All notable changes to analysis_pipeline_v2. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the version
numbers follow [semantic versioning](https://semver.org) (see CONTRIBUTING.md).
Each entry says when a change alters numbers in existing results.

## [Unreleased]

### Added
- **Measurement v3, Phase 1** (`docs/MEASUREMENT.md`). The `extract` step now also
  measures every nucleus in every compartment of every channel (whole, rim, eroded
  cores, corezt, ring, territory, cell-body-restricted ring and territory, cap),
  records per-nucleus geometry (volume, planes, stacked fraction, height,
  neighbors, border), estimates the camera offset and the per-plane floor with the
  estimator used (dark frame, empty planes, cell-free pixels), classifies the field
  regime (sparse / mixed / confluent), and detects bright-spot candidates with
  their contribution to every compartment so spot-free values can be computed for
  any threshold. 2-D runs on z-stacks measure on the mean over the tissue slab.
  Optional flat-field correction from a scope-level map (`flatfield: apply`).
  New outputs per image: `measurement_cells.parquet`, `measurement_spots.parquet`,
  `measurement_spot_contrib.parquet`, `measurement.json`; own checkpoint
  (`.measured`) and settings hash. New config block `defaults.measurement`, shown
  in the GUI (Analysis settings → Images & segmentation → measurement).
  **No existing output changes**: `per_nuclei_intensities.joblib` is identical.
- `docs/MEASUREMENT.md`: design draft of the measurement model for the next major
  release (background terms and estimators, order of operations, compartments,
  stain classes, the DAPI-correction audit rule, sampling-dependent capabilities,
  2-D projections, artifact and spot rules, decision log, proposed configuration
  and regression targets). Documentation only; no behavior changes.

## [2.0.1] - 2026-11-12

### Fixed
- Power tables were optimistic for small designs: the minimum detectable
  difference is a t-test calculation, but the comparisons are permutation tests,
  which with E vs E replicates cannot go below p = 2 / C(2E, E) (0.1 for 3 vs 3).
  `effects_power.csv` now carries `smallest_possible_p` and
  `permutation_can_reach_alpha`; the power for a target effect is 0 where alpha
  cannot be reached, and the power figure draws those points hollow.
  **Rerun `effects`** to update existing power tables; no other numbers change.
- `docs/STATISTICAL_METHODS.md` said the size filter drops merged nuclei. It only
  removes masks that are too small; merges stay and must be checked on the overlays.

## [2.0.0] - 2026-11-12

First version under version control. Version 2 of the confocal field pipeline,
including the 2026-11 changes listed in `KR/TODO_item8_analysis_pipeline_v2_proposals.md`.

### Pipeline
- Per-image steps `load`, `segment` (Cellpose-SAM, 2-D or 3-D), `extract`, each
  checkpointed; new masks make the extracted intensities stale.
- Downstream steps `assemble`, `qc`, `thresholds`, `gating`, `aggregate`,
  `distributions`, `composition`, `joint`, `plate`, `trends`, `effects`,
  `signaling`, `report`, with config-aware checkpoints.
- Positivity gates from each marker's own negative control (P99), or a checked
  two-component mixture; graded bands and co-expression.

### Added 2026-11
- Replicate unit chosen from the design (`stats.replicate`: field, well or
  experiment) and stated in every table and the report.
- Exact or Monte-Carlo permutation tests with their smallest possible p, Welch
  CI and Hedges' g; factor effects use the same tests.
- `effects` step: variance components, effects, dose trends, power.
- Signaling readouts (nuclear, N:C) relative to the reference wells; never gated
  unless asked.
- Saturated-nucleus filter, histone guard, normalization captions on figures.
- `exclude_markers` by name, `downstream.skip_steps`, `results_dir: auto`
  (`analysis_2d` / `analysis_3d`), comment-keeping GUI saves, `hpc/run.sh` with
  automatic downstream submission and `MP_<NAME>` one-off overrides.
- Plain-language `docs/STATISTICAL_METHODS.md`.

### Changed
- p-values now come from permutation tests on replicate means; with few
  replicates they are larger than before (and say their floor). Gates, positive
  fractions and medians are unchanged (checked on the 20261027 plate).
- Doses sort as numbers on every axis.
- Field QC compares a field only with fields of the same dataset, segmentation
  mode and condition.

### Version tracking
- `VERSION` file; `python main.py --version`; every run logs the version and git
  commit; downstream writes `pipeline_version.json` and shows the version in the
  report header.

### Fixed
- Report navigation links were printed as literal HTML.
- `check` assumed different default control classes than the analysis.
- Signaling background in fields with no cell-free pixels took its noise from
  the whole image (same fix as micropattern_pipeline 1.0.0).
