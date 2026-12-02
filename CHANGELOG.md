# Changelog

All notable changes to analysis_pipeline_v2. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the version
numbers follow [semantic versioning](https://semver.org) (see CONTRIBUTING.md).
Each entry says when a change alters numbers in existing results.

## [Unreleased]

## [3.0.1] - 2026-12-02

Flat-field fixes. Nothing changes for a run that leaves `measurement.flatfield`
at its default (`qc`) or sets `none`: those plates are not even re-measured.

### Fixed (alters numbers, only with `flatfield: apply`)
- **The corrected values are now the ones used.** `apply` wrote
  `<comp>__ch<c>__mean_ff` per image, but every downstream step kept reading the
  uncorrected `__mean`, so turning the correction on changed nothing in any
  table, gate or figure. The audit now reads the corrected mean and a corrected
  floor, and keeps the uncorrected values beside them: `m_<comp>_unc`,
  `floor_unc` and `flatfield_applied` in `intensities.parquet`, the primary
  value without the correction as `v3_unc`, and one `flat field off, bgsub
  <comp>` row in each `sensitivity_<marker>.csv` (MEASUREMENT.md Section 5.4).
  `v3_unc` is a diagnostic column and can never be selected as a `space`.
- **The floor is corrected too** (`floor_ff__ch<c>`). The optical and tissue
  haze is shaped by the illumination exactly as the signal is, so subtracting an
  uncorrected floor from a corrected mean left a position-dependent residue.
- **Spot candidates are detected on the corrected image.** The spot score is a
  local contrast in units of the channel's noise, so on an uncorrected image a
  dim corner yields fewer spots than an equally spotty center: counting puncta
  that way manufactures a radial gradient in spot density. Spot contributions
  are measured on the corrected image as well, so spot-free means stay exact.
- **Distance profiles use the corrected image** (ring edges, radial readouts).
  The flat-field QC grid still uses the uncorrected one: it exists to estimate
  the illumination, which a correction would erase.
- **`flatfield_map` and `background.dark_frame` resolve against the config's
  folder**, like every other path in the config, instead of the working
  directory of the process. A map that cannot be found is now a warning in
  `measurement.json` and in the log, and the image is measured uncorrected
  rather than reported as corrected.
- Re-measuring is scoped: the settings hash carries a flat-field revision only
  when the mode is `apply`, so `qc` and `none` plates keep their extractions.
  A plate measured with `apply` before 3.0.1 is re-measured on the next run.

### Added
- `tests/test_measurement.py`: a dimmed field with a known map is recovered
  (corrected means and corrected floor), a missing map warns instead of
  crashing, and the hash changes only under `apply`.
- `tests/test_measurement_e2e.py`: the synthetic experiment dimmed by a known
  map and run with `flatfield: apply` keeps the known answers, writes the
  uncorrected companions, and reports the uncorrected alternative with a moved
  gate.

## [3.0.0] - 2026-11-30

**Major release: how each marker's number is defined has changed.** Results of
an existing config change unless it sets `downstream.measurement.preset:
legacy_v2`, which reproduces 2.0.1 exactly (checked table by table on real
plates, `docs/MEASUREMENT.md` Section 13). The reasons, the rules and the
evidence are in `docs/MEASUREMENT.md`.

### Changed (alters numbers)
- **Default readout is background-subtracted, audited per marker.** The new
  `measurement` step (after `assemble`) decides for each marker and projection:
  the stain class (nuclear, shuttling, nuclear pool, secreted, membrane), the
  compartment (the erosion depth where the value plateaus; `corezt` for
  β-catenin; the cytoplasmic ring for secreted ligands), whether bright spots are
  removed (only when their density does not follow the condition), and whether
  dividing by the nuclear stain helps (only when more than half of the DAPI
  variation is shared with the marker, β > ½). Gates, fractions, profiles and
  tests then use the audited value. `default_space` applies only under
  `legacy_v2`; a `space:` written for a marker in `downstream.markers` still wins.
- Nuclei touching the image border, and nuclei with more than 1 % of their
  compartment voxels at the detector ceiling, get no v3 value
  (`exclude_border`, `saturation_max_fraction`).
- Signaling markers (SMADs, β-catenin): `nuc_bgsub` / `nc_ratio` now come from the
  v3 measurement (per-plane floor, compartment means, own-channel cell bodies);
  the v2 values are kept as `nuc_bgsub_v2` / `nc_ratio_v2`, and the per-image
  `signaling` step skips images that carry a v3 measurement.

### Fixed
- `aggregate` crashed when the plate map's condition column was itself named
  `condition` (the key was grouped twice).

### Added
- Per-image measurement (Phase 1, in `extract`; schema 2): every compartment of
  every channel, offset and per-plane floor with their estimators, field regime,
  cell-body masks, spot candidates, distance profiles, flat-field QC grids,
  optional junction / cytosol split (`junction_channels`).
- Plate audit outputs: `measurement_decisions.json`, `tables/measurement_audit.csv`,
  `background.csv`, `measurement_regimes.csv`, `tissue_floor.csv`,
  `sensitivity_summary.csv` and `sensitivity_<marker>.csv` (headline numbers under
  every alternative definition, flagged when a conclusion changes),
  `flatfield_qc.csv` with `flatfield_map_<projection>.npz` (usable as
  `measurement.flatfield_map`), `cross_channel.csv`, `covariate_slopes.csv`,
  `ring_edges.csv`, `blank_fields.csv`, `figures/measurement/`.
- Plate-level checks that came out of the regression on real plates: a mixed
  field whose cell-free floor is out of line with the plate's reference fields
  (empty planes, sparse fields) gets the plate haze (`floor_corrections.csv`;
  AW65); debris drops a field only if it is an outlier within its own condition;
  the sensitivity order flag is calibrated on the primary's split-half noise.
- Report section *Measurement decisions and their consequences*, first in
  `report.html`.
- Decisions frozen in `measurement_frozen.yaml` beside `config.yaml` after the
  first run; reused on reruns, with a warning when a fresh audit disagrees.
- Plate-map keys `secondary_only: true` and `unstained: true` (optional sources of
  the tissue floor).
- GUI: *How markers are read* (audited v3 / as in v2.0.1), a stain-class column
  and the v3 spaces in the marker table, the frozen decisions, and the audit
  settings under *Images & segmentation*.
- Tests: the audit rules on constructed data with known answers; end to end in
  both presets.

### Added earlier in this cycle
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
