# Changelog

All notable changes to this project are listed here. Versions follow
[semantic versioning](https://semver.org/).

## [1.1.1] - 2026-12-26

Metadata only. The model, the scripts, the tests and all results are those of
1.1.0.

### Added
- Zenodo DOI in `README.md` and `CITATION.cff`: https://doi.org/10.5281/zenodo.25571611
  for all versions, https://doi.org/10.5281/zenodo.25571612 for 1.1.0.

### Changed
- Links follow the name of the repository, `S-TYS`.

### Removed
- `.DS_Store` files.

## [1.1.0] - 2026-12-23

First public release, published on GitHub and Zenodo with the tag `S-TYS`.

Accompanies the final revision R1 of manuscript SMM-26-1289. No result of
release 1.0.0 changes: one-level models give bit-identical grain stresses.

### Changed
- The module `thick_yield.py` is now `STYS.py` (`import STYS`); the web app is
  `docs/app/STYS.html`. `docs/app/index.html` forwards to it, so the published
  address does not change.
- Colours and symbols of every plot, of the web app and of the notebooks follow
  the figures of the paper: CG blue circles, UFG orange triangles, macroscopic
  stress black squares, separation purple (`STYS.PALETTE`, `STYS.MARKERS`).
- `plot_tls_isc` is called `plot_tys_isc`; the old name still works.
- For two-level models, class means, centroids and the outer boundary are
  weighted by grain volume. Version 1.0.0 counted grains, which is wrong when
  grains of the two levels differ in volume.

### Added
- `topology="core-shell"` and `"units"`, `a_accom2`, `plastic_accom`,
  `separation_tensor()`, `class_mean()`, `grain_weights()`,
  `accommodation_factor()`.
- Web app: the plot-style controls of the earlier version 6 (visibility,
  colour, dash pattern, shading and marker of each constituent, percentile of
  the outer boundary, single grains by index), centroids and separation arrow,
  two-level arrangements. It opens with the calibrated Ni.
- `examples/STYS.ipynb`: the full interactive notebook of version 6, extended
  by the calibrated Ni and by two-level aggregates.
- `paper/two_level_and_robustness.py`, `paper/make_figures.py`,
  `paper/sl2023_epsrms_bound.csv`.
- Tests: 33 (was 29).

## [1.0.0] - 2026-12-11

First public release, accompanying revision R1 of manuscript SMM-26-1289
(Scripta Materialia).

### Model (`src/thick_yield.py`)
- Same physics and numerics as the version used for every result of the
  manuscript and its Supplementary Material.
- Fixed: `CellularPolycrystal.hardening_parameters()` raised `TypeError`
  under NumPy 2 because it converted a one-element array to `float`. The
  method only reports parameters; no computed result changes.

### Added
- Web app `docs/app/index.html`: the model in JavaScript, in one HTML file,
  published with GitHub Pages. Compared with the earlier conference version
  it adds per-constituent Voce hardening, the calibrated parameters of the
  paper as a preset, thick-yield-surface bands, constituent stresses and the
  in-situ data on the tension curve, and the rotation threshold and
  fractal fraction of `thick_yield.py`.
- `tests/test_web_app.py`: runs the web app's model under Node.js on the same
  aggregates as `thick_yield.py` and checks agreement (3 tests).
- `.zenodo.json` and ORCID iDs for the Zenodo archive.
- Packaging (`pyproject.toml`), `requirements.txt`, `environment.yml`,
  `pixi.toml`.
- Interface tests (`tests/test_api.py`, 14 tests) beside the 12 verification
  tests of Table S6 of the Supplementary Material.
- Five example scripts and a Jupyter quick-start notebook.
- User guide, installation guide and publishing checklist in `docs/`.
- `paper/calibrate_voce.py` and `paper/production_v2.py`: the calibration
  and production scripts of the paper with relative paths; a `check` stage
  for the calibration.
- `paper/cloud_structure_paths.py`: shape, orientation and mutual arrangement of
  the stress clouds for the three loading paths (Supplementary Section S3).
- `paper/reference_results/`: outputs of full runs of the paper scripts.
- Continuous integration on Linux, Windows and macOS.
