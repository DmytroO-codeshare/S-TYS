# Reproducing the paper

Scripts and data behind Y. Beygelzimer, D. Orlov, *System of Thick Yield
Surfaces for Architecting Rheology in Heterostructured Materials*, Scripta
Materialia (manuscript SMM-26-1289, revision R1).

Install first, from the repository folder:

```bash
python -m pip install -e ".[paper]"
```

The scripts also run without installation; they then use `../src`.

## Files

| file | content |
|---|---|
| `calibrate_voce.py` | identification of the six hardening parameters against the in-situ data (Section 2 and Table 1 of the paper) |
| `production_v2.py` | the production run of the submitted version: tension curves and stress partitioning (Figs 2 and 3), loading paths at equal von Mises stress, Taylor factors, comparison with homogeneous reference materials, HDI back stress |
| `revision_simulations.py` | every simulation added in revision R1, studies A to H (below) |
| `cloud_structure_paths.py` | shape, orientation and mutual arrangement of the stress clouds for the three loading paths (Section S3, "Structure of the clouds") |
| `two_level_and_robustness.py` | two-level hierarchy, one hardening law shared by both constituents, plastic accommodation, comparison on the lattice-strain measure (Sections S5 and S6) |
| `make_figures.py` | Figs 2, 3, 4, S1 and the graphical abstract as PDF, TIFF and PNG |
| `sl2023_epsrms_bound.csv` | upper bound on the cloud width, E ε*_rms, digitised from the same study [1] |
| `sl2023_clean.json` | macroscopic stress and mean stresses of the fine- and coarse-grained constituents with their spread, digitised by D. Orlov from Sjögren-Levin et al. (2023) [1] |
| `sl2023_homog_refs.json` | tension curves of the homogeneous CG and FG reference materials of the same study [1] |
| `reference_results/` | outputs of full runs of `production_v2.py`, `revision_simulations.py` and `cloud_structure_paths.py`, for comparison |

## Commands and run times

Times are for one core of a recent laptop.

| command | time | writes | reproduces |
|---|---|---|---|
| `python paper/calibrate_voce.py check` | 4 s | (prints) | rms misfit 11.17 MPa at the published parameters |
| `python paper/calibrate_voce.py grid` then `refine` | about 1 h | `gridv.json`, `best_voce.json` | the identification itself |
| `python paper/production_v2.py` | 25 s | `sims/production_v2.json`, `sims/isc_v2.json` | Figs 2 and 3; Section 3 of the submitted version |
| `python paper/cloud_structure_paths.py` | 15 s | `sims/cloud_structure_paths.json` | cloud shapes and orientations for the three paths, Section S3 |
| `python paper/revision_simulations.py --quick` | 3 min | `sims/*.json` | studies A to H with 3 realisations per point |
| `python paper/revision_simulations.py` | 25 min | `sims/*.json` | studies A to H as reported |
| `python paper/two_level_and_robustness.py` | 25 min | `sims/two_level_and_robustness.json` | Sections S5 and S6 |
| `python paper/make_figures.py` | 15 s | `figures/` | Figs 2 to 4, S1, graphical abstract |

## Studies of `revision_simulations.py`

| study | content | output | in the paper |
|---|---|---|---|
| A | loading paths at σ_vM = 330 MPa, 30 realisations | `A_paths.json` | Fig. 4; Section S3 |
| B | radial-path angle sweep (20 realisations); comparison at equal plastic strain | `B_angle_sweep.json` | Fig. 4c |
| C | one-at-a-time sensitivity of the path dependence, 21 settings, 10 realisations | `C_path_sensitivity.json` | Table S4 |
| D | constituent fraction at fixed stress (30) and at equal plastic strain (20) | `D_fraction.json` | Section S4 |
| E | convexity of thick-yield-surface boundaries and of macroscopic offset yield loci | `E_convexity.json` | Section S1 |
| F | grain-size distribution and interface-affected zone | `F_grainsize.json` | Section S5 |
| G | identifiability: sensitivity matrix, singular values, linearised covariance | `G_identifiability.json` | Section S2 |
| H | extrapolation along the poorly constrained direction | `H_extrapolation.json` | Section S2 |

`revision_simulations_log.txt` is the printed log of the full run, with the
headline numbers of every study.

## How exactly the numbers reproduce

The model is deterministic for a given seed, so a run on another machine
gives the same numbers up to floating-point round-off.

* `calibrate_voce.py check` returns 11.17 MPa, the value of Table 1.
* `production_v2.py` reproduces the tension curves stored with the submitted
  version to within 10⁻⁵ MPa. Its loading-path results differ from the stored
  ones by less than 0.5 MPa; we have not traced the origin of this
  difference. The revised paper quotes the loading-path numbers of study A
  (30 realisations), not these.
* The reference outputs of `revision_simulations.py` and `two_level_and_robustness.py` in `reference_results/`
  come from a full run of this repository's version.

Figs S2 to S6 were plotted outside the package from these outputs. The numerical
tables behind every figure of the paper are also in the
spreadsheet `TYS_bimodal-R1_source_data.xlsx` of the Supplementary Material.

## Reference

1. E. Sjögren-Levin et al., Stress partitioning in harmonic structure
   materials at the early stages of tensile loading studied in situ by
   synchrotron X-ray diffraction, *Scripta Mater.* 226 (2023) 115186.
   https://doi.org/10.1016/j.scriptamat.2022.115186
