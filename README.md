# S-TYS: system of thick yield surfaces for heterostructured polycrystals

[![tests](https://github.com/DmytroO-codeshare/S-TYS/actions/workflows/tests.yml/badge.svg)](https://github.com/DmytroO-codeshare/S-TYS/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Web app](https://img.shields.io/badge/web%20app-open-e4574f.svg)](https://dmytroo-codeshare.github.io/S-TYS/app/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25571611.svg)](https://doi.org/10.5281/zenodo.25571611)

`STYS` is a small Python model of how stress is shared between the
grains of a ductile polycrystal. Each grain deforms by crystallographic slip.
It interacts with the rest of the material through a self-consistent
elastic-plastic law. The model draws the **thick yield surface** of each
constituent, the band between the stress at which its first grain yields and
the stress at which nearly all of its grains have yielded. It also draws the
**internal stress cloud**, the stresses of individual grains.

For heterostructured materials, such as harmonic-structure metals with a
coarse-grained core and an ultrafine-grained shell, the two constituents have
two thick yield surfaces. Together they form a **system of thick yield
surfaces (S-TYS)**. The separation of their stress clouds sets the
hetero-deformation-induced (HDI) back stress, computed grain by grain.

The model is a cellular automata model. It comes in two forms with the same
equations: the Python module
`STYS.py`, for scripted studies, and a **browser app** that needs no
installation: **https://dmytroo-codeshare.github.io/S-TYS/app/**.

![Thick yield surfaces and internal stress clouds of harmonic-structure Ni](docs/img/cs_tys_uniaxial.png)

*Calibrated harmonic-structure Ni loaded in uniaxial tension, before yield
(left) and at 330 MPa (right). Blue circles: coarse-grained (CG) constituent;
orange triangles: ultrafine-grained (UFG) constituent; black square: macroscopic
stress; purple arrow: separation of the cloud centroids. Shaded bands are the thick yield
surfaces; dots are grain stresses. Drawn by `examples/03_thick_yield_surfaces.py`.*

## What it does

* Hierarchical cellular automata model of a polycrystal: FCC, BCC or HCP slip
  systems, random or textured orientations, one or two grain populations,
  one or two levels (random, core-shell or equal structural units).
* Rate-sensitive crystallographic slip, linear or saturating (Voce) hardening
  set separately for each constituent, optional lattice rotations.
* Stress-controlled (soft) and strain-controlled (hard) loading, radial
  loading paths, uniaxial tension under mixed control.
* Thick yield surfaces, internal stress clouds, cloud statistics, offset
  yield loci, pole figures and inverse pole figures.
* Export of the full grain state to CSV or JSON; publication-style plots.
* An interactive browser version with the calibrated parameters of the paper
  as a one-click preset.

It needs only NumPy. Matplotlib is used for plots and SciPy for the scripts
that reproduce the paper.

## Install

```bash
git clone https://github.com/DmytroO-codeshare/S-TYS.git
cd s-tys
python -m pip install -e ".[plot,test]"
python -m pytest            # 33 tests, about 20 s
```

Python 3.9 or later. With [pixi](https://pixi.sh), `pixi run test` sets up
everything in one step. Conda, pixi and no-install options are in
[docs/INSTALL.md](docs/INSTALL.md).

## Quick start

```python
import numpy as np
import STYS as ty

# Harmonic-structure Ni, calibrated parameters of the paper (Table 1)
m = ty.make_model(crystal="FCC", n_sub=216, seed=11, ufg_fract=0.43,
                  tau_cg=43.4, tau_ufg=135.0, hardening="voce",
                  theta_cg=2.65, gsat_cg=0.270, theta_ufg=0.1062, gsat_ufg=0.050)

angle = ty.load_path_snapshot(m, np.diag([1.0, 0, 0]), 330.0)   # radial loading to 330 MPa
st = m.cluster_stats(load_angle=angle)
print(f"plastic strain {100 * st['eps_p']:.2f} %, cloud separation {st['centroid_dist']:.0f} MPa")
# plastic strain 2.02 %, cloud separation 170 MPa

m.export_data("state.csv")                                     # one row per grain
```

A guided tour is in [`examples/quickstart.ipynb`](examples/quickstart.ipynb). The full
interactive notebook, with every option of the model and of the plots, is
[`examples/STYS.ipynb`](examples/STYS.ipynb).

## Web app

[`docs/app/STYS.html`](docs/app/STYS.html) is a single HTML file with the
model in JavaScript. Open it in any modern browser, offline, or use the
hosted copy at https://dmytroo-codeshare.github.io/S-TYS/app/. It has four
tabs: tension curves (with the constituent stresses and the in-situ data of
the paper), offset yield loci, the thick yield surfaces with the stress
clouds under radial loading, and pole figures. The button "Paper parameters"
loads the calibrated harmonic-structure Ni. Each thick yield surface and stress cloud
can be shown, hidden and restyled. Figures export as PNG or JPEG and data as
CSV or JSON.

The app solves the same equations as `STYS.py`, with the same
defaults. `tests/test_web_app.py` runs both codes on identical grain
aggregates and checks that they agree. Orientations are drawn by a different
random generator, so a given seed gives a different, statistically
equivalent aggregate in the two codes.

## Examples

| script | what it shows | time |
|---|---|---|
| [`01_single_phase_taylor_factor.py`](examples/01_single_phase_taylor_factor.py) | tension of a single-phase FCC aggregate; effective Taylor factor between the Sachs and Taylor bounds | 2 s |
| [`02_harmonic_structure_tension.py`](examples/02_harmonic_structure_tension.py) | stress partitioning in harmonic-structure Ni against in-situ diffraction data | 3 s |
| [`03_thick_yield_surfaces.py`](examples/03_thick_yield_surfaces.py) | the S-TYS and the stress clouds before and after yield; CSV and JSON export | 2 s |
| [`04_loading_paths.py`](examples/04_loading_paths.py) | equi-biaxial tension, uniaxial tension and pure shear at equal von Mises stress | 6 s |
| [`05_yield_locus_probe.py`](examples/05_yield_locus_probe.py) | macroscopic offset yield locus and its convexity | 15 s |
| [`quickstart.ipynb`](examples/quickstart.ipynb) | the steps above in a Jupyter notebook | 10 s |
| [`STYS.ipynb`](examples/STYS.ipynb) | the full notebook: hardening, yield loci, Bauschinger effect, plot styles, textures, HCP, the calibrated Ni, two-level aggregates | 30 s |

Times are for one core of a recent laptop.

## Documentation

* [docs/USER_GUIDE.md](docs/USER_GUIDE.md): model equations with every
  parameter, units, the constructor arguments, methods, outputs, the web
  app and the limits of the model.
* [docs/INSTALL.md](docs/INSTALL.md): build and installation instructions.
* [paper/README.md](paper/README.md): how to reproduce the numbers of the paper.
* [docs/PUBLISHING.md](docs/PUBLISHING.md): checklist for a new release.
* [ai-declaration.md](ai-declaration.md): use of generative AI in this repository.

## Repository layout

```
src/STYS.py            the model (one module)
docs/app/STYS.html     the web app (one file, no installation)
tests/                 verification tests (physics) and interface tests
examples/              runnable scripts and a Jupyter notebook
paper/                 scripts and data that reproduce the paper, with reference results
docs/                  user guide, installation, publishing checklist, web app
```

## Reproducing the paper

```bash
python -m pip install -e ".[paper]"
python paper/calibrate_voce.py check          # rms misfit 11.17 MPa at the published parameters
python paper/production_v2.py                 # tension, partitioning, paths, Taylor factors, 25 s
python paper/revision_simulations.py --quick   # studies of revision R1, about 3 min
python paper/revision_simulations.py           # full run, about 25 min
python paper/two_level_and_robustness.py       # two-level hierarchy, robustness, about 25 min
python paper/make_figures.py                   # Figs 2 to 4, S1 and the graphical abstract, 15 s
```

Outputs go to `paper/sims/` and can be compared with `paper/reference_results/`.

## Citing

If you use this code, please cite the paper and the model it implements:

* Y. Beygelzimer, D. Orlov, *System of Thick Yield Surfaces for Architecting
  Rheology in Heterostructured Materials*, Scripta Materialia (under review,
  manuscript SMM-26-1289).
* Y. Beygelzimer, D. Orlov, *S-TYS: system of thick yield surfaces for
  heterostructured polycrystals*, Zenodo (2026).
  https://doi.org/10.5281/zenodo.25571611 (all versions; the record also lists a DOI for each
  release).
* Y.E. Beygelzimer, A.V. Spuskanyuk, The thick yield surface: idea and
  approach for investigating its structure, *Philosophical Magazine A* 79
  (1999) 2437-2459. https://doi.org/10.1080/01418619908214293

GitHub shows a "Cite this repository" button generated from
[CITATION.cff](CITATION.cff).

## Experimental data

`paper/sl2023_clean.json` holds lattice-strain-derived stresses digitised by
D. Orlov from
E. Sjögren-Levin et al., Stress partitioning in harmonic structure materials
at the early stages of tensile loading studied in situ by synchrotron X-ray
diffraction, *Scripta Materialia* 226 (2023) 115186,
https://doi.org/10.1016/j.scriptamat.2022.115186.

## Licence

MIT, see [LICENSE](LICENSE). Generative AI was used under the authors'
direction to generate the code and documentation; see
[ai-declaration.md](ai-declaration.md).

## Contact

Dmytro Orlov, Lund University (LTH), Sweden. Questions and bug reports:
please open an [issue](https://github.com/DmytroO-codeshare/S-TYS/issues).
