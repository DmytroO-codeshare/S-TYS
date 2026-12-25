# User guide

This guide describes what `STYS` computes, how to set it up, and what
it returns. Section 1 gives the equations, with every parameter explained.
Sections 2 to 6 are the practical reference. Section 7 describes the web
app. Section 8 lists the limits of the model.

Contents

1. [The model](#1-the-model)
2. [Units and conventions](#2-units-and-conventions)
3. [Building a model: constructor arguments](#3-building-a-model-constructor-arguments)
4. [Loading](#4-loading)
5. [Read-outs and export](#5-read-outs-and-export)
6. [Plotting](#6-plotting)
7. [The web app](#7-the-web-app)
8. [Limits of the model and good practice](#8-limits-of-the-model-and-good-practice)
9. [References](#9-references)

---

## 1. The model

### 1.1 Structure

The representative volume element (RVE) is a tree of cells [1]. The root cell
(level 0) is the RVE. With `depth=1` it holds `n_sub` simple cells, each a
single crystal ("grain") of equal volume. With `depth=2`, a fraction
`fractal_fraction` of the level-1 cells are themselves complex and hold
`n_sub` sub-grains each. Section 1.8 describes two-level aggregates of two
constituents. Grains have no neighbours in space: each interacts
only with its parent cell, through the law in Section 1.3.

A bimodal (heterostructured) material is set by `ufg_fract`, the number
fraction f of grains drawn at random to form the ultrafine-grained (UFG)
constituent. The rest form the coarse-grained (CG) constituent. The two
constituents differ in initial critical resolved shear stress and may harden
differently.

### 1.2 Crystallographic slip

Each slip system a of a grain has a unit slip-plane normal **m**ᵃ and a unit
slip direction **s**ᵃ. Its Schmid tensor and spin tensor are

  **P**ᵃ = sym(**s**ᵃ ⊗ **m**ᵃ),  **W**ᵃ = skew(**s**ᵃ ⊗ **m**ᵃ).  (G1)

The resolved shear stress on system a is τᵃ = **P**ᵃ : **σ**, with **σ** the
grain stress rotated into the crystal frame by the orientation matrix **R**.
The plastic stretching and plastic spin of the grain are

  **D**ᵖ = Σₐ **P**ᵃ γ̇ᵃ,  **W**ᵖ = Σₐ **W**ᵃ γ̇ᵃ.  (G2)

The slip rate follows a rate-sensitive power law [2]:

  γ̇ᵃ = γ̇₀ sign(τᵃ) |τᵃ / τ_cᵃ|^(1/η).  (G3)

* γ̇₀ (`gdot0`, default 1): reference slip rate. Time is dimensionless, so
  γ̇₀ = 1 sets the time scale.
* τ_cᵃ: current critical resolved shear stress of system a, MPa.
* η (`eta`, default 0.05): strain-rate sensitivity. The stress exponent is
  m = 1/η = 20. Larger m
  makes the response closer to rate-independent; m = 20 is a common choice
  in rate-sensitive crystal plasticity.

For numerical stability of the explicit scheme, |γ̇ᵃ| is capped at 2γ̇₀.

Slip-system catalogues (`crystal`):

| crystal | systems | relative strength |
|---|---|---|
| `"FCC"` | 12 {111}⟨110⟩ | all 1 |
| `"BCC"` | 12 {110}⟨111⟩ | all 1 |
| `"HCP"` | 3 basal ⟨a⟩, 3 prismatic ⟨a⟩, 6 pyramidal-II ⟨c+a⟩ (Mg-type, c/a = 1.624) | 1, 8, 15 |

### 1.3 Grain interaction: the self-consistent law

The stress of a cell differs from that of its parent in proportion to the
difference of their plastic strains (Kröner's law [3], used in this form in
[1]):

  **σ**ᵢ = **σ**_parent + L (**ε**ᵖ_parent − **ε**ᵖᵢ),  (G4)

  L = 2αμ(1 − β),  β = 2(4 − 5ν) / [15(1 − ν)].  (G5)

* **σ**ᵢ, **ε**ᵖᵢ: stress and accumulated plastic strain of cell i.
* μ (`mu`, default 80 000 MPa): shear modulus. The default suits Ni.
* ν (`nu`, default 0.3): Poisson's ratio.
* β: Eshelby factor of a spherical inclusion in an isotropic matrix [3];
  β = 0.476 for ν = 0.3.
* α (`a_accom`, default 1): accommodation factor. α = 1 is Kröner's purely
  elastic accommodation, the stiffest coupling. α < 1 represents plastic
  accommodation, which softens the coupling.
* L: accommodation modulus, stored as the attribute `M`. With the defaults,
  L = 83.8 GPa.

The plastic strain of a complex cell is the volume average of the plastic
strains of its children. Eq. (G4) holds exactly at every step. Averaged over
the grains, the local stresses return the applied (macroscopic) stress. With
Δσ the difference of the mean stresses of the UFG and CG grains (the
separation of the two stress clouds), the mean CG stress lies −f Δσ from the
macroscopic stress and the mean UFG stress (1 − f) Δσ from it; f Δσ is the
HDI back stress. `tests/test_STYS.py` checks both identities.

### 1.4 Strain hardening

Two laws are available, set by `hardening`.

**Linear** (`hardening="linear"`, the law of [1]):

  τ_cᵃ = τ_c0 [1 + C₁ γᵃ + C₂ Σ_{b≠a} γᵇ].  (G6)

* τ_c0: initial critical resolved shear stress (`tau_c0`, or `tau_cg` and
  `tau_ufg` for the two constituents), MPa.
* γᵃ: accumulated slip on system a, dimensionless.
* C₁ (`C1`, default 1.0): self-hardening coefficient.
* C₂ (`C2`, default 1.4): latent-hardening coefficient. Latent-hardening
  ratios C₂/C₁ above one, of this order, are measured in FCC single
  crystals [4].
* `C1_cg`, `C2_cg`, `C1_ufg`, `C2_ufg` override C₁ and C₂ for one
  constituent.

**Voce, saturating** (`hardening="voce"`, used for the paper):

  τ_cᵃ = τ_c0 [1 + Θ (1 − exp(−Γ / Γ_sat))],  Γ = Σ_b γᵇ.  (G7)

* Γ: total accumulated slip of the grain. Hardening is isotropic within a
  grain: all systems harden equally.
* Θ (`theta_cg`, `theta_ufg`, default 1.0): saturation amplitude. The
  critical stress saturates at τ_c0 (1 + Θ).
* Γ_sat (`gsat_cg`, `gsat_ufg`, default 0.05): accumulated slip at which
  saturation is approached; the initial hardening rate is τ_c0 Θ / Γ_sat.

The saturating form follows Voce [5]; for the physics of saturating
hardening in FCC metals see [6]. For Γ ≪ Γ_sat, Eq. (G7) reduces to Eq. (G6)
with C₁ = C₂ = Θ / Γ_sat.

### 1.5 Lattice rotation and moment stresses

With `rotations=True` (default) the model follows [1]. The difference
between the plastic spin of a grain and that of its parent accumulates as an
elastic tilt **Φ**. The tilt produces an antisymmetric moment stress of
magnitude (m_rot / l) |**Φ**|, which acts on slip. When a component reaches
m_rot |Φᵢ| ≥ θ_c, the lattice rotates by that component and the tilt is
released.

* `m_rot` (default 5 × 10⁻⁵ MPa·m) and `l_unit` (default 5 × 10⁻⁷ m): the
  moment modulus and the unit length. Their ratio, 100 MPa per radian, sets
  the moment stress.
* `theta_c` (default 10⁻⁴ MPa·m): the threshold moment for a lattice rotation.

The paper used these defaults. Set `rotations=False` to switch the mechanism
off.

### 1.6 Loading

*Soft* (stress) control applies a stress increment Δ**σ**₀ to the RVE at each
step. *Hard* (strain) control applies a total strain increment Δ**ε**₀; the
stress increment follows from isotropic elasticity [1]:

  Δ**σ**₀ = 2μ Δ**ε**ᵉ + λ tr(Δ**ε**ᵉ) **I**,  Δ**ε**ᵉ = Δ**ε**₀ − **D**ᵖ₀ Δt,
  λ = 2μν / (1 − 2ν).  (G8)

### 1.7 Thick yield surfaces and stress clouds

In the (σ_xx, σ_yy) section, every slip system of every grain gives a pair of
yield lines A σ_xx + B σ_yy = ±τ_c, with A = P_xx and B = P_yy of its Schmid
tensor in the sample frame. For a set of grains (one constituent, or all):

* the **inner boundary** is the locus where the first grain of the set yields.
  It is the intersection of convex polygons and is therefore convex;
* the **outer boundary** is the locus where a given percentile (default
  95 %) of the grains of the set have yielded. It shows how yielding spreads
  through the set and need not be convex;
* the **thick yield surface** is the band between the two;
* the **internal stress cloud** is the set of grain stress points.

Neither boundary is a macroscopic yield surface. The macroscopic offset yield
locus is obtained by probing (`probe_yield_surface`) and is convex within
numerical accuracy (Section S1 of the Supplementary Material of the paper).

### 1.8 Two-level aggregates

`topology` sets how two constituents share the two levels:

| `topology` | level 1 | level 2 |
|---|---|---|
| `"random"` (default) | simple and complex cells, `fractal_fraction` complex | UFG grains drawn at random from all grains |
| `"core-shell"` | round(f `n_sub`) UFG grains, the skeleton | CG grains inside the other cells, the cores |
| `"units"` | `n_sub` equal structural units | round(f `n_sub`) UFG sub-grains in every unit |

**An arrangement alone changes nothing.** Eq. (G4) is linear. With the same L
on both levels the level-1 terms cancel:

  **σ**_grain = **σ**_RVE + L (**ε**_RVE − **ε**_cell) + L (**ε**_cell − **ε**_grain) = **σ**_RVE + L (**ε**_RVE − **ε**_grain).  (G9)

The two-level aggregate is equivalent to a one-level aggregate of the same
grains (`test_two_level_hierarchy_equivalent_to_one_level`). Differences
between runs are sampling. An arrangement acts only if a sub-grain is
accommodated differently inside its cell, `a_accom2` ≠ `a_accom`.
`paper/two_level_and_robustness.py` quantifies this for the calibrated Ni.

Grains of a two-level aggregate differ in volume. Class means, centroids and
the outer boundary are weighted by volume. Python runs `n_sub`² grains, so
choose `n_sub` between 27 and 60. The web app limits two-level models to 64
cells.

### 1.9 Plastic accommodation

`plastic_accom=True` multiplies L by the secant factor of Berveiller and
Zaoui [8], 1 / (1 + 3με/2σ), with ε and σ the von Mises plastic strain and
stress of the RVE. The factor falls to about 0.1 at 2 % strain. The paper uses
Kröner's elastic accommodation, the default.

---

## 2. Units and conventions

| quantity | unit |
|---|---|
| stresses, moduli, τ_c | MPa |
| strains, slip, Θ, Γ_sat | dimensionless |
| time, Δt | dimensionless; one unit = 1/γ̇₀ |
| angles in `load_angle` | radians, in the (σ_xx, σ_yy) plane |

Tensors are 3 × 3 NumPy arrays in the sample frame, x, y, z. Tension is
positive. "Equivalent plastic strain" is the accumulated von Mises
equivalent, ∫ (2/3 **D**ᵖ:**D**ᵖ)^½ dt.

Random orientations and the choice of UFG grains come from `seed`. Two models
with the same arguments and seed are identical. Different seeds give
different realisations; average several (Section 8).

---

## 3. Building a model: constructor arguments

Create a model with `ty.make_model(**kwargs)`. It returns a
`CellularPolycrystal` and remembers the arguments, which
`probe_yield_surface` needs to rebuild fresh copies.

| argument | default | meaning |
|---|---|---|
| `crystal` | `"FCC"` | slip-system catalogue: `"FCC"`, `"BCC"`, `"HCP"` |
| `n_sub` | 27 | grains per complex cell (the paper uses 216) |
| `depth` | 1 | levels of the hierarchy, 1 or 2 |
| `fractal_fraction` | 0.0 | with `depth=2`, probability that a level-1 cell is complex |
| `topology` | `"random"` | arrangement of two constituents on two levels, Section 1.8 |
| `a_accom2` | None | accommodation factor of a sub-grain inside its cell; None = `a_accom` |
| `plastic_accom` | False | secant plastic accommodation, Section 1.9 |
| `seed` | 0 | random seed for orientations and UFG selection |
| `tau_c0` | 100.0 | initial critical resolved shear stress, MPa (single phase) |
| `ufg_fract` | 0.0 | number fraction f of UFG grains; 0 = single phase |
| `tau_cg`, `tau_ufg` | `tau_c0` | initial critical stress of CG and UFG grains, MPa |
| `hardening` | `"linear"` | `"linear"`, Eq. (G6), or `"voce"`, Eq. (G7) |
| `C1`, `C2` | 1.0, 1.4 | self and latent hardening, Eq. (G6) |
| `C1_cg`, `C2_cg`, `C1_ufg`, `C2_ufg` | None | per-constituent overrides of C₁, C₂ |
| `theta_cg`, `theta_ufg` | 1.0 | Voce amplitude Θ, Eq. (G7) |
| `gsat_cg`, `gsat_ufg` | 0.05 | Voce saturation slip Γ_sat, Eq. (G7) |
| `eta` | 0.05 | rate sensitivity η; exponent m = 1/η, Eq. (G3) |
| `gdot0` | 1.0 | reference slip rate γ̇₀, Eq. (G3) |
| `a_accom` | 1.0 | accommodation factor α, Eq. (G5) |
| `mu`, `nu` | 80 000, 0.3 | shear modulus (MPa) and Poisson's ratio |
| `rotations` | True | lattice rotations and moment stresses, Section 1.5 |
| `m_rot`, `theta_c`, `l_unit` | 5e-5, 1e-4, 5e-7 | moment modulus (MPa·m), threshold (MPa·m), unit length (m) |
| `texture` | None | None or `"random"`, or a preset: `cube`, `goss`, `brass`, `copper`, `s`, `alpha-fibre`, `gamma-fibre`, `shear-A`, `shear-B`, `shear-C`, `basal`, `fibre-1010` |
| `texture_spread` | 10.0 | Gaussian scatter about the preset, degrees |
| `textured` | False | legacy switch for an exact cube texture |

### The calibrated set of the paper (harmonic-structure Ni)

```python
PARAMS = dict(crystal="FCC", n_sub=216, ufg_fract=0.43,
              tau_cg=43.4, tau_ufg=135.0, hardening="voce",
              theta_cg=2.65, gsat_cg=0.270,
              theta_ufg=0.1062, gsat_ufg=0.050)
# realisations: seed = 3, 11, 23; strain increment 1e-4
```

Section S2 of the Supplementary Material of the paper shows which
combinations of these parameters the calibration data constrain.

---

## 4. Loading

| call | control | what it does |
|---|---|---|
| `m.step(dsig0, dt)` | stress | one increment `dsig0` (3 × 3, MPa) over time `dt` |
| `m.step_hard(deps0, dt)` | strain | one increment of total strain, Eq. (G8); returns the stress increment |
| `m.load_path(direction, sig_target, dsig=2.0, dt=2e-4, sig_max=None)` | stress | radial loading along `direction` in steps of `dsig` until the accumulated amplitude reaches `sig_target`; a negative target reverses |
| `ty.load_path_snapshot(m, direction, sigma_target, dsig=2.0, dt=2e-4)` | stress | radial loading along the normalised `direction` up to the projection `sigma_target`; repeated calls continue the same path; returns the loading angle |
| `m.uniaxial_hard(eps_max=0.10, deps=2e-4, record=True)` | mixed | tension along z with σ_xx = σ_yy = 0; returns arrays of strain and σ_zz |
| `m.probe_yield_surface(n_dirs=36, tol=1e-3, dsig=2.0, dt=2e-4, sig_max=1500, callback=None)` | stress | offset yield locus in the (σ_xx, σ_yy) plane: a fresh model per direction, loaded until the equivalent plastic strain reaches `tol`; returns an (n_dirs, 2) array |

Choosing the increments. Under stress control, `dsig` = 1 to 2 MPa with
`dt` = 2 × 10⁻⁴ is converged for the calibrated set. Under strain control,
use `dt = deps / gdot0`. The paper uses `deps` = 10⁻⁴. Halving the increment
changes the uniaxial stress at 4 % strain by less than 1 % (verification
test `test_time_step_converged`).

To load to a given von Mises stress or plastic strain, step until the
condition holds:

```python
d = direction / np.linalg.norm(direction)
while m.eps_p_eq < 0.02:            # 2 % equivalent plastic strain
    m.step(d * 1.0, 2e-4)
```

---

## 5. Read-outs and export

### State attributes

| attribute | shape | content |
|---|---|---|
| `sigma` | (n_cells, 3, 3) | stress of every cell; `sigma[0]` is the macroscopic stress |
| `Ep` | (n_cells, 3, 3) | accumulated plastic strain of every cell |
| `D`, `Wp` | (n_cells, 3, 3) | current plastic stretching and spin |
| `sidx` | (n_grains,) | indices of the simple cells (grains) in the cell arrays |
| `weight` | (n_cells,) | volume fraction of each cell |
| `is_ufg` | (n_grains,) | True for UFG grains |
| `tc0_grain` | (n_grains,) | initial critical stress of each grain |
| `tau_c`, `gamma` | (n_grains, K) | current critical stress and accumulated slip per system |
| `R` | (n_grains, 3, 3) | crystal orientation matrices |
| `epq_grain` | (n_grains,) | equivalent plastic strain of each grain |
| `eps_p`, `eps_p_eq` | (3, 3), scalar | macroscopic plastic strain and its accumulated equivalent |
| `M` | scalar | accommodation modulus L, MPa |
| `time` | scalar | elapsed dimensionless time |

Grain stresses: `m.sigma[m.sidx]`. Mean stress of the UFG constituent:
`m.sigma[m.sidx][m.is_ufg].mean(0)`.

### Methods

| method | returns |
|---|---|
| `isc_points()` | (n_grains, 3): σ_xx, σ_yy, weight of each grain |
| `separation_tensor()` | 3 × 3 tensor <σ>_UFG − <σ>_CG, MPa, volume-weighted |
| `class_mean(values, mask)`, `grain_weights(mask=None)` | volume-weighted mean of a per-grain quantity; volume fractions |
| `accommodation_factor()` | current plastic-accommodation factor, Section 1.9 |
| `isc_diameter()` | largest distance between two grain points, MPa |
| `cluster_stats(load_angle=None)` | dictionary: plastic strain, cloud diameter, per-constituent centroid, diameter and plastic strain, centroid distance Δσ in the section, von Mises magnitude of the separation tensor, nearest and furthest CG-UFG pair; with `load_angle`, the yield-surface crossing of each constituent |
| `tys_envelopes(mask=None, n_th=540, pct_outer=95.0)` | ((x_inner, y_inner), (x_outer, y_outer)) of the thick yield surface of the grains in `mask` |
| `yield_crossing(angle, mask=None)` | point where the current inner boundary crosses the ray at `angle`, or None |
| `yield_lines()`, `yield_lines_by_grain()` | lists of yield-line pairs (A, B, τ_c, weight[, grain, is_ufg]) |
| `hardening_parameters()` | the hardening law and per-constituent parameters in force |
| `pole_figure_points(pole=(1,1,1), one_per_grain=False)` | stereographic pole-figure coordinates and grain index |
| `ipf_points(axis=(0,0,1))` | inverse-pole-figure coordinates in the standard triangle |
| `export_data(path, fmt="csv", load_angle=None)` | writes the grain table (class, σ_xx, σ_yy, weight, plastic strain, τ_c0) with the `cluster_stats` dictionary as a header (CSV) or nested object (JSON); returns `path` |

---

## 6. Plotting

All plotting functions take a model and a Matplotlib axes, and return the
axis limit used.

| function | draws |
|---|---|
| `ty.plot_cs_tys(m, ax, style=None, grain_styles=None, lim=None, title=None, load_angle=None)` | the system of thick yield surfaces and the stress clouds (Figs 2 and 4 of the paper) |
| `ty.plot_tys_isc(m, ax, lim=None, show_lines=True, load_angle=None, ...)` | the raw network of yield lines and the cloud |
| `ty.plot_pole_figure(m, ax, pole=(1,1,1))` | discrete pole figure |
| `ty.plot_ipf(m, ax, axis=(0,0,1))` | discrete inverse pole figure |

`plot_cs_tys` takes a nested `style` dictionary merged over
`ty.default_style()`. Partial dictionaries are fine:

```python
style = {"ufg": {"tys": {"fill": {"color": "#f4d03f"}}},
         "legend": {"show": False}}
ty.plot_cs_tys(m, ax, style=style, lim=500)
```

Colours and symbols follow the figures of the paper and are kept in
`ty.PALETTE` and `ty.MARKERS`: CG blue circles, UFG orange triangles,
macroscopic stress black squares, cloud separation purple.

Top-level keys: `cg`, `ufg`, `mean`, `arrow`, `slip_lines`, `axes`,
`annotation`, `legend`, `title`. Print `ty.default_style()` to see every
option.

---

## 7. The web app

`docs/app/STYS.html` is the model in JavaScript, in one HTML file. It runs
in any modern browser without installation or a network connection. The
hosted copy is at https://dmytroo-codeshare.github.io/S-TYS/app/.

**Same model.** The app implements Eqs. (G1) to (G8) with the defaults of
Section 3: the same slip systems, rate sensitivity, stability cap,
self-consistent law, both hardening laws, lattice rotations and loading
schemes. `tests/test_web_app.py` gives the app and `STYS.py` the same
grain orientations and checks the results. With linear hardening they agree
to round-off (10⁻¹¹ MPa). With the Voce parameters of the paper, the tension
curves agree to 2 × 10⁻⁴ MPa and the cloud separation at 330 MPa to about
1 MPa; single grains differ more for the reason given in Section 8.

**One difference.** The app draws random orientations with its own
generator. A given seed therefore gives a different aggregate in the app
and in Python. The two are statistically equivalent; compare averages over
seeds, not single seeds.

**Controls.**

| control | corresponds to |
|---|---|
| Paper parameters | the calibrated set of Section 3, seed 11 |
| Crystal structure, Grains, Seed | `crystal`, `n_sub`, `seed` |
| Accommodation α | `a_accom`; L is shown beside it |
| τc0, μ, C₁, C₂ | `tau_c0`, `mu` (GPa in the app), `C1`, `C2` |
| Hardening law, Θ, Γsat | `hardening`, `theta_cg`, `gsat_cg`, `theta_ufg`, `gsat_ufg` |
| Initial texture, Spread | `texture`, `texture_spread` |
| Unit rotations | `rotations` |
| Fractal, arrangement, complex fraction, α₂ | `depth=2`, `topology`, `fractal_fraction`, `a_accom2` |
| Bimodal, UFG fraction f, τc0 UFG and CG | `ufg_fract`, `tau_ufg`, `tau_cg` |

**Appearance.** For each constituent: show or hide the thick yield surface and
the cloud; colour, width and dash pattern of the inner and outer boundary;
band shading; marker shape, colour and size; the percentile of the outer
boundary; single grains picked out by index. These correspond to the `style`
dictionary of Section 6.

**Tabs.**

* *Hardening curve*: uniaxial tension under mixed control, as
  `uniaxial_hard`. For a bimodal material it also draws the mean axial
  stress of each constituent and can overlay the in-situ data of the paper;
  it then reports the rms misfit of Table 1 for the run.
* *Yield surface*: the offset yield locus, as `probe_yield_surface`.
* *Thick yield surface & ISC*: radial loading in the (σ_xx, σ_yy) plane, with
  the thick yield surface of each constituent (shaded band between the inner
  and the 95 % outer boundary, as `tys_envelopes`), the stress clouds, the
  yield crossings and the cloud statistics of `cluster_stats`.
* *Texture*: discrete pole figure and inverse pole figure.

**Export.** Every tab exports its figure as PNG or JPEG at 1, 2 or 4 times
screen resolution, and its data as CSV or JSON.

## 8. Limits of the model and good practice

* **Mean-field coupling.** Grains interact only with the average through
  Eq. (G4). There is no spatial arrangement, no neighbour effect and no
  explicit interface. The core-shell topology of a harmonic structure is not
  represented as geometry; its effect enters through the calibrated
  parameters. A two-level hierarchy does not add it by itself (Section 1.8). Section S5 of the Supplementary Material tests an
  interface-affected zone as a third grain population.
* **Small strains.** Strains and rotations are accumulated additively. Use
  the model to a few per cent of strain, the range in which it was calibrated.
* **Axial stress and lattice strain.** The calibration compares axial
  constituent stresses with diffraction stresses that were derived from axial
  lattice strains under the assumption of uniaxial loading [7]. The model
  constituents carry transverse stresses, so the two differ. Section S6 of
  the Supplementary Material gives the size of the effect.
* **Isotropic elasticity.** One μ and ν for all grains; no elastic
  anisotropy. Elastic lattice strains of individual grain families are
  therefore not predicted.
* **Explicit integration.** Increments must be small (Section 4). The slip
  rate is capped at 2γ̇₀.
* **Step-to-step alternation in tension.** Under the mixed control of
  `uniaxial_hard` (and of the examples and paper scripts), successive
  increments alternate in stress once the material flows. With the
  calibrated set and Δε = 10⁻⁴ the macroscopic stress alternates by about
  ±3.5 MPa at 3 % strain. The mean of two successive increments removes it.
  The numbers of the paper were computed from the raw values.
* **Single grains under stress control.** Once the material flows under
  stress control, the trajectory of an individual grain becomes sensitive to
  round-off. In Python, a relative change of 10⁻¹⁴ in the critical stresses
  moves single grains by up to 23 MPa at 2 % plastic strain, while the
  plastic strain changes by less than 0.02 % and the cloud statistics
  (centroids, separation, spread) by 1 MPa or less. Report statistics of the clouds, not stresses of single
  grains; results on another machine or NumPy version may differ grain by
  grain in the same way.
* **Realisations.** With 216 grains, results scatter between seeds by a few
  MPa. Average at least three seeds for numbers you report, and more (20 to
  30) for small differences. `paper/revision_simulations.py` shows how.
* **Identifiability.** Fitted to the uniaxial data of the paper, the CG and
  UFG initial stresses and the CG hardening rate are well determined; the
  UFG hardening rate only weakly; Θ and Γ_sat separately not at all. Do not
  extrapolate a calibration far beyond its strain range (Section S2 of the
  Supplementary Material).
* **Two-dimensional read-outs.** Thick yield surfaces and clouds are drawn in
  the (σ_xx, σ_yy) section. The full tensors are in `sigma`.

---

## 9. References

1. Y.E. Beygelzimer, A.V. Spuskanyuk, The thick yield surface: idea and
   approach for investigating its structure, *Philos. Mag. A* 79 (1999)
   2437-2459. https://doi.org/10.1080/01418619908214293
2. J.W. Hutchinson, Bounds and self-consistent estimates for creep of
   polycrystalline materials, *Proc. R. Soc. Lond. A* 348 (1976) 101-127.
   https://doi.org/10.1098/rspa.1976.0027
3. E. Kröner, Zur plastischen Verformung des Vielkristalls, *Acta Metall.* 9
   (1961) 155-161. https://doi.org/10.1016/0001-6160(61)90060-8
4. P. Franciosi, M. Berveiller, A. Zaoui, Latent hardening in copper and
   aluminium single crystals, *Acta Metall.* 28 (1980) 273-283.
   https://doi.org/10.1016/0001-6160(80)90162-5
5. E. Voce, The relationship between stress and strain for homogeneous
   deformation, *J. Inst. Met.* 74 (1948) 537-562.
6. U.F. Kocks, H. Mecking, Physics and phenomenology of strain hardening: the
   FCC case, *Prog. Mater. Sci.* 48 (2003) 171-273.
   https://doi.org/10.1016/S0079-6425(02)00003-8
7. E. Sjögren-Levin et al., Stress partitioning in harmonic structure
   materials at the early stages of tensile loading studied in situ by
   synchrotron X-ray diffraction, *Scripta Mater.* 226 (2023) 115186.
   https://doi.org/10.1016/j.scriptamat.2022.115186
8. M. Berveiller, A. Zaoui, An extension of the self-consistent scheme to
   plastically-flowing polycrystals, *J. Mech. Phys. Solids* 26 (1978)
   325-344. https://doi.org/10.1016/0022-5096(78)90003-0
