"""Example 3. The system of thick yield surfaces and the internal stress clouds.

Loads the calibrated bimodal model radially along uniaxial tension in the
(sig_xx, sig_yy) plane, draws the thick yield surface (TYS) and the internal
stress cloud (ISC) of each constituent before and after yielding, and
exports the per-grain state.

Run:    python examples/03_thick_yield_surfaces.py
Output: examples/output/03_cs_tys.png, 03_state.csv, 03_state.json
Time:   a few seconds.
"""
from pathlib import Path

import numpy as np

import STYS as ty

OUT = Path(__file__).resolve().parent / "output"
OUT.mkdir(exist_ok=True)

PARAMS = dict(crystal="FCC", n_sub=216, seed=11, ufg_fract=0.43,
              tau_cg=43.4, tau_ufg=135.0, hardening="voce",
              theta_cg=2.65, gsat_cg=0.270, theta_ufg=0.1062, gsat_ufg=0.050)
UNIAXIAL = np.diag([1.0, 0.0, 0.0])     # direction of radial loading, sig_xx only
STAGES = (100.0, 330.0)                 # MPa, before and after macroscopic yield

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.3))
except ImportError:
    plt, axes = None, (None, None)
    print("matplotlib not installed: figure skipped")

m = ty.make_model(**PARAMS)
for ax, target in zip(axes, STAGES):
    # continues the same radial path: the second call loads from 100 to 330 MPa
    angle = ty.load_path_snapshot(m, UNIAXIAL, target)
    st = m.cluster_stats(load_angle=angle)
    print(f"sigma_xx = {target:.0f} MPa: eps_p = {100 * st['eps_p']:.2f} %, "
          f"centroid separation = {st['centroid_dist']:.0f} MPa, "
          f"ISC diameter = {st['isc_diam']:.0f} MPa")
    if ax is not None:
        _, handles = ty.plot_cs_tys(m, ax, lim=560, load_angle=angle, return_handles=True,
                                    style={"legend": {"show": False}},
                                    title=rf"$\sigma_{{xx}}$ = {target:.0f} MPa")

m.export_data(OUT / "03_state.csv", fmt="csv", load_angle=angle)
m.export_data(OUT / "03_state.json", fmt="json", load_angle=angle)
print(f"written: {OUT / '03_state.csv'} and .json")

if plt is not None:
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0.13, 1, 1))
    fig.savefig(OUT / "03_cs_tys.png", dpi=200)
    print(f"written: {OUT / '03_cs_tys.png'}")
