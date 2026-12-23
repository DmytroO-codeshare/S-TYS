"""Example 4. Loading-path dependence of the stress separation.

Loads the calibrated bimodal model to the same von Mises stress (330 MPa)
along equi-biaxial tension, uniaxial tension and pure shear, and computes
the separation tensor  D = <sigma>_UFG - <sigma>_CG  in two ways:

  in-plane magnitude  sqrt(D_xx^2 + D_yy^2), what a diffraction experiment
                      that measures in-plane strains sees;
  von Mises magnitude of D, a projection-free measure.

The in-plane magnitude differs about twofold between paths; the von Mises
magnitude differs by about 14 %, and at equal plastic strain hardly at all.
The contrast is therefore mainly geometric (Section 3 of the paper and
Section S3 of its Supplementary Material).

Run:    python examples/04_loading_paths.py
Output: examples/output/04_paths.csv
Time:   about 6 s (STYS_QUICK=1: one realisation).
"""
import os
from pathlib import Path

import numpy as np

import STYS as ty

QUICK = os.environ.get("STYS_QUICK") == "1"
OUT = Path(__file__).resolve().parent / "output"
OUT.mkdir(exist_ok=True)

PARAMS = dict(crystal="FCC", n_sub=216, ufg_fract=0.43,
              tau_cg=43.4, tau_ufg=135.0, hardening="voce",
              theta_cg=2.65, gsat_cg=0.270, theta_ufg=0.1062, gsat_ufg=0.050)
PATHS = {
    "equibiaxial tension": np.diag([1.0, 1.0, 0.0]),
    "uniaxial tension": np.diag([1.0, 0.0, 0.0]),
    "pure shear": np.diag([1.0, -1.0, 0.0]),
}
SIG_VM = 330.0                                   # MPa
SEEDS = (11,) if QUICK else (3, 11, 23, 5, 7)


def von_mises(s):
    d = s - np.eye(3) * np.trace(s) / 3.0
    return float(np.sqrt(1.5 * np.tensordot(d, d)))


def run(direction, seed):
    m = ty.make_model(seed=seed, **PARAMS)
    d = direction / np.linalg.norm(direction)
    while von_mises(m.sigma[0]) < SIG_VM:
        m.step(d * 2.0, 2e-4)                    # 2 MPa stress increments
    S = m.sigma[m.sidx]
    D = S[m.is_ufg].mean(0) - S[~m.is_ufg].mean(0)
    return np.hypot(D[0, 0], D[1, 1]), von_mises(D), 100 * m.eps_p_eq


rows = []
print(f"{'path':22s} {'in-plane':>9s} {'von Mises':>10s} {'eps_p %':>8s}   (MPa, mean of {len(SEEDS)})")
for name, d in PATHS.items():
    r = np.array([run(d, s) for s in SEEDS]).mean(0)
    rows.append(r)
    print(f"{name:22s} {r[0]:9.0f} {r[1]:10.0f} {r[2]:8.2f}")
rows = np.array(rows)
print(f"ratio pure shear / equibiaxial: in-plane {rows[2, 0] / rows[0, 0]:.2f}, "
      f"von Mises {rows[2, 1] / rows[0, 1]:.2f}")

with open(OUT / "04_paths.csv", "w") as f:
    f.write("path,inplane_MPa,vonMises_MPa,eps_p_percent\n")
    for name, r in zip(PATHS, rows):
        f.write(f"{name},{r[0]:.2f},{r[1]:.2f},{r[2]:.3f}\n")
print(f"written: {OUT / '04_paths.csv'}")
