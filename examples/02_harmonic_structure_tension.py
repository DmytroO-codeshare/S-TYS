"""Example 2. Stress partitioning in harmonic-structure Ni under tension.

Runs the calibrated bimodal model of the paper (coarse-grained core,
ultrafine-grained shell, f = 0.43) in uniaxial tension and compares the
macroscopic stress and the mean axial stress of each constituent with the
in-situ diffraction data of Sjogren-Levin et al., Scripta Mater. 226 (2023)
115186, https://doi.org/10.1016/j.scriptamat.2022.115186.

With three realisations (seeds 3, 11, 23) the root-mean-square misfit is
about 11.2 MPa, the value reported in the paper.

Run:    python examples/02_harmonic_structure_tension.py
Output: examples/output/02_partitioning.csv and 02_partitioning.png
Time:   about 3 s (STYS_QUICK=1: one realisation).
"""
import json
import os
from pathlib import Path

import numpy as np

import STYS as ty

QUICK = os.environ.get("STYS_QUICK") == "1"
HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
OUT.mkdir(exist_ok=True)
EXP_FILE = HERE.parent / "paper" / "sl2023_clean.json"

# Calibrated parameters (Table 1 of the paper)
PARAMS = dict(
    crystal="FCC", n_sub=216, ufg_fract=0.43,
    tau_cg=43.4, tau_ufg=135.0,                 # MPa, initial CRSS of CG and UFG grains
    hardening="voce",                           # Eq. (4) of the paper
    theta_cg=2.65, gsat_cg=0.270,               # Voce amplitude and saturation slip, CG
    theta_ufg=0.1062, gsat_ufg=0.050,           # the same for UFG
)
SEEDS = (11,) if QUICK else (3, 11, 23)
DEPS, EPS_MAX = 1e-4, 0.045


def tension(seed):
    """Uniaxial tension along z with sig_xx = sig_yy = 0 (mixed control).

    Returns strain, macroscopic stress and the mean axial stress of the CG
    and UFG grains at every increment.
    """
    m = ty.make_model(seed=seed, **PARAMS)
    u = m.is_ufg
    dt = DEPS / m.gdot0
    lam = 2 * m.mu * m.nu / (1 - 2 * m.nu)
    dEp = np.zeros((3, 3))
    rows = []
    for k in range(int(round(EPS_MAX / DEPS))):
        sxx = 0.5 * (m.sigma[0][0, 0] + m.sigma[0][1, 1])
        dl = ((-sxx + m.mu * (dEp[0, 0] + dEp[1, 1]) + lam * np.trace(dEp) - lam * DEPS)
              / (2 * m.mu + 2 * lam))
        m.step_hard(np.diag([dl, dl, DEPS]), dt)
        dEp = 0.5 * (m.D[0] + m.D[0].T) * dt
        szz = m.sigma[m.sidx][:, 2, 2]
        rows.append(((k + 1) * DEPS, m.sigma[0][2, 2], szz[~u].mean(), szz[u].mean()))
    return np.array(rows)


runs = np.array([tension(s) for s in SEEDS])
mean = runs.mean(axis=0)
eps, macro, cg, ufg = mean.T

exp = json.load(open(EXP_FILE))["data"]
e_exp = np.array([r["strain"] for r in exp])
macro_exp = np.array([r["macro"] for r in exp])
cg_exp = np.array([r["cg"] for r in exp])
fg_exp = np.array([r["fg"] for r in exp])

# Misfit as in the paper: macro, CG, UFG and their difference, every seed
res = []
for r in runs:
    f = lambda y: np.interp(e_exp, r[:, 0], y)
    res += [f(r[:, 1]) - macro_exp, f(r[:, 2]) - cg_exp, f(r[:, 3]) - fg_exp,
            f(r[:, 3]) - f(r[:, 2]) - (fg_exp - cg_exp)]
rms = float(np.sqrt(np.mean(np.concatenate(res) ** 2)))
i = int(np.argmin(abs(eps - 0.04)))
print(f"realisations: {len(SEEDS)}   rms misfit = {rms:.2f} MPa")
print(f"at 4 % strain: macro {macro[i]:.0f}, CG {cg[i]:.0f}, UFG {ufg[i]:.0f}, "
      f"separation {ufg[i] - cg[i]:.0f} MPa")

np.savetxt(OUT / "02_partitioning.csv", mean, delimiter=",",
           header="strain,macro_MPa,cg_mean_MPa,ufg_mean_MPa", comments="")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    print("matplotlib not installed: figure skipped")
else:
    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    for y, ye, k, lab in ((ufg, fg_exp, "ufg", "UFG"), (macro, macro_exp, "macro", "macro"),
                          (cg, cg_exp, "cg", "CG")):
        c = ty.PALETTE[k]
        ax.plot(100 * eps, y, color=c, lw=1.2, label=f"{lab}, model")
        ax.plot(100 * e_exp, ye, ty.MARKERS[k], ms=3.5, mfc="none", color=c, label=f"{lab}, experiment")
    ax.set_xlabel("Strain (%)")
    ax.set_ylabel("Axial stress (MPa)")
    ax.set_xlim(0, 4.5)
    ax.legend(fontsize=6, frameon=False, ncol=2, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "02_partitioning.png", dpi=200)
    print(f"written: {OUT / '02_partitioning.png'}")
