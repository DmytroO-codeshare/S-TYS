"""Example 1. Uniaxial tension of a single-phase FCC polycrystal.

A random FCC aggregate with one critical resolved shear stress tau_c0 is
pulled along z under mixed (strain) control.  At yield, the ratio of the
macroscopic stress to tau_c0 is the effective Taylor factor of the model.
For a random FCC polycrystal it must lie between the Sachs (lower) bound,
about 2.24, and the Taylor (upper) bound, about 3.06.

Run:    python examples/01_single_phase_taylor_factor.py
Output: examples/output/01_tension.csv and 01_tension.png
Time:   a few seconds.
"""
import os
from pathlib import Path

import numpy as np

import STYS as ty

QUICK = os.environ.get("STYS_QUICK") == "1"
OUT = Path(__file__).resolve().parent / "output"
OUT.mkdir(exist_ok=True)

TAU_C0 = 100.0                      # MPa, initial critical resolved shear stress
N_GRAINS = 64 if QUICK else 216     # grains in the representative volume element

model = ty.make_model(
    crystal="FCC",        # 12 {111}<110> slip systems
    n_sub=N_GRAINS,       # number of grains (simple cells) in the RVE
    seed=1,               # random orientations; change for another realisation
    tau_c0=TAU_C0,        # MPa
    C1=1.0, C2=1.4,       # linear latent and self hardening, Eq. (3) of the paper
)

eps, sig = model.uniaxial_hard(eps_max=0.05, deps=2e-4)

# Effective Taylor factor at 0.2 % plastic strain
E = model.mu * 2 * (1 + model.nu)                 # Young's modulus, MPa
eps_p = eps - sig / E
i02 = int(np.argmax(eps_p >= 0.002))
M_eff = sig[i02] / TAU_C0
print(f"grains: {N_GRAINS}")
print(f"sigma_0.2 / tau_c0 = {M_eff:.2f}   (Sachs 2.24 <= M <= Taylor 3.06)")
print(f"sigma at 5 % strain = {sig[-1]:.1f} MPa")

np.savetxt(OUT / "01_tension.csv", np.column_stack([eps, sig]), delimiter=",",
           header="strain,stress_MPa", comments="")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    print("matplotlib not installed: figure skipped")
else:
    fig, ax = plt.subplots(figsize=(3.5, 2.6))
    ax.plot(100 * eps, sig, color="k", lw=1.2)
    ax.axhline(3.06 * TAU_C0, color="0.5", ls="--", lw=0.8)
    ax.axhline(2.24 * TAU_C0, color="0.5", ls=":", lw=0.8)
    ax.text(0.2, 3.06 * TAU_C0 + 6, "Taylor bound at yield", fontsize=7, color="0.4")
    ax.text(0.2, 2.24 * TAU_C0 + 6, "Sachs bound at yield", fontsize=7, color="0.4")
    ax.set_xlabel("Strain (%)")
    ax.set_ylabel("Stress (MPa)")
    ax.set_xlim(0, 5)
    ax.set_ylim(0, None)
    fig.tight_layout()
    fig.savefig(OUT / "01_tension.png", dpi=200)
    print(f"written: {OUT / '01_tension.png'}")
