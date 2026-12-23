"""Example 5. Probing the macroscopic yield locus and checking its convexity.

Probes the offset yield locus of a single-phase FCC polycrystal in the
(sig_xx, sig_yy) plane by radial loading in many directions, each time on a
fresh model, until the accumulated plastic strain reaches the offset.  The
area deficit with respect to the convex hull measures non-convexity: it is
zero for a convex locus.

Run:    python examples/05_yield_locus_probe.py
Output: examples/output/05_yield_locus.csv and 05_yield_locus.png
Time:   about 15 s (STYS_QUICK=1: fewer directions).
"""
import os
from pathlib import Path

import numpy as np

import STYS as ty

QUICK = os.environ.get("STYS_QUICK") == "1"
OUT = Path(__file__).resolve().parent / "output"
OUT.mkdir(exist_ok=True)

N_DIRS = 24 if QUICK else 72
OFFSET = 2e-3                                    # 0.2 % offset plastic strain
TAU_C0 = 100.0                                   # MPa

m = ty.make_model(crystal="FCC", n_sub=64, seed=1, tau_c0=TAU_C0)
pts = m.probe_yield_surface(n_dirs=N_DIRS, tol=OFFSET, dsig=1.0)


def polygon_area(p):
    x, y = p[:, 0], p[:, 1]
    return 0.5 * abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))


def convex_hull(p):
    """Andrew's monotone chain; returns hull vertices counter-clockwise."""
    p = p[np.lexsort((p[:, 1], p[:, 0]))]
    cross = lambda o, a, b: (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lower, upper = [], []
    for q in p:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], q) <= 0:
            lower.pop()
        lower.append(q)
    for q in p[::-1]:
        while len(upper) >= 2 and cross(upper[-2], upper[-1], q) <= 0:
            upper.pop()
        upper.append(q)
    return np.array(lower[:-1] + upper[:-1])


deficit = 1 - polygon_area(pts) / polygon_area(convex_hull(pts))
r = np.hypot(pts[:, 0], pts[:, 1])
print(f"directions: {N_DIRS}, offset {100 * OFFSET:.1f} %")
print(f"uniaxial yield stress sigma_xx = {pts[0, 0]:.0f} MPa "
      f"(= {pts[0, 0] / TAU_C0:.2f} tau_c0)")
print(f"area deficit with respect to the convex hull = {100 * deficit:.3f} %")

np.savetxt(OUT / "05_yield_locus.csv", pts, delimiter=",",
           header="sig_xx_MPa,sig_yy_MPa", comments="")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    print("matplotlib not installed: figure skipped")
else:
    # von Mises ellipse through the uniaxial point, for comparison
    th = np.linspace(0, 2 * np.pi, 361)
    s0 = pts[0, 0]
    rr = s0 / np.sqrt(np.cos(th) ** 2 - np.cos(th) * np.sin(th) + np.sin(th) ** 2)
    fig, ax = plt.subplots(figsize=(3.5, 3.5))
    ax.plot(rr * np.cos(th), rr * np.sin(th), color="0.6", ls="--", lw=0.8,
            label="von Mises, same uniaxial yield stress")
    closed = np.vstack([pts, pts[:1]])
    ax.plot(closed[:, 0], closed[:, 1], "o-", color="k", ms=2.5, lw=1,
            label=f"model, {100 * OFFSET:.1f} % offset")
    ax.set_aspect("equal")
    ax.axhline(0, color="0.85", lw=0.5, zorder=0)
    ax.axvline(0, color="0.85", lw=0.5, zorder=0)
    ax.set_xlabel(r"$\sigma_{xx}$ (MPa)")
    ax.set_ylabel(r"$\sigma_{yy}$ (MPa)")
    ax.legend(fontsize=6.5, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "05_yield_locus.png", dpi=200)
    print(f"written: {OUT / '05_yield_locus.png'}")
