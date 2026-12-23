"""Two-level hierarchy, shared hardening law, plastic accommodation and
lattice-strain comparison (Supplementary Sections S5 and S6).

    python paper/two_level_and_robustness.py            # full run
    python paper/two_level_and_robustness.py --quick    # 2 realisations per case

Writes sims/two_level_and_robustness.json.

Studies
  I  two-level aggregates (n_sub cells of n_sub sub-grains) with the calibrated
     parameters, for three arrangements of the constituents and several
     accommodation factors a2 of a sub-grain inside its cell
  J  best fit with ONE hardening law shared by both constituents (linear and
     Voce), one level; the linear one is then run on two-level aggregates
  K  secant plastic accommodation (Berveiller and Zaoui, 1978) instead of
     Kroener's elastic accommodation
  L  diffraction measures the axial lattice strain.  Sjoegren-Levin et al.
     (2023) convert it to stress as if each constituent were loaded
     uniaxially, sigma = E eps_zz.  With transverse stresses present that
     product is sigma_zz - nu (sigma_xx + sigma_yy), which is compared with
     the data here.  Isotropic elasticity.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))   # works without installation too
import STYS as ty

QUICK = "--quick" in sys.argv
SEEDS = (3, 11, 23)                              # realisations of the calibration
N2, S2 = 60, range(1, 3 if QUICK else 11)        # two-level aggregates
SP = range(201, 203 if QUICK else 211)           # loading paths
CAL = dict(tau_cg=43.4, tau_ufg=135.0, theta_cg=2.65, gsat_cg=0.270, theta_ufg=0.1062, gsat_ufg=0.050)
PATHS = {"equi-biaxial tension": np.diag([1.0, 1, 0]), "uniaxial tension": np.diag([1.0, 0, 0]),
         "pure shear": np.diag([1.0, -1, 0])}
g = json.load(open(HERE / "sl2023_clean.json"))["data"]
X = {k: np.array([r[k] for r in g]) for k in ("strain", "macro", "cg", "fg")}


def vm(s):
    d = s - np.eye(3) * np.trace(s) / 3
    return float(np.sqrt(1.5 * np.tensordot(d, d)))


def model(seed, par, kind="one level", **kw):
    law = "voce" if "theta_cg" in par else "linear"
    p = dict(crystal="FCC", seed=seed, ufg_fract=0.43, hardening=law, **par, **kw)
    if kind == "one level":
        return ty.make_model(n_sub=216, **p)
    if kind == "random":
        return ty.make_model(n_sub=N2, depth=2, fractal_fraction=1.0, **p)
    return ty.make_model(n_sub=N2, depth=2, topology=kind, **p)


def tension(m, nu_corr=0.0, eps_max=0.045, deps=1e-4):
    """Tension along z under mixed control; axial measure of each constituent."""
    u, dt, lam = m.is_ufg, deps / m.gdot0, 2 * m.mu * m.nu / (1 - 2 * m.nu)
    dEp, out = np.zeros((3, 3)), []
    for k in range(int(round(eps_max / deps))):
        sxx = 0.5 * (m.sigma[0][0, 0] + m.sigma[0][1, 1])
        dl = (-sxx + m.mu * (dEp[0, 0] + dEp[1, 1]) + lam * np.trace(dEp) - lam * deps) / (2 * m.mu + 2 * lam)
        m.step_hard(np.diag([dl, dl, deps]), dt)
        dEp = 0.5 * (m.D[0] + m.D[0].T) * dt
        S = m.sigma[m.sidx]
        z = S[:, 2, 2] - nu_corr * (S[:, 0, 0] + S[:, 1, 1])
        out.append(((k + 1) * deps, m.sigma[0][2, 2], m.class_mean(z, ~u), m.class_mean(z, u)))
    return np.array(out)


def residual(runs):
    r = []
    for t in runs:
        f = [np.interp(X["strain"], t[:, 0], t[:, j]) for j in (1, 2, 3)]
        r += [f[0] - X["macro"], f[1] - X["cg"], f[2] - X["fg"], f[2] - f[1] - (X["fg"] - X["cg"])]
    return np.concatenate(r)


def smooth(y, w=41):
    return np.convolve(np.pad(y, (w // 2, w // 2), mode="edge"), np.ones(w) / w, mode="valid")[:len(y)]


def summary(runs):
    a = np.mean(runs, 0)
    d, s = smooth(a[:, 3] - a[:, 2]), smooth(a[:, 1])
    i = int(np.argmax(d))
    each = [smooth(t[:, 3] - t[:, 2]).max() for t in runs]
    return dict(misfit=float(np.sqrt((residual(runs) ** 2).mean())), peak=float(d[i]), at_macro=float(s[i]),
                relaxation_pct=float(100 * (d[i] - d[-1]) / d[i]), macro_4pct=float(np.interp(0.04, a[:, 0], a[:, 1])),
                peak_ci95=float(1.96 * np.std(each, ddof=1) / np.sqrt(len(each))) if len(each) > 1 else None,
                curve=dict(macro=s[::5].tolist(), dsigma=d[::5].tolist()))


def paths(par, seeds=SP, kind="one level", **kw):
    o = {}
    for name, d in PATHS.items():
        r = []
        for s in seeds:
            m = model(s, par, kind, **kw)
            dn = d / np.linalg.norm(d)
            while vm(m.sigma[0]) < 330.0 - 1e-9:
                m.step(dn * 2.0, 2e-4)
            D = m.separation_tensor()
            r.append((np.hypot(D[0, 0], D[1, 1]), vm(D)))
        o[name] = np.mean(r, 0).tolist()
    o["ratio_inplane"] = o["pure shear"][0] / o["equi-biaxial tension"][0]
    o["ratio_vm"] = o["pure shear"][1] / o["equi-biaxial tension"][1]
    return o


def fit(names, start, lo, hi, expand, ridge=0.0, nu_corr=0.0, **kw):
    q0 = np.log(start)

    def f(q):
        par = expand(np.exp(q))
        r = residual([tension(model(s, par, **kw), nu_corr) for s in SEEDS])
        return np.concatenate([r, ridge * (q - q0)]) if ridge else r
    r = least_squares(f, q0, diff_step=0.02, bounds=(np.log(lo), np.log(hi)), max_nfev=5 if QUICK else 40)
    return dict(zip(names, np.exp(r.x).tolist()))


def study_I():
    o = {"one level": dict(summary([tension(model(s, CAL)) for s in S2]), paths=paths(CAL, S2))}
    for kind in ("random", "core-shell", "units"):
        for a2 in ((1.0,) if QUICK else (0.1, 0.25, 0.5, 1.0, 2.0, 3.0)):
            r = summary([tension(model(s, CAL, kind, a_accom2=a2)) for s in S2])
            if a2 == 1.0:
                r["paths"] = paths(CAL, S2, kind)
            o[f"{kind}, a2={a2:g}"] = r
            print(f"I {kind:10s} a2={a2:<5g} misfit {r['misfit']:5.1f}  peak {r['peak']:5.0f}  relaxation {r['relaxation_pct']:4.0f} %", flush=True)
    return o


def study_J():
    lin = fit(("tau_cg", "tau_ufg", "C1", "C2"), (45, 130, 3, 5), (5, 20, 1e-3, 1e-3), (200, 400, 100, 100),
              lambda p: dict(zip(("tau_cg", "tau_ufg", "C1", "C2"), p)))
    exv = lambda p: dict(tau_cg=p[0], tau_ufg=p[1], theta_cg=p[2], theta_ufg=p[2], gsat_cg=p[3], gsat_ufg=p[3])
    vo = fit(("tau_cg", "tau_ufg", "theta", "gsat"), (45, 130, 2, 0.5), (5, 20, .01, .002), (200, 400, 30, 10), exv)
    o = dict(linear=dict(par=lin, **summary([tension(model(s, lin)) for s in SEEDS])),
             voce=dict(par=vo, **summary([tension(model(s, exv(list(vo.values())))) for s in SEEDS])))
    for kind in ("core-shell", "units"):
        for a2 in ((1.0,) if QUICK else (0.1, 0.25, 0.5, 1.0, 2.0, 3.0)):
            o[f"linear, {kind}, a2={a2:g}"] = summary([tension(model(s, lin, kind, a_accom2=a2)) for s in SEEDS])
    for k, r in o.items():
        print(f"J {k:28s} misfit {r['misfit']:5.1f}  peak {r['peak']:5.0f}  relaxation {r['relaxation_pct']:4.1f} %", flush=True)
    return o


def study_KL():
    names, ex = tuple(CAL), lambda p: dict(zip(CAL, p))
    lo, hi = (5, 20, .01, .002, .005, .001), (200, 400, 60, 20, 20, 10)
    o = {}
    cases = (("Kroener, axial stress (paper)", {}, 0.0, False), ("plastic accommodation, paper parameters", dict(plastic_accom=True), 0.0, False),
             ("plastic accommodation, re-identified", dict(plastic_accom=True), 0.0, True),
             ("lattice-strain measure, paper parameters", {}, 0.3, False), ("lattice-strain measure, re-identified", {}, 0.3, True))
    for lab, kw, nc, refit in cases:
        # a weak ridge keeps the undetermined Theta-Gamma_sat direction near the start
        p = fit(names, tuple(CAL.values()), lo, hi, ex, ridge=0.3, nu_corr=nc, **kw) if refit else CAL
        r = dict(par=p, **summary([tension(model(s, p, **kw), nc) for s in SEEDS]))
        r["axial_stress_peak"] = summary([tension(model(s, p, **kw)) for s in SEEDS])["peak"]
        r["paths"] = paths(p, **kw)
        o[lab] = r
        print(f"KL {lab:42s} misfit {r['misfit']:5.1f}  peak {r['peak']:4.0f} (axial stress {r['axial_stress_peak']:4.0f})  "
              f"relaxation {r['relaxation_pct']:3.0f} %  ratios {r['paths']['ratio_inplane']:.2f} / {r['paths']['ratio_vm']:.2f}  "
              + " ".join(f"{k}={v:.4g}" for k, v in p.items()), flush=True)
    return o


if __name__ == "__main__":
    out = dict(settings=dict(N_level1=N2, N_level2=N2, seeds_two_level=list(S2), seeds_fit=list(SEEDS), quick=QUICK))
    out["J_shared_law"] = study_J()
    out["KL_accommodation_and_lattice_strain"] = study_KL()
    out["I_two_level"] = study_I()
    dest = HERE / "sims"; dest.mkdir(exist_ok=True)
    (dest / "two_level_and_robustness.json").write_text(json.dumps(out, indent=1))
    print("written", dest / "two_level_and_robustness.json")
