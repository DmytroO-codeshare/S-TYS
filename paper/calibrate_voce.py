"""Six-parameter identification with per-constituent saturating hardening.

Parameters: tau_cg, tau_ufg, theta_cg, gsat_cg, theta_ufg, gsat_ufg.
Objective: the three measured stress curves PLUS the measured cloud separation,
so that the fit is forced to reproduce the non-monotonic Delta-sigma.

This is the calibration script of the paper, with the hard-coded folders of
the original working session replaced by paths relative to this file and a
'check' stage added.  The algorithm, bounds, grid and step sizes are unchanged.

    python calibrate_voce.py check    # misfit at the published parameters, about 4 s
    python calibrate_voce.py grid     # coarse grid, 729 runs, writes gridv.json, about 15 min
    python calibrate_voce.py refine   # pattern search from gridv.json, writes best_voce.json

The published parameters came from the grid and refine stages (rms 11.2 MPa).
Section S2 of the Supplementary Material explains why neighbouring parameter
sets fit almost equally well, so a re-run may stop at a nearby point.
"""
import sys, json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'src'))   # works without installation too
import STYS as ty

EXP = HERE / 'sl2023_clean.json'   # digitised data, Sjogren-Levin et al. 2023
FF = 0.43
NSUB = 216
SEEDS = (3, 11, 23)
DEPS = 1e-4


def load_exp():
    d = json.load(open(EXP))['data']
    return dict(eps=np.array([r['strain'] for r in d]),
                macro=np.array([r['macro'] for r in d]),
                cg=np.array([r['cg'] for r in d]),
                fg=np.array([r['fg'] for r in d]))


exp = load_exp()
W_DSIG = 1.0        # weight on the Delta-sigma residual relative to the levels


def tension(p, seed=11, eps_max=0.045, deps=DEPS, n_sub=NSUB):
    tcg, tufg, th_c, gs_c, th_u, gs_u = p
    m = ty.make_model(crystal='FCC', n_sub=n_sub, seed=seed, ufg_fract=FF,
                      tau_ufg=tufg, tau_cg=tcg, hardening='voce',
                      theta_cg=th_c, gsat_cg=gs_c,
                      theta_ufg=th_u, gsat_ufg=gs_u)
    u = m.is_ufg
    dt = deps / m.gdot0
    lam = 2 * m.mu * m.nu / (1 - 2 * m.nu)
    acc, dEp = 0.0, np.zeros((3, 3))
    E, M, CG, UF, LO_c, HI_c, LO_u, HI_u = [], [], [], [], [], [], [], []
    for _ in range(int(eps_max / deps)):
        sxx = 0.5 * (m.sigma[0][0, 0] + m.sigma[0][1, 1])
        dl = ((-sxx + 2 * m.mu * 0.5 * (dEp[0, 0] + dEp[1, 1])
               + lam * np.trace(dEp) - lam * deps) / (2 * m.mu + 2 * lam))
        m.step_hard(np.diag([dl, dl, deps]), dt)
        dEp = 0.5 * (m.D[0] + m.D[0].T) * dt
        acc += deps
        z = m.sigma[m.sidx][:, 2, 2]
        E.append(acc); M.append(float(m.sigma[0][2, 2]))
        CG.append(float(z[~u].mean())); UF.append(float(z[u].mean()))
        LO_c.append(float(np.percentile(z[~u], 10))); HI_c.append(float(np.percentile(z[~u], 90)))
        LO_u.append(float(np.percentile(z[u], 10))); HI_u.append(float(np.percentile(z[u], 90)))
    return dict(eps=np.array(E), macro=np.array(M), cg_mean=np.array(CG),
                ufg_mean=np.array(UF), cg_lo=np.array(LO_c), cg_hi=np.array(HI_c),
                ufg_lo=np.array(LO_u), ufg_hi=np.array(HI_u))


def rms(p, seeds=SEEDS):
    tcg, tufg, th_c, gs_c, th_u, gs_u = p
    if not (10 < tcg < 250 and tcg < tufg < 400 and
            0.05 < th_c < 8 and 0.002 < gs_c < 3 and
            0.02 < th_u < 4 and 0.001 < gs_u < 3):
        return 1e6
    acc = []
    for s in seeds:
        r = tension(p, seed=s)
        f = lambda y: np.interp(exp['eps'], r['eps'], y)
        d_mod = f(r['ufg_mean']) - f(r['cg_mean'])
        d_exp = exp['fg'] - exp['cg']
        acc.append(np.concatenate([f(r['macro']) - exp['macro'],
                                   f(r['cg_mean']) - exp['cg'],
                                   f(r['ufg_mean']) - exp['fg'],
                                   W_DSIG * (d_mod - d_exp)]))
    return float(np.sqrt((np.concatenate(acc) ** 2).mean()))


if __name__ == '__main__':
    stage = sys.argv[1] if len(sys.argv) > 1 else 'check'
    if stage == 'check':
        p = (43.4, 135.0, 2.65, 0.270, 0.1062, 0.050)
        print('published parameters', p)
        print('rms misfit over seeds %s: %.2f MPa' % (SEEDS, rms(p)))
    elif stage == 'grid':
        best, bp = 1e9, None
        for tcg in (50, 58, 66):
            for tufg in (105, 120, 135):
                for thc in (1.0, 1.6, 2.4):
                    for gsc in (0.15, 0.30, 0.60):
                        for thu in (0.15, 0.30, 0.55):
                            for gsu in (0.008, 0.02, 0.05):
                                v = rms((tcg, tufg, thc, gsc, thu, gsu), seeds=(11,))
                                if v < best:
                                    best, bp = v, [tcg, tufg, thc, gsc, thu, gsu]
                                    print('  grid %.2f' % v, bp, flush=True)
        json.dump(dict(rms=best, p=bp), open(HERE / 'gridv.json', 'w'))
        print('COARSE', best, bp)
    elif stage == 'refine':
        p = np.array(json.load(open(HERE / 'gridv.json'))['p'], float)
        best = rms(p)
        print('start %.2f' % best, np.round(p, 4), flush=True)
        step = np.array([5., 10., 0.4, 0.10, 0.08, 0.008])
        for sweep in range(5):
            for _ in range(8):
                moved = False
                for i in range(6):
                    for sg in (+1, -1):
                        q = p.copy(); q[i] += sg * step[i]
                        v = rms(q)
                        if v < best - 0.03:
                            best, p, moved = v, q, True
                            print('  %.2f' % v, np.round(p, 4), flush=True)
                if not moved:
                    break
            step *= 0.5
        json.dump(dict(rms=float(best), p=[float(v) for v in p], f=FF,
                       n_sub=NSUB, seeds=list(SEEDS), law='voce'),
                  open(HERE / 'best_voce.json', 'w'))
        print('FINAL rms %.2f' % best, np.round(p, 4), flush=True)
    else:
        sys.exit('stage must be check, grid or refine')
