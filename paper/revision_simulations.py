"""Simulations added in revision R1 of SMM-26-1289 (S-TYS, harmonic-structure Ni).

Reproduces every new number of the revised manuscript and of its
Supplementary Material.  Requires numpy and scipy, and STYS.py (../src).

    python revision_simulations.py            # full run, about 15 min on one core
    python revision_simulations.py --quick    # 3 realisations per point, about 2 min

Results go to ./sims/*.json.  Studies:
  A  loading paths at sigma_vM = 330 MPa, 30 realisations (Fig. 4, Section S3)
  B  radial-path angle sweep, 20 realisations; equal-plastic-strain comparison (Fig. 4c)
  C  one-at-a-time sensitivity of the path dependence, 10 realisations (Table S4)
  D  constituent fraction at fixed stress (30) and at equal plastic strain (20) (Section S4)
  E  convexity of TYS boundaries and of macroscopic offset yield loci (Section S1)
  F  grain-size distribution and interface-affected zone (Section S5)
  G  identifiability: sensitivity matrix, SVD, linearised covariance (Section S2)
  H  extrapolation along the non-identifiable direction (Section S2)
"""
import copy, json, os, sys
from pathlib import Path
import numpy as np
from scipy import stats
from scipy.spatial import ConvexHull

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))   # works without installation too
import STYS as ty

QUICK = '--quick' in sys.argv
OUT = HERE / 'sims'; OUT.mkdir(exist_ok=True)
EXP_FILE = HERE / 'sl2023_clean.json'          # digitised experiment (Sjogren-Levin et al. 2023)

TAU_CG, TAU_UFG = 43.4, 135.0
TH_CG, GS_CG, TH_UFG, GS_UFG = 2.65, 0.270, 0.1062, 0.050
FF, NSUB, SEEDS, DEPS, SIG_VM = 0.43, 216, (3, 11, 23), 1e-4, 330.0
PAR = dict(hardening='voce', theta_cg=TH_CG, gsat_cg=GS_CG, theta_ufg=TH_UFG, gsat_ufg=GS_UFG)
UNI, BIA, SHR = np.diag([1., 0, 0]), np.diag([1., 1, 0]), np.diag([1., -1, 0])
PATHS = (('equibiaxial tension', BIA), ('uniaxial tension', UNI), ('pure shear', SHR))
M_DT = 2.903 * (TAU_UFG - TAU_CG)
nseed = lambda n: 3 if QUICK else n


def vmT(s):
    d = s - np.eye(3) * np.trace(s) / 3
    return float(np.sqrt(1.5 * np.tensordot(d, d)))


def dev(t):
    return t - np.eye(3) * np.trace(t) / 3


def ci95(x):
    x = np.asarray(x, float); n = len(x)
    return float(x.mean()), float(x.std(ddof=1)), float(stats.t.ppf(.975, n - 1) * x.std(ddof=1) / np.sqrt(n))


def build(seed=11, **kw):
    p = dict(crystal='FCC', n_sub=NSUB, seed=seed, ufg_fract=FF, tau_ufg=TAU_UFG, tau_cg=TAU_CG)
    p.update(PAR); p.update(kw)
    return ty.make_model(**p)


def load_vm(m, d, target, dsig=2.0):
    d = np.asarray(d, float); d = d / np.sqrt((d ** 2).sum())
    while vmT(m.sigma[0]) < target - 1e-9:
        m.step(d * dsig, 2e-4)


def load_eps(m, d, epq):
    d = np.asarray(d, float); d = d / np.sqrt((d ** 2).sum())
    while m.eps_p_eq < epq:
        m.step(d * 1.0, 2e-4)


def measures(m, d):
    S = m.sigma[m.sidx]; u = m.is_ufg
    D = S[u].mean(0) - S[~u].mean(0); dn = d / np.sqrt((d ** 2).sum())
    c = np.tensordot(dev(D), dev(dn)) / np.sqrt(np.tensordot(dev(D), dev(D)) * np.tensordot(dev(dn), dev(dn)))
    vml = np.array([vmT(x) for x in S])
    return dict(inplane=float(np.hypot(D[0, 0], D[1, 1])), vm=vmT(D), along=float(np.tensordot(D, dn)),
                xx=float(D[0, 0]), yy=float(D[1, 1]), zz=float(D[2, 2]), colin=float(c), epq=float(m.eps_p_eq),
                diam=float(m.isc_diameter()), vm_p99=float(np.percentile(vml, 99)), svm=vmT(m.sigma[0]))


def save(name, obj):
    json.dump(obj, open(OUT / name, 'w'), indent=1, default=float)


# ------------------------------------------------------------------ tension
def smooth(y, w=41):
    k = np.ones(w) / w
    return np.convolve(np.pad(y, (w // 2, w // 2), mode='edge'), k, mode='valid')[:len(y)]


def tension(seed=11, eps_max=0.045, p=None, mod=None, **kw):
    if p is not None:
        kw.update(tau_cg=p[0], tau_ufg=p[1], theta_cg=p[2], gsat_cg=p[3], theta_ufg=p[4], gsat_ufg=p[5])
    m = build(seed=seed, **kw)
    if mod is not None:
        mod(m)
    u = m.is_ufg; dt = DEPS / m.gdot0; lam = 2 * m.mu * m.nu / (1 - 2 * m.nu); dEp = np.zeros((3, 3))
    r = {k: [] for k in ('eps', 'macro', 'cg_mean', 'ufg_mean', 'cg_lo', 'cg_hi', 'ufg_lo', 'ufg_hi')}
    acc = 0.0
    for _ in range(int(round(eps_max / DEPS))):
        sxx = .5 * (m.sigma[0][0, 0] + m.sigma[0][1, 1])
        dl = ((-sxx + 2 * m.mu * .5 * (dEp[0, 0] + dEp[1, 1]) + lam * np.trace(dEp) - lam * DEPS) / (2 * m.mu + 2 * lam))
        m.step_hard(np.diag([dl, dl, DEPS]), dt); dEp = .5 * (m.D[0] + m.D[0].T) * dt; acc += DEPS
        z = m.sigma[m.sidx][:, 2, 2]
        r['eps'].append(acc); r['macro'].append(m.sigma[0][2, 2])
        r['cg_mean'].append(z[~u].mean()); r['ufg_mean'].append(z[u].mean())
        for nm, msk in (('cg', ~u), ('ufg', u)):
            r[nm + '_lo'].append(np.percentile(z[msk], 10)); r[nm + '_hi'].append(np.percentile(z[msk], 90))
    return {k: np.array(v) for k, v in r.items()}


g = json.load(open(EXP_FILE))['data']
EXP = dict(eps=np.array([r['strain'] for r in g]), macro=np.array([r['macro'] for r in g]),
           cg=np.array([r['cg'] for r in g]), fg=np.array([r['fg'] for r in g]))


def resid(runs):
    acc = []
    for r in runs:
        f = lambda y: np.interp(EXP['eps'], r['eps'], y)
        acc.append(np.concatenate([f(r['macro']) - EXP['macro'], f(r['cg_mean']) - EXP['cg'], f(r['ufg_mean']) - EXP['fg'],
                                   f(r['ufg_mean']) - f(r['cg_mean']) - (EXP['fg'] - EXP['cg'])]))
    return np.array(acc)


rms_of = lambda runs: float(np.sqrt((resid(runs) ** 2).mean()))
P0 = np.array([TAU_CG, TAU_UFG, TH_CG, GS_CG, TH_UFG, GS_UFG])


def study_A():
    A = {nm: [] for nm, _ in PATHS}
    for nm, d in PATHS:
        for s in range(101, 101 + nseed(30)):
            m = build(seed=s); load_vm(m, d, SIG_VM); A[nm].append(measures(m, d))
    sb = np.array([r['inplane'] for r in A['equibiaxial tension']]); ss = np.array([r['inplane'] for r in A['pure shear']])
    vb = np.array([r['vm'] for r in A['equibiaxial tension']]); vs = np.array([r['vm'] for r in A['pure shear']])
    summ = {nm: {k: ci95([r[k] for r in A[nm]]) for k in ('inplane', 'vm', 'along', 'diam')} for nm in A}
    summ['ratio_inplane'] = ci95(ss / sb); summ['ratio_vm'] = ci95(vs / vb)
    save('A_paths.json', dict(raw=A, summary=summ)); print('A', json.dumps(summ, default=float)[:300])
    return A


def study_B(A):
    B = dict(phi=[], inplane=[], inplane_ci=[], vm=[], vm_ci=[], colin=[])
    for phi in np.arange(-45, 46, 7.5):
        d = np.diag([np.cos(np.radians(phi)), np.sin(np.radians(phi)), 0.])
        rows = []
        for s in range(301, 301 + nseed(20)):
            m = build(seed=s); load_vm(m, d, SIG_VM); rows.append(measures(m, d))
        B['phi'].append(float(phi))
        for k in ('inplane', 'vm'):
            mu, _, h = ci95([r[k] for r in rows]); B[k].append(mu); B[k + '_ci'].append(h)
        B['colin'].append(float(np.mean([r['colin'] for r in rows])))
    epq = float(np.mean([r['epq'] for r in A['uniaxial tension']]))
    eq = {}
    for nm, d in PATHS:
        rows = []
        for s in range(201, 201 + nseed(10)):
            m = build(seed=s); load_eps(m, d, epq); rows.append(measures(m, d))
        eq[nm] = {k: ci95([r[k] for r in rows]) for k in ('inplane', 'vm', 'colin')}
    B['equal_plastic_strain'] = dict(epq=epq, res=eq)
    save('B_angle_sweep.json', B); print('B done')


CONF = [('baseline', {}, SIG_VM), ('alpha=0.25', dict(a_accom=.25), SIG_VM), ('alpha=0.5', dict(a_accom=.5), SIG_VM),
        ('alpha=2', dict(a_accom=2.), SIG_VM), ('f=0.15', dict(ufg_fract=.15), SIG_VM), ('f=0.30', dict(ufg_fract=.30), SIG_VM),
        ('f=0.60', dict(ufg_fract=.60), SIG_VM), ('f=0.80', dict(ufg_fract=.80), SIG_VM),
        ('CG rate x0.5', dict(theta_cg=TH_CG * .5), SIG_VM), ('CG rate x2', dict(theta_cg=TH_CG * 2), SIG_VM),
        ('UFG rate x0.5', dict(theta_ufg=TH_UFG * .5), SIG_VM), ('UFG rate x2', dict(theta_ufg=TH_UFG * 2), SIG_VM),
        ('no hardening', dict(theta_cg=0., theta_ufg=0.), SIG_VM), ('tau_UFG=100', dict(tau_ufg=100.), SIG_VM),
        ('tau_UFG=200', dict(tau_ufg=200.), SIG_VM), ('m=50', dict(eta=.02), SIG_VM), ('m=10', dict(eta=.10), SIG_VM),
        ('N=512', dict(n_sub=512), SIG_VM), ('no lattice rotation', dict(rotations=False), SIG_VM),
        ('sigma_vM=260', {}, 260.), ('sigma_vM=400', {}, 400.)]


def study_C():
    C = []
    for lab, kw, tgt in CONF:
        res = {}
        for nm, d in PATHS:
            res[nm] = []
            for s in range(201, 201 + nseed(10)):
                m = build(seed=s, **kw); load_vm(m, d, tgt); res[nm].append(measures(m, d))
        rip = np.array([r['inplane'] for r in res['pure shear']]) / np.array([r['inplane'] for r in res['equibiaxial tension']])
        rvm = np.array([r['vm'] for r in res['pure shear']]) / np.array([r['vm'] for r in res['equibiaxial tension']])
        C.append(dict(label=lab, target=tgt, ratio_inplane=ci95(rip), ratio_vm=ci95(rvm),
                      inplane={nm: float(np.mean([r['inplane'] for r in res[nm]])) for nm in res},
                      vm={nm: float(np.mean([r['vm'] for r in res[nm]])) for nm in res},
                      colin={nm: float(np.mean([r['colin'] for r in res[nm]])) for nm in res}))
        print('C', lab, C[-1]['ratio_inplane'][0], C[-1]['ratio_vm'][0])
    save('C_path_sensitivity.json', C)


FR = [0.15, 0.25, 0.35, 0.43, 0.50, 0.60, 0.70, 0.80]


def study_D():
    D = {}
    for f in FR:
        D[f'svm330_{f}'] = []
        for s in range(401, 401 + nseed(30)):
            m = build(seed=s, ufg_fract=f); load_vm(m, UNI, SIG_VM); D[f'svm330_{f}'].append(measures(m, UNI))
        for e in (0.01, 0.02):
            D[f'eps{e}_{f}'] = []
            for s in range(501, 501 + nseed(20)):
                m = build(seed=s, ufg_fract=f); load_eps(m, UNI, e); D[f'eps{e}_{f}'].append(measures(m, UNI))
    summ = {k: {q: ci95([r[q] for r in v]) for q in ('inplane', 'vm', 'diam', 'vm_p99', 'epq')} for k, v in D.items()}
    save('D_fraction.json', dict(raw=D, summary=summ)); print('D done')


def convexity(x, y):
    P = np.column_stack([x, y]); h = ConvexHull(P)
    A = .5 * abs(np.dot(P[:, 0], np.roll(P[:, 1], -1)) - np.dot(P[:, 1], np.roll(P[:, 0], -1)))
    depth = np.max(np.min(-(P @ h.equations[:, :2].T + h.equations[:, 2]), axis=1))
    return dict(area_deficit=float(1 - A / h.volume), max_depth_MPa=float(depth))


def study_E():
    E = dict(snapshots=[], macro={})
    def env(m, label):
        o = dict(label=label)
        for nm, mask in (('CG', ~m.is_ufg), ('UFG', m.is_ufg)):
            for pct, tag in ((95., 'outer'), (100., 'union')):
                (xi, yi), (xo, yo) = m.tys_envelopes(mask=mask, n_th=1440, pct_outer=pct)
                o[nm + '_inner'] = convexity(xi[:-1], yi[:-1]); o[nm + '_' + tag] = convexity(xo[:-1], yo[:-1])
        return o
    m = build(seed=11)
    for t in (100, 170, 240, 330):
        load_vm(m, UNI, t); E['snapshots'].append(env(m, f'uniaxial {t}'))
    for nm, d in (PATHS[0], PATHS[2]):
        m = build(seed=11); load_vm(m, d, SIG_VM); E['snapshots'].append(env(m, f'{nm} 330'))

    def vm_eps(e):
        d = dev(e); return float(np.sqrt(2 / 3 * np.tensordot(d, d)))

    def probe(m0, offsets=(1e-4, 5e-4, 2e-3), n_dirs=72 if not QUICK else 24):
        res = {o: [] for o in offsets}; dr = []
        for th in np.linspace(0, 2 * np.pi, n_dirs, endpoint=False):
            m = copy.deepcopy(m0); e0 = m.eps_p.copy(); d = np.zeros((3, 3)); d[0, 0], d[1, 1] = np.cos(th), np.sin(th)
            got, prev, w2 = {}, m.eps_p.copy(), []
            while len(got) < len(offsets):
                m.step(d, 2e-4); dep = m.eps_p - prev; prev = m.eps_p.copy(); w2.append(float(np.tensordot(d, dep)))
                for o in offsets:
                    if o not in got and vm_eps(m.eps_p - e0) >= o:
                        got[o] = (m.sigma[0][0, 0], m.sigma[0][1, 1], dep[0, 0], dep[1, 1])
            for o in offsets: res[o].append(got[o])
            dr.append(min(w2))
        return {o: np.array(v) for o, v in res.items()}, float(min(dr))

    def normality(L):
        x, y, dx, dy = L.T; n = len(x); a = []
        for i in range(n):
            tx, ty_ = x[(i + 1) % n] - x[i - 1], y[(i + 1) % n] - y[i - 1]
            a.append(np.degrees(np.arccos(np.clip((ty_ * dx[i] - tx * dy[i]) / (np.hypot(tx, ty_) * np.hypot(dx[i], dy[i])), -1, 1))))
        return np.array(a)
    mv = build(seed=11)
    mp = build(seed=11); load_vm(mp, UNI, SIG_VM)
    s0 = mp.sigma[0].copy(); n = int(np.ceil(np.sqrt((s0 ** 2).sum()) / 2))
    for _ in range(n): mp.step(-s0 / n, 2e-4)
    for lab, m0 in (('virgin', mv), ('prestrained', mp)):
        L, dmin = probe(m0)
        for o, arr in L.items():
            na = normality(arr)
            E['macro'][f'{lab}_{o}'] = dict(conv=convexity(arr[:, 0], arr[:, 1]), normality_median_deg=float(np.median(na)),
                                            normality_p90_deg=float(np.percentile(na, 90)), x=arr[:, 0].tolist(), y=arr[:, 1].tolist())
        E['macro'][lab + '_drucker_min'] = dmin
    save('E_convexity.json', E); print('E done')


def study_F():
    k_tau = 0.301 / 2.903; dmean = dict(cg=22.8e-6, ufg=1.2e-6)
    def gs_mod(s_ln, off):
        def mod(m):
            rng = np.random.default_rng(1000 + off + m.tc0_grain.size); tc = m.tc0_grain.copy()
            for key, mask, tbar in (('cg', ~m.is_ufg, TAU_CG), ('ufg', m.is_ufg, TAU_UFG)):
                n = int(mask.sum()); mu = np.log(dmean[key]) - .5 * s_ln ** 2
                d = np.exp(rng.normal(mu, s_ln, n)) if s_ln > 0 else np.full(n, dmean[key])
                x = d ** -.5; tc[mask] = tbar + k_tau * (x - x.mean())
            m.tc0_grain[:] = np.maximum(tc, 5.)
            m.tau_c = m.tc0_grain[:, None] * m.crss_ratio[None, :] * m._hard_factor(m.gamma.sum(1, keepdims=True))
        return mod
    F = dict(grain_size=[])
    for s_ln in (0., .3, .5, .7):
        runs = [tension(seed=s, p=P0, mod=gs_mod(s_ln, s)) for s in SEEDS]
        dm = smooth(np.mean([r['ufg_mean'] - r['cg_mean'] for r in runs], 0)); i = int(np.argmax(dm))
        F['grain_size'].append(dict(s_ln=s_ln, rms=rms_of(runs), peak=float(dm[i]), relax=float(100 * (dm[i] - dm[-1]) / dm[i]),
                                    width_cg_4=float(np.interp(.04, runs[0]['eps'], np.mean([r['cg_hi'] - r['cg_lo'] for r in runs], 0))),
                                    width_ufg_4=float(np.interp(.04, runs[0]['eps'], np.mean([r['ufg_hi'] - r['ufg_lo'] for r in runs], 0)))))
        print('F', F['grain_size'][-1])
    save('F_grainsize.json', F)


def study_GH():
    names = ['tau_CG', 'tau_UFG', 'Theta_CG', 'Gsat_CG', 'Theta_UFG', 'Gsat_UFG']
    rvec = lambda q: resid([tension(seed=s, p=np.exp(q)) for s in SEEDS]).mean(0)
    q0 = np.log(P0); r0 = rvec(q0); h = .03; J = np.zeros((len(r0), 6))
    for i in range(6):
        e = np.zeros(6); e[i] = h; J[:, i] = (rvec(q0 + e) - rvec(q0 - e)) / (2 * h)
    sv = np.linalg.svd(J, compute_uv=False)
    Jn = J.copy()                                   # reparametrise: tau, initial rate, Gamma_sat
    for it, ith, igs in ((0, 2, 3), (1, 4, 5)):
        Jn[:, it] = J[:, it] - J[:, ith]; Jn[:, igs] = J[:, igs] + J[:, ith]
    cols = [0, 1, 2, 4]; Jc = Jn[:, cols]
    s2 = float((r0 ** 2).sum()) / (len(r0) - len(cols)); se = np.sqrt(np.diag(s2 * np.linalg.inv(Jc.T @ Jc)))
    G = dict(sv_rel=(sv / sv[0]).tolist(), rel_se_gsat_fixed=dict(zip(['tau_CG', 'tau_UFG', 'rate_CG', 'rate_UFG'], se.tolist())))
    save('G_identifiability.json', G); print('G', G)
    H = []
    for mult in (.5, 1., 2., 4., 10.):
        P = P0.copy(); P[[2, 3, 4, 5]] *= mult
        runs = [tension(seed=s, p=P, eps_max=.10) for s in SEEDS]
        cut = [{k: v[r['eps'] <= .045 + 1e-9] for k, v in r.items()} for r in runs]
        mac = np.mean([r['macro'] for r in runs], 0); e = runs[0]['eps']
        H.append(dict(mult=mult, rms_fit=rms_of(cut), macro_4p2=float(np.interp(.042, e, mac)), macro_10=float(np.interp(.10, e, mac))))
        print('H', H[-1])
    save('H_extrapolation.json', H)


if __name__ == '__main__':
    print('calibrated misfit', rms_of([tension(seed=s, p=P0) for s in SEEDS]), 'MPa (expected 11.2)')
    A = study_A(); study_B(A); study_C(); study_D(); study_E(); study_F(); study_GH()
