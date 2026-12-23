"""
Production run of the submitted manuscript: uniaxial tension with
per-constituent saturating hardening (Figs 2 and 3), loading paths compared
at equal von Mises stress, Taylor factors and the comparison with the
homogeneous reference materials.

Adapted from the authors' working script: the hard-coded folders of the
original session are replaced by paths relative to this file. The
computations are unchanged.

    python production_v2.py      # about 1 min; writes sims/production_v2.json and sims/isc_v2.json
"""
import json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'src'))   # works without installation too
import STYS as ty
W = str(HERE)                                  # input data live next to this script
OUTDIR = HERE / 'sims'; OUTDIR.mkdir(exist_ok=True)

# ---- identified parameters (fit_voce.py, objective includes Delta-sigma) ----
TAU_CG, TAU_UFG = 43.4, 135.0
TH_CG, GS_CG = 2.65, 0.270
TH_UFG, GS_UFG = 0.1062, 0.050
RMS_FIT = 11.16
FF, NSUB, SEEDS, DEPS = 0.43, 216, (3, 11, 23), 1e-4

PAR = dict(hardening='voce', theta_cg=TH_CG, gsat_cg=GS_CG,
           theta_ufg=TH_UFG, gsat_ufg=GS_UFG)
UNI = np.diag([1.0, 0.0, 0.0])
BIA = np.diag([1.0, 1.0, 0.0])
SHR = np.diag([1.0, -1.0, 0.0])
PATHS = (('equibiaxial tension', BIA), ('uniaxial tension', UNI),
         ('pure shear', SHR))
SIG_VM = 330.0
OUT = {}


def vm(s):
    d = s - np.eye(3) * np.trace(s) / 3.0
    return float(np.sqrt(1.5 * np.tensordot(d, d)))


def build(seed=11, **kw):
    p = dict(crystal='FCC', n_sub=NSUB, seed=seed, ufg_fract=FF,
             tau_ufg=TAU_UFG, tau_cg=TAU_CG)
    p.update(PAR); p.update(kw)
    return ty.make_model(**p)


def load_vm(m, direction, target, dsig=2.0):
    d = np.asarray(direction, float); d = d / np.sqrt((d ** 2).sum())
    while vm(m.sigma[0]) < target - 1e-9:
        m.step(d * dsig, 2e-4)
    return float(np.arctan2(d[1, 1], d[0, 0]))


def tension(seed=11, eps_max=0.045, deps=DEPS, **kw):
    m = build(seed=seed, **kw)
    u = m.is_ufg
    dt = deps / m.gdot0; lam = 2 * m.mu * m.nu / (1 - 2 * m.nu)
    acc, dEp = 0.0, np.zeros((3, 3))
    k = ('eps', 'macro', 'cg_mean', 'ufg_mean', 'cg_lo', 'cg_hi',
         'ufg_lo', 'ufg_hi')
    r = {x: [] for x in k}
    for _ in range(int(eps_max / deps)):
        sxx = 0.5 * (m.sigma[0][0, 0] + m.sigma[0][1, 1])
        dl = ((-sxx + 2 * m.mu * .5 * (dEp[0, 0] + dEp[1, 1]) + lam * np.trace(dEp)
               - lam * deps) / (2 * m.mu + 2 * lam))
        m.step_hard(np.diag([dl, dl, deps]), dt)
        dEp = .5 * (m.D[0] + m.D[0].T) * dt; acc += deps
        z = m.sigma[m.sidx][:, 2, 2]
        r['eps'].append(acc); r['macro'].append(float(m.sigma[0][2, 2]))
        r['cg_mean'].append(float(z[~u].mean())); r['ufg_mean'].append(float(z[u].mean()))
        r['cg_lo'].append(float(np.percentile(z[~u], 10)))
        r['cg_hi'].append(float(np.percentile(z[~u], 90)))
        r['ufg_lo'].append(float(np.percentile(z[u], 10)))
        r['ufg_hi'].append(float(np.percentile(z[u], 90)))
    return {x: np.array(v) for x, v in r.items()}


def smooth(y, w=41):
    k = np.ones(w) / w
    return np.convolve(np.pad(y, (w // 2, w // 2), mode='edge'), k, mode='valid')[:len(y)]


exp = json.load(open(f'{W}/sl2023_clean.json'))
g = exp['data']
E = dict(f=exp['f_fit'], eps=np.array([r['strain'] for r in g]),
         macro=np.array([r['macro'] for r in g]),
         cg=np.array([r['cg'] for r in g]), fg=np.array([r['fg'] for r in g]),
         cg_w=np.array([r['cg_hi'] - r['cg_lo'] for r in g]),
         fg_w=np.array([r['fg_hi'] - r['fg_lo'] for r in g]))

print('=' * 74)
print('1.  UNIAXIAL TENSION WITH PER-CONSTITUENT SATURATING HARDENING')
print('=' * 74)
runs = [tension(seed=s) for s in SEEDS]
run = {k: np.mean([r[k] for r in runs], 0) for k in runs[0]}
f = lambda y: np.interp(E['eps'], run['eps'], y)
res = np.concatenate([f(run['macro']) - E['macro'], f(run['cg_mean']) - E['cg'],
                      f(run['ufg_mean']) - E['fg']])
d_mod = smooth(run['ufg_mean'] - run['cg_mean'])
s_mod = smooth(run['macro'])
i = int(np.argmax(d_mod)); d_exp = E['fg'] - E['cg']; j = int(np.argmax(d_exp))
print(f'''  identified: tau_c,CG = {TAU_CG:.1f} MPa, tau_c,UFG = {TAU_UFG:.1f} MPa
              Theta_CG = {TH_CG:.2f}, Gamma_sat,CG = {GS_CG:.3f}
              Theta_UFG = {TH_UFG:.3f}, Gamma_sat,UFG = {GS_UFG:.3f}
  rms over the three stress curves          : {np.sqrt((res**2).mean()):.1f} MPa
  rms including the Delta-sigma residual    : {RMS_FIT:.1f} MPa
  Delta-sigma   model  peak {d_mod[i]:.0f} MPa @ {s_mod[i]:.0f} MPa, final {d_mod[-1]:.0f}, '''
      f'''relaxation {100*(d_mod[i]-d_mod[-1])/d_mod[i]:.0f} %
                experiment peak {d_exp[j]:.0f} MPa @ {E["macro"][j]:.0f} MPa, final {d_exp[-1]:.0f}, '''
      f'''relaxation {100*(d_exp[j]-d_exp[-1])/d_exp[j]:.0f} %
  rms of Delta-sigma vs experiment          : '''
      f'''{np.sqrt(((np.interp(E["macro"], s_mod, d_mod) - d_exp)**2).mean()):.1f} MPa''')
OUT['run'] = {k: v.tolist() for k, v in run.items()}
OUT['params'] = dict(tau_cg=TAU_CG, tau_ufg=TAU_UFG, theta_cg=TH_CG,
                     gsat_cg=GS_CG, theta_ufg=TH_UFG, gsat_ufg=GS_UFG,
                     f=FF, n_sub=NSUB, rms=RMS_FIT, law='voce')
OUT['exp'] = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in E.items()}

# accommodation sensitivity for Fig 3b
lo = {k: np.mean([tension(seed=s, a_accom=0.25)[k] for s in SEEDS], 0)
      for k in ('eps', 'cg_lo', 'cg_hi', 'ufg_lo', 'ufg_hi')}
OUT['run_accom025'] = {k: v.tolist() for k, v in lo.items()}

print('\n' + '=' * 74)
print('2.  LOADING PATHS AT EQUAL VON MISES STRESS')
print('=' * 74)
iscs, tab = {}, {}
for nm, d in PATHS:
    acc = []
    for s in SEEDS:
        m = build(seed=s)
        load_vm(m, d, SIG_VM)
        p = m.isc_points()[:, :2]; u = m.is_ufg
        acc.append((float(np.hypot(*(p[u].mean(0) - p[~u].mean(0)))),
                    float(m.isc_diameter())))
    tab[nm] = dict(dsig=float(np.mean([a[0] for a in acc])),
                   diam=float(np.mean([a[1] for a in acc])))
    m = build(seed=11); ang = load_vm(m, d, SIG_VM)
    st = m.cluster_stats(load_angle=ang)
    rows = m.yield_lines_by_grain()
    iscs[nm] = dict(target=SIG_VM, sigma_vm=vm(m.sigma[0]),
                    macro=[float(m.sigma[0][0, 0]), float(m.sigma[0][1, 1])],
                    cg=m.isc_points()[~m.is_ufg][:, :2].tolist(),
                    ufg=m.isc_points()[m.is_ufg][:, :2].tolist(),
                    stats=st,
                    lines_cg=[[float(a), float(b), float(t), int(gg)]
                              for a, b, t, w, gg, uu in rows if not uu],
                    lines_ufg=[[float(a), float(b), float(t), int(gg)]
                               for a, b, t, w, gg, uu in rows if uu])
    print(f'  {nm:22s} Delta-sigma = {tab[nm]["dsig"]:6.1f} MPa   '
          f'ISC diameter = {tab[nm]["diam"]:6.1f} MPa')
r = tab['pure shear']['dsig'] / tab['equibiaxial tension']['dsig']
print(f'  shear / equibiaxial contrast at equal sigma_vM = {r:.2f} x')
OUT['paths_vm'] = tab

# uniaxial evolution for Fig 2, at four von Mises levels
snaps = []
m = build(seed=11)
for tgt in (100, 170, 240, 330):
    ang = load_vm(m, UNI, float(tgt))
    rows = m.yield_lines_by_grain()
    snaps.append(dict(target=tgt, macro=[float(m.sigma[0][0, 0]), float(m.sigma[0][1, 1])],
                      cg=m.isc_points()[~m.is_ufg][:, :2].tolist(),
                      ufg=m.isc_points()[m.is_ufg][:, :2].tolist(),
                      stats=m.cluster_stats(load_angle=ang),
                      lines_cg=[[float(a), float(b), float(t), int(gg)]
                                for a, b, t, w, gg, uu in rows if not uu],
                      lines_ufg=[[float(a), float(b), float(t), int(gg)]
                                 for a, b, t, w, gg, uu in rows if uu]))
    print(f'  uniaxial {tgt:3d} MPa -> Delta-sigma '
          f'{snaps[-1]["stats"]["centroid_dist"]:6.1f} MPa')
iscs['uniaxial_series'] = snaps

print('\n' + '=' * 74)
print('3.  TAYLOR FACTORS AND THE ZEROTH-ORDER LAW  Delta-sigma = M Delta-tau_c')
print('=' * 74)
taylor = {}
for nm, d in PATHS:
    acc = []
    for s in SEEDS:
        m = ty.make_model(crystal='FCC', n_sub=NSUB, seed=s, tau_c0=TAU_CG,
                          C1=0.0, C2=0.0)
        dn = d / np.sqrt((d ** 2).sum())
        while m.eps_p_eq < 2e-3:
            m.step(dn * 1.0, 2e-4)
        acc.append(vm(m.sigma[0]) / TAU_CG)
    taylor[nm] = float(np.mean(acc))
M = taylor['uniaxial tension']
dtau = TAU_UFG - TAU_CG
print(f'  M = ' + ', '.join(f'{taylor[n]:.2f} ({n})' for n, _ in PATHS))
print(f'  M (uniaxial) x (tau_UFG - tau_CG) = {M:.2f} x {dtau:.1f} = {M*dtau:.0f} MPa')
print(f'  computed Delta-sigma, uniaxial, at sigma_vM = 330 MPa: '
      f'{tab["uniaxial tension"]["dsig"]:.0f} MPa')
OUT['taylor'] = taylor

print('\n' + '=' * 74)
print('4.  CRSS AGAINST THE HOMOGENEOUS REFERENCE MATERIALS')
print('=' * 74)
refp = json.load(open(f'{W}/sl2023_homog_refs.json'))
# Ludwik parameters re-fitted here so the script is self-contained
from scipy.optimize import curve_fit
E_NI = 200e3
lud = {}
for k, epmin, sylo in (('cg', 2e-3, 60.0), ('fg', 1.5e-3, 200.0)):
    e = np.array(refp[k]['eps']); s_ = np.array(refp[k]['sig'])
    o = np.argsort(e); e, s_ = e[o], s_[o]
    ep = e - s_ / E_NI
    mm = (ep > epmin) & (e <= 0.045)
    fn = lambda x, sy, K, n: sy + K * np.power(np.maximum(x, 0), n)
    pp, _ = curve_fit(fn, ep[mm], s_[mm], p0=[s_[mm].min() * .85, 600, .4],
                      bounds=([sylo, 1, .05], [1500, 1e5, 1.]), maxfev=60000)
    lud[k] = pp
    sy02 = fn(0.002, *pp)
    print(f'  homogeneous {k.upper():3s}: sigma_0.2 = {sy02:6.1f} MPa  ->  '
          f'tau_c = sigma_0.2 / M = {sy02/M:5.1f} MPa')
    lud[k + '_tau'] = float(sy02 / M)
print(f'''  identified   tau_c,CG  = {TAU_CG:5.1f} MPa   vs {lud['cg_tau']:5.1f} MPa from the
               homogeneous CG reference  -> difference {100*(TAU_CG-lud['cg_tau'])/lud['cg_tau']:+.0f} %
  identified   tau_c,UFG = {TAU_UFG:5.1f} MPa   vs {lud['fg_tau']:5.1f} MPa from the
               homogeneous FG reference (d = 2.1 um, coarser than the 1.2 um
               shell grains of the harmonic structure) -> {100*(TAU_UFG-lud['fg_tau'])/lud['fg_tau']:+.0f} %''')
for lab, dcg, dufg in (('HS internal grain sizes 22.8 / 1.2 um', 22.8e-6, 1.2e-6),
                       ('homogeneous references 26 / 2.1 um', 26.0e-6, 2.1e-6)):
    dd = dufg ** -0.5 - dcg ** -0.5
    print(f'  Hall-Petch k from {lab}: {M*dtau/dd:.3f} MPa m^1/2')
OUT['refs_tau'] = {k: lud[k + '_tau'] for k in ('cg', 'fg')}
OUT['hallpetch'] = dict(M=M, dsy=M * dtau,
                        k_internal=M * dtau / (1.2e-6 ** -.5 - 22.8e-6 ** -.5),
                        k_reference=M * dtau / (2.1e-6 ** -.5 - 26.0e-6 ** -.5))

print('\n' + '=' * 74)
print('5.  HDI BACK STRESS')
print('=' * 74)
fv = E['f']
hdi_e = fv * d_exp
hdi_m = fv * np.interp(E['macro'], s_mod, d_mod)
print('   sigma_bar   HDI(expt)   HDI(model)   HDI/sigma_bar (expt)')
for k in range(0, len(E['eps']), 2):
    print(f'   {E["macro"][k]:8.0f}   {hdi_e[k]:8.0f}   {hdi_m[k]:9.0f}   '
          f'{100*hdi_e[k]/E["macro"][k]:14.0f} %')
print(f'  peak HDI back stress {hdi_e.max():.0f} MPa at '
      f'{E["macro"][int(np.argmax(hdi_e))]:.0f} MPa applied '
      f'({100*hdi_e.max()/E["macro"][int(np.argmax(hdi_e))]:.0f} % of applied)')
OUT['hdi'] = dict(f=fv, expt=hdi_e.tolist(), model=hdi_m.tolist(),
                  peak=float(hdi_e.max()),
                  peak_at=float(E['macro'][int(np.argmax(hdi_e))]))

json.dump(OUT, open(OUTDIR / 'production_v2.json', 'w'))
json.dump(iscs, open(OUTDIR / 'isc_v2.json', 'w'))
print(f'\nwrote {OUTDIR}/production_v2.json and isc_v2.json')
