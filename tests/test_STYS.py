"""Verification tests for the S-TYS cellular automata model (STYS.py).

Run with:   python -m pytest -q test_STYS.py
Each test checks one property that follows exactly, or within a stated
tolerance, from the equations of the paper:

  Eq. (1)  sigma_bar - sigma_i = L (eps_p,i - eps_p_bar)     (Kroner law)
  Eq. (2)  gdot = gdot0 (tau / tau_c)^m,  m = 1/eta           (Frost-Ashby)
  Eq. (4)  tau_c = tau_c0 [1 + Theta (1 - exp(-Gamma/Gamma_sat))]  (Voce)

Calibrated parameters: tau_c0 = 43.4 / 135.0 MPa (CG / UFG), Theta = 2.65 /
0.1062, Gamma_sat = 0.270 / 0.050, f = 0.43, N = 216, alpha = 1.
"""
import copy
import numpy as np
import pytest

import STYS as ty

TAU_CG, TAU_UFG = 43.4, 135.0
PAR = dict(hardening='voce', theta_cg=2.65, gsat_cg=0.270,
           theta_ufg=0.1062, gsat_ufg=0.050)
UNI = np.diag([1.0, 0.0, 0.0])
BIA = np.diag([1.0, 1.0, 0.0]) / np.sqrt(2)
SHR = np.diag([1.0, -1.0, 0.0]) / np.sqrt(2)


def vm(s):
    d = s - np.eye(3) * np.trace(s) / 3.0
    return float(np.sqrt(1.5 * np.tensordot(d, d)))


def build(seed=11, **kw):
    p = dict(crystal='FCC', n_sub=216, seed=seed, ufg_fract=0.43,
             tau_ufg=TAU_UFG, tau_cg=TAU_CG)
    p.update(PAR)
    p.update(kw)
    return ty.make_model(**p)


def load_vm(m, d, target, dsig=2.0):
    d = d / np.sqrt((d ** 2).sum())
    while vm(m.sigma[0]) < target:
        m.step(d * dsig, 2e-4)
    return m


# ------------------------------------------------------------------ Eq. (1)
def test_accommodation_modulus():
    """L = 2 alpha mu (1 - beta), beta = 2(4-5nu)/[15(1-nu)] -> 83.8 GPa."""
    m = build()
    beta = 2 * (4 - 5 * 0.3) / (15 * (1 - 0.3))
    assert abs(beta - 0.47619) < 1e-4
    assert abs(m.M - 83809.5) < 1.0          # MPa


def test_interaction_law_holds_exactly():
    """Every grain obeys Eq. (1) to round-off.  The cellular automata evaluate the
    local stresses from the plastic strains at the start of each step, so the
    check uses the plastic strains saved just before a (zero-load) step."""
    m = load_vm(build(), UNI, 330.0)
    Ep_before = m.Ep.copy()
    m.step(np.zeros((3, 3)), 2e-4)
    s_bar = m.sigma[0]
    e_bar = Ep_before[m.sidx].mean(0)
    S, Ep = m.sigma[m.sidx], Ep_before[m.sidx]
    lhs = s_bar[None] - S
    rhs = m.M * (Ep - e_bar[None])
    assert np.abs(lhs - rhs).max() < 1e-8 * np.abs(lhs).max()


def test_mean_local_stress_equals_macroscopic_stress():
    """Volume average of the local stresses is the applied stress."""
    m = load_vm(build(), SHR, 330.0)
    assert np.allclose(m.sigma[m.sidx].mean(0), m.sigma[0], atol=1e-8)


def test_hdi_identity():
    """Rule of mixtures: CG deviation = -f Delta_sigma, UFG = +(1-f) Delta_sigma."""
    m = load_vm(build(), UNI, 330.0)
    u = m.is_ufg
    f = u.mean()
    S = m.sigma[m.sidx]
    s_cg, s_ufg = S[~u].mean(0), S[u].mean(0)
    dsig = s_ufg - s_cg
    assert np.allclose(s_cg - m.sigma[0], -f * dsig, atol=1e-8)
    assert np.allclose(s_ufg - m.sigma[0], (1 - f) * dsig, atol=1e-8)


# ------------------------------------------------------------------ Eq. (2)
def test_resolved_shear_stress_independent():
    """tau = s.sigma.n computed independently from the rotation matrices."""
    m = build(seed=5, n_sub=27, ufg_fract=0.0)
    m.sigma[m.sidx] = np.diag([100.0, -30.0, 0.0])
    sS, nS = None, None
    mS, sS, _ = ty.fcc_systems()
    k = 0
    R = m.R[k]
    S = m.sigma[m.sidx][k]
    tau_model = np.einsum('kij,ij->k', m.P_c, R.T @ S @ R)
    tau_indep = np.array([(R @ s) @ S @ (R @ n) for n, s in zip(mS, sS)])
    assert np.allclose(tau_model, tau_indep, atol=1e-9)


def test_elastic_regime_has_no_internal_stress():
    """Far below yield the clouds collapse onto the applied stress."""
    m = load_vm(build(), UNI, 10.0)
    spread = np.abs(m.sigma[m.sidx] - m.sigma[0]).max()
    assert spread < 1e-3                       # MPa


def test_rate_sensitivity_exponent():
    """Single grain (no internal stress): a 5 % higher stress raises the plastic
    strain rate by 1.05^m, m = 1/eta = 20, as Eq. (2) requires."""
    rates = []
    for sig in (40.0, 42.0):
        m = ty.make_model(crystal='FCC', n_sub=1, seed=3, tau_c0=50.0,
                          C1=0.0, C2=0.0, rotations=False)
        m.step(UNI * sig, 1e-6)                # load in one tiny step
        e0 = m.eps_p_eq
        m.step(np.zeros((3, 3)), 1e-3)         # hold
        rates.append((m.eps_p_eq - e0) / 1e-3)
    assert abs(rates[1] / rates[0] / 1.05 ** 20 - 1) < 0.01


# ------------------------------------------------------- aggregate checks
def test_taylor_factor_between_sachs_and_taylor():
    """M of a random FCC aggregate lies between Sachs (2.24) and Taylor (3.06)."""
    m = ty.make_model(crystal='FCC', n_sub=216, seed=3, tau_c0=TAU_CG,
                      C1=0.0, C2=0.0)
    d = UNI
    while m.eps_p_eq < 2e-3:
        m.step(d * 1.0, 2e-4)
    M = vm(m.sigma[0]) / TAU_CG
    assert 2.6 < M < 3.06


def test_time_step_converged():
    """Delta eps = 1e-4 against 5e-5: macroscopic stress at 4 % within 1 %."""
    res = []
    for de in (1e-4, 5e-5):
        m = build(seed=3)
        e, s = m.uniaxial_hard(eps_max=0.04, deps=de)
        res.append(s[-1])
    assert abs(res[0] - res[1]) / res[1] < 0.01


def test_inner_envelope_is_convex():
    """The inner boundary of each TYS is an intersection of slabs: convex."""
    from scipy.spatial import ConvexHull
    m = load_vm(build(), UNI, 330.0)
    for mask in (m.is_ufg, ~m.is_ufg):
        (xi, yi), _ = m.tys_envelopes(mask=mask, n_th=1440)
        P = np.column_stack([xi[:-1], yi[:-1]])
        area = 0.5 * abs(np.dot(P[:, 0], np.roll(P[:, 1], -1))
                         - np.dot(P[:, 1], np.roll(P[:, 0], -1)))
        assert 1 - area / ConvexHull(P).volume < 1e-4


def test_separation_tensor_collinear_with_loading():
    """The centroid-separation tensor is collinear with the deviatoric load."""
    for d in (UNI, BIA, SHR):
        m = load_vm(build(), d, 330.0)
        u = m.is_ufg
        S = m.sigma[m.sidx]
        D = S[u].mean(0) - S[~u].mean(0)
        dev = lambda t: t - np.eye(3) * np.trace(t) / 3
        c = np.tensordot(dev(D), dev(d)) / np.sqrt(
            np.tensordot(dev(D), dev(D)) * np.tensordot(dev(d), dev(d)))
        assert c > 0.98


def test_isotropy_of_random_aggregate():
    """Loading along x or y gives the same separation, averaged over seeds."""
    a, b = [], []
    for s in range(10):
        for d, acc in ((UNI, a), (np.diag([0.0, 1.0, 0.0]), b)):
            m = load_vm(build(seed=100 + s), d, 330.0)
            u = m.is_ufg
            S = m.sigma[m.sidx]
            acc.append(vm(S[u].mean(0) - S[~u].mean(0)))
    assert abs(np.mean(a) - np.mean(b)) / np.mean(a) < 0.05


# --------------------------------------------------------------- hierarchy
def test_two_level_hierarchy_equivalent_to_one_level():
    """With the same L at both levels Eq. (1) telescopes: the grains of a
    two-level aggregate carry the same stresses as in a one-level aggregate
    of the same grains.  A different L inside the cells (a_accom2) does
    change them.  Linear hardening, no lattice rotation, sigma_vM = 200 MPa
    (at larger flow single grains amplify round-off, docs/USER_GUIDE.md)."""
    kw = dict(crystal='FCC', ufg_fract=0.43, tau_cg=TAU_CG, tau_ufg=TAU_UFG,
              C1=3.0, C2=3.0, rotations=False)
    two = ty.make_model(n_sub=12, depth=2, topology='units', seed=4, **kw)
    soft = ty.make_model(n_sub=12, depth=2, topology='units', seed=4, a_accom2=0.25, **kw)
    one = ty.make_model(n_sub=144, seed=4, **kw)
    one.R, one.is_ufg = two.R.copy(), two.is_ufg.copy()
    one.tc0_grain = two.tc0_grain.copy()
    one.tau_c = two.tau_c.copy()
    S = [load_vm(m, UNI, 200.0).sigma[m.sidx] for m in (one, two, soft)]
    assert np.abs(S[0] - S[1]).max() < 1e-6        # MPa
    assert np.abs(S[0] - S[2]).max() > 10.0
