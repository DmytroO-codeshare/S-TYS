"""
STYS.py  (package s-tys, version 1.1.0)
=======================================
Cellular-automata model of a ductile polycrystal: the system of thick yield
surfaces (S-TYS) and the internal stress clouds (ISC) of its constituents.
In earlier versions this file was called STYS.py.

Implementation of:
  Y.E. Beygelzimer, A.V. Spuskanyuk, "The thick yield surface: idea and
  approach for investigating its structure", Phil. Mag. A 79 (1999) 2437-2459.
  Y. Beygelzimer, A. Spuskanyuk, V. Varyukhin, "On the Loading Surface of
  Microinhomogeneous Materials", IOS Press (2001) 17-28.

Model summary
-------------
The RVE (0-level cell) is a hierarchical population of cells. Complex cells
contain child cells; simple cells are single crystals deforming by
crystallographic slip:

  slip kinematics (eqs. 3-7):   D = sum_a P^a gdot^a,  W^p = sum_a W^a gdot^a,
                                tau^a = (m^a (x) s^a) : S
  slip law        (eq. 28):     gdot^a = gdot0 * sign(tau) * |tau/tau_c|^(1/eta)
  hardening       (eq. 29):     tau_c^a = tau_c0 (1 + C1 g^a + C2 sum_b g^b)
  self-consistent interaction (eqs. 10-11):
                                dsig_child - dsig_parent = M (D_parent - D_child) dt
                                M = 2 a mu (1 - b),  b = 2(4-5nu)/(15(1-nu))
  moment stresses / unit rotations (eqs. 12-25):
                                mu_i = -m l^2 Phi_i;  lattice rotates when
                                m |Phi_i| >= theta_c, relaxing the moment.

Loading:  "soft" - stress increments dsig0 applied to the 0-level cell;
          "hard" - strain increments, dsig0 = E : (deps - D0*dt)  (eq. 26).

The "thick yield surface" is the union of the slip-plane pairs
|P^a : S| = tau_c^a of all simple cells (weight = cell volume fraction);
the ISC is the set of stress points of all simple cells.
"""

from __future__ import annotations
import numpy as np

__version__ = "1.1.0"

# Colours and symbols, the same as in the figures of the paper:
# CG blue circles, UFG orange triangles, macroscopic stress black squares,
# separation of the cloud centroids purple.  Blue and orange stay apart under
# the common forms of colour-vision deficiency.
PALETTE = {
    'cg': '#0072B2', 'cg_band': '#CFE4F2',
    'ufg': '#D55E00', 'ufg_band': '#F8E0D0',
    'macro': '#1A1A1A', 'dsigma': '#6A3D9A',
    'slip': '#8A97A8',
}
MARKERS = {'cg': 'o', 'ufg': '^', 'macro': 's', 'dsigma': 'D'}

# ----------------------------------------------------------------------------
# Slip-system catalogues (crystal frame; m = plane normal, s = slip direction)
# ----------------------------------------------------------------------------

def _norm(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def fcc_systems():
    """12 x {111}<110>. Returns (m, s, crss_ratio) lists."""
    planes = [(1, 1, 1), (-1, 1, 1), (1, -1, 1), (1, 1, -1)]
    m, s = [], []
    for p in planes:
        p = np.array(p, float)
        dirs = []
        for d in [(0, 1, -1), (1, 0, -1), (1, -1, 0),
                  (0, 1, 1), (1, 0, 1), (1, 1, 0)]:
            d = np.array(d, float)
            if abs(np.dot(p, d)) < 1e-12:
                dirs.append(d)
        for d in dirs[:3]:
            m.append(_norm(p)); s.append(_norm(d))
    return np.array(m), np.array(s), np.ones(len(m))


def bcc_systems():
    """12 x {110}<111>."""
    m, s = [], []
    for p in [(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)]:
        p = np.array(p, float)
        for d in [(1, 1, 1), (-1, 1, 1), (1, -1, 1), (1, 1, -1)]:
            d = np.array(d, float)
            if abs(np.dot(p, d)) < 1e-12:
                m.append(_norm(p)); s.append(_norm(d))
    return np.array(m), np.array(s), np.ones(len(m))


def hcp_systems(c_over_a=1.624, r_prism=8.0, r_pyr=15.0):
    """
    Mg-type HCP: 3 basal <a>, 3 prismatic <a>, 6 pyramidal-II <c+a>.
    crss_ratio gives tau_c of each family relative to basal (typical Mg:
    prismatic ~ 8x, pyramidal <c+a> ~ 15x basal at RT).
    Miller-Bravais -> Cartesian: a1 along x.
    """
    ca = c_over_a

    def dir4(u, v, t, w):  # [uvtw] -> cartesian
        return _norm([1.5 * u, (u + 2 * v) * np.sqrt(3) / 2, w * ca])

    def pl4(h, k, i, l):   # (hkil) -> cartesian normal
        return _norm([h, (h + 2 * k) / np.sqrt(3), l / ca])

    m, s, r = [], [], []
    a_dirs = [(2, -1, -1, 0), (-1, 2, -1, 0), (-1, -1, 2, 0)]
    # basal (0001)<11-20>
    for d in a_dirs:
        m.append(pl4(0, 0, 0, 1)); s.append(dir4(*d)); r.append(1.0)
    # prismatic {10-10}<11-20>
    for p, d in zip([(0, 1, -1, 0), (-1, 0, 1, 0), (1, -1, 0, 0)], a_dirs):
        m.append(pl4(*p)); s.append(dir4(*d)); r.append(r_prism)
    # pyramidal-II {11-22}<11-23>
    pyr = [((1, 1, -2, 2), (-1, -1, 2, 3)), ((-1, 2, -1, 2), (1, -2, 1, 3)),
           ((-2, 1, 1, 2), (2, -1, -1, 3)), ((-1, -1, 2, 2), (1, 1, -2, 3)),
           ((1, -2, 1, 2), (-1, 2, -1, 3)), ((2, -1, -1, 2), (-2, 1, 1, 3))]
    for p, d in pyr:
        mm, ss = pl4(*p), dir4(*d)
        ss = _norm(ss - np.dot(ss, mm) * mm)      # enforce s in plane
        m.append(mm); s.append(ss); r.append(r_pyr)
    return np.array(m), np.array(s), np.array(r)


CRYSTALS = {"FCC": fcc_systems, "BCC": bcc_systems, "HCP": hcp_systems}


# ----------------------------------------------------------------------------
# Texture presets (ideal orientations & fibres) and pole-figure helpers
# ----------------------------------------------------------------------------
# Ideal rolling components (FCC/BCC): Hirsch & Luecke, Acta Metall. 36 (1988)
# 2863; Kocks, Tome & Wenk, "Texture and Anisotropy" (CUP, 1998).
# BCC rolling fibres: Hoelscher, Raabe & Luecke, Steel Research 62 (1991) 567.
# Simple-shear (torsion) components: Montheillet, Cohen & Jonas, Acta Metall.
# 32 (1984) 2077; Canova, Kocks & Jonas, Acta Metall. 32 (1984) 211;
# Toth, Gilormini & Jonas, Acta Metall. 36 (1988) 3077.
# HCP (Mg): basal rolling texture, e.g. Agnew & Duygulu, Int. J. Plast. 21
# (2005) 1161; ideal HCP shear orientations: Beausir, Toth & Neale, Acta
# Mater. 55 (2007) 2695.
_D1010 = (1.5, np.sqrt(3) / 2, 0.0)          # <10-10> in cartesian (a1 || x)

TEXTURES = {
    # rolling (plane-strain / "pure shear") components, {ND}<RD>
    'cube':        ('ideal', (0, 0, 1), (1, 0, 0)),      # {001}<100>
    'goss':        ('ideal', (0, 1, 1), (1, 0, 0)),      # {011}<100>
    'brass':       ('ideal', (0, 1, 1), (2, 1, -1)),     # {011}<211>
    'copper':      ('ideal', (1, 1, 2), (1, 1, -1)),     # {112}<111>
    's':           ('ideal', (1, 2, 3), (6, 3, -4)),     # {123}<634>
    'alpha-fibre': ('fibre', (1, 1, 0), 'rd'),           # BCC <110> || RD
    'gamma-fibre': ('fibre', (1, 1, 1), 'nd'),           # BCC {111} || ND
    # torsion (simple-shear) components, {shear plane}<shear direction>
    'shear-A':     ('ideal', (1, 1, 1), (1, -1, 0)),     # A  {111}<110>
    'shear-B':     ('ideal', (1, -1, 2), (1, 1, 0)),     # B  {112}<110>
    'shear-C':     ('ideal', (0, 0, 1), (1, 1, 0)),      # C  {001}<110>
    # HCP (Mg-type)
    'basal':       ('fibre', (0, 0, 1), 'nd'),           # (0001) || ND rolling
    'fibre-1010':  ('fibre', _D1010, 'rd'),              # <10-10> || ED extrusion
}


def _align_R(c_ax, s_ax):
    """Rotation (crystal->sample) taking crystal axis c_ax onto sample s_ax."""
    a, b = _norm(c_ax), _norm(s_ax)
    v = np.cross(a, b); c = np.dot(a, b)
    if np.linalg.norm(v) < 1e-12:
        return np.eye(3) if c > 0 else rotvec_matrix(np.pi * _norm(np.cross(a, a + [1, 0, 0]) if abs(a[0]) < .9 else np.cross(a, a + [0, 1, 0])))
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K / (1 + c)


def _R_from_nd_rd(nd, rd):
    """Crystal->sample matrix for an ideal orientation {nd}<rd>."""
    n = _norm(nd); d = np.asarray(rd, float)
    d = _norm(d - np.dot(d, n) * n)
    return np.array([d, np.cross(n, d), n])


def make_texture(rng, ns, texture, spread_deg=10.0, crystal='FCC'):
    """Generate ns orientation matrices for a named texture preset."""
    if texture in (None, 'random'):
        return np.array([euler_matrix(rng.uniform(0, 2 * np.pi),
                                      np.arcsin(rng.uniform(-1, 1)),
                                      rng.uniform(0, 2 * np.pi)) for _ in range(ns)])
    kind, ax1, ax2 = TEXTURES[texture]
    sp = np.radians(spread_deg)
    out = []
    for _ in range(ns):
        if kind == 'ideal':
            R0 = _R_from_nd_rd(ax1, ax2)
        else:                                        # fibre
            s_ax = np.array([0, 0, 1.0]) if ax2 == 'nd' else np.array([1.0, 0, 0])
            R0 = rotvec_matrix(s_ax * rng.uniform(0, 2 * np.pi)) @ _align_R(ax1, s_ax)
        w = _norm(rng.normal(size=3)) * abs(rng.normal(0, sp))
        out.append(rotvec_matrix(w) @ R0)
    return np.array(out)


def _pole_family(pole, hexagonal=False):
    """Symmetric equivalents of a crystal pole (cartesian, unit vectors)."""
    p = _norm(pole)
    fam = []
    if hexagonal:
        for k in range(6):
            fam.append(rotvec_matrix([0, 0, k * np.pi / 3]) @ p)
    else:
        import itertools
        for perm in itertools.permutations(range(3)):
            for signs in itertools.product([1, -1], repeat=3):
                fam.append(np.array([signs[i] * p[perm[i]] for i in range(3)]))
    uni = []
    for v in fam:
        if not any(np.allclose(v, u) or np.allclose(v, -u) for u in uni):
            uni.append(v)
    return np.array(uni)


# ----------------------------------------------------------------------------
# Small tensor helpers
# ----------------------------------------------------------------------------

def euler_matrix(a, b, g):
    """Orientation matrix, eq. (24) of the paper (lower -> upper frame)."""
    ca, sa, cb, sb, cg, sg = np.cos(a), np.sin(a), np.cos(b), np.sin(b), np.cos(g), np.sin(g)
    return np.array([
        [cb * ca, -(cg * sa + sg * ca * sb),  sg * sa - cg * sb * ca],
        [cb * sa,  cg * ca - sg * sa * sb,  -(sg * ca + cg * sb * sa)],
        [sb,       sg * cb,                   cg * cb]])


def rotvec_matrix(phi):
    """Rotation matrix from a small rotation vector (Rodrigues)."""
    th = np.linalg.norm(phi)
    if th < 1e-14:
        return np.eye(3)
    k = phi / th
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def axial(W):
    """Axial vector w of an antisymmetric tensor W (W x = w cross x)."""
    return np.array([W[2, 1] - W[1, 2], W[0, 2] - W[2, 0], W[1, 0] - W[0, 1]]) / 2.0


def vm_eq_strain(E):
    """Equivalent (von Mises) strain measure, eq. (30)."""
    dev = E - np.trace(E) / 3 * np.eye(3)
    return (2.0 / 3.0 * np.tensordot(dev, dev)) ** 0.5


# ----------------------------------------------------------------------------
# The cellular model
# ----------------------------------------------------------------------------

class CellularPolycrystal:
    """
    Hierarchical cellular model. depth=1: RVE + n_sub simple grains.
    depth=2 with fractal_fraction>0: some first-level cells are complex and
    contain n_sub sub-grains each (self-similar structure, fig. 1c / fig. 2).

    With depth=2 the arrangement of the two constituents is set by `topology`:
      'random'     : UFG grains drawn at random from all simple cells (default);
      'core-shell' : UFG grains are first-level cells (the skeleton), CG grains
                     are the sub-grains of the complex first-level cells
                     (the cores); fractal_fraction is then 1 - ufg_fract;
      'units'      : every first-level cell is a structural unit that holds
                     the same share ufg_fract of UFG sub-grains.
    `plastic_accom=True` replaces Kroener's elastic accommodation by the
    secant plastic accommodation of Berveiller and Zaoui, see
    accommodation_factor().

    `a_accom2` is the accommodation factor of a sub-grain inside its parent
    cell; None = the same as a_accom.

    Note.  The interaction law is linear.  If both levels have the same
    accommodation modulus L, the level-1 terms cancel,
        s_grain = s_RVE + L (e_RVE - e_cell) + L (e_cell - e_grain)
                = s_RVE + L (e_RVE - e_grain),
    and a two-level aggregate behaves exactly as a one-level aggregate of the
    same grains.  Topology then changes nothing but the sampling; it acts
    only through a_accom2 != a_accom.
    """

    def __init__(self, crystal="FCC", n_sub=27, depth=1, fractal_fraction=0.0,
                 tau_c0=100.0, C1=1.0, C2=1.4, eta=0.05, gdot0=1.0,
                 a_accom=1.0, mu=80e3, nu=0.3,
                 rotations=True, m_rot=5e-5, theta_c=1e-4, l_unit=5e-7,
                 textured=False, seed=0,
                 ufg_fract=0.0, tau_ufg=None, tau_cg=None,
                 texture=None, texture_spread=10.0,
                 hardening='linear',
                 C1_cg=None, C2_cg=None, C1_ufg=None, C2_ufg=None,
                 theta_cg=None, theta_ufg=None,
                 gsat_cg=None, gsat_ufg=None,
                 topology='random', a_accom2=None, plastic_accom=False):
        """
        Stresses in MPa; m_rot, theta_c in MPa*m; l_unit in m.

        Bimodal (UFG/CG) grain structure:
          ufg_fract : area (= number, equal-sized cells) fraction of
                      ultrafine grains, 0..1.  N_ufg = round(ufg_fract*N).
          tau_ufg   : k1 - initial CRSS of the UFG subset, MPa.
          tau_cg    : k2 - initial CRSS of the CG subset, MPa
                      (default for both: tau_c0).
        The UFG subset is drawn at random (seeded) from the simple cells.

        Strain hardening, per constituent
        ---------------------------------
        hardening='linear' (default, the law of the original model)

            tau_c = tau_c0 [ 1 + C1 gamma^a + C2 sum_(b != a) gamma^b ]

          C1, C2      : coefficients applied to every grain (as before);
          C1_cg, C2_cg, C1_ufg, C2_ufg
                      : override C1/C2 for the coarse- and the ultrafine-
                        grained constituent separately.  Any left as None
                        falls back to the global C1/C2.

        hardening='voce'  (saturating)

            tau_c = tau_c0 [ 1 + Theta (1 - exp(-Gamma / Gamma_sat)) ]

          with Gamma the total accumulated slip of the grain,
          theta_cg / theta_ufg   : saturation amplitude of each constituent,
          gsat_cg  / gsat_ufg    : slip at which it saturates.

        Why this matters: with one hardening law for both constituents the
        difference between their flow stresses can only GROW with strain.
        Letting the two constituents harden differently -- in particular
        letting the ultrafine-grained skeleton saturate while the coarse
        grains go on hardening -- lets the difference peak and then DECAY,
        which is what in-situ diffraction measures in harmonic-structure
        materials.
        """
        self.rng = np.random.default_rng(seed)
        self.crystal = crystal
        mS, sS, ratio = (CRYSTALS[crystal]() if crystal != "HCP"
                         else hcp_systems())
        self.K = len(mS)
        # crystal-frame Schmid tensors  P = sym(s (x) m),  W = skew(s (x) m)
        sm = np.einsum('ki,kj->kij', sS, mS)
        self.P_c = 0.5 * (sm + np.transpose(sm, (0, 2, 1)))
        self.W_c = 0.5 * (sm - np.transpose(sm, (0, 2, 1)))
        self.crss_ratio = ratio

        # --- build hierarchy (parent index per cell; cell 0 = RVE) ---------
        if topology not in ('random', 'core-shell', 'units'):
            raise ValueError("topology must be 'random', 'core-shell' or 'units'")
        if topology != 'random' and (depth < 2 or not 0 < ufg_fract < 1):
            raise ValueError("topology='%s' needs depth=2 and 0 < ufg_fract < 1" % topology)
        self.topology = topology
        parents, levels, simple = [-1], [0], [False]
        if topology == 'core-shell':                  # exact number of UFG cells
            shell = self.rng.permutation(n_sub) < int(round(ufg_fract * n_sub))
        for i in range(n_sub):
            parents.append(0); levels.append(1)
            if topology == 'core-shell':
                cplx = not shell[i]
            elif topology == 'units':
                cplx = True
            else:
                cplx = depth >= 2 and self.rng.random() < fractal_fraction
            simple.append(not cplx)
        first = list(range(1, n_sub + 1))
        for i in first:
            if not simple[i]:
                for _ in range(n_sub):
                    parents.append(i); levels.append(2); simple.append(True)
        self.parent = np.array(parents)
        self.level = np.array(levels)
        self.simple = np.array(simple)
        self.n_cells = len(parents)
        self.children = [np.where(self.parent == i)[0] for i in range(self.n_cells)]
        # weights (volume fractions of the RVE)
        w = np.ones(self.n_cells)
        for i in range(1, self.n_cells):
            w[i] = w[self.parent[i]] / max(len(self.children[self.parent[i]]), 1)
        self.weight = w
        self.sidx = np.where(self.simple)[0]          # simple-cell indices
        ns = len(self.sidx)

        # --- material / model parameters -----------------------------------
        b = 2 * (4 - 5 * nu) / (15 * (1 - nu))
        self.M = 2 * a_accom * mu * (1 - b)           # effective modulus, MPa
        self.M2 = self.M if a_accom2 is None else 2 * a_accom2 * mu * (1 - b)
        self.M_cell = np.where(self.level == 2, self.M2, self.M)[:, None, None]
        self.mu, self.nu = mu, nu
        self.tau_c0, self.C1, self.C2 = tau_c0, C1, C2
        self.eta, self.gdot0 = eta, gdot0
        self.plastic_accom = bool(plastic_accom)
        self.rotations, self.m_rot, self.theta_c, self.l_unit = rotations, m_rot, theta_c, l_unit

        # --- state ----------------------------------------------------------
        # texture: None/'random', or a preset from TEXTURES ('cube', 'goss',
        # 'brass', 'copper', 's', 'alpha-fibre', 'gamma-fibre', 'shear-A/B/C',
        # 'basal', 'fibre-1010'); texture_spread = Gaussian scatter, degrees.
        if textured and texture is None:
            texture, texture_spread = 'cube', 0.0    # exact cube (legacy option)
        if texture in (None, 'random'):
            self.R = make_texture(self.rng, ns, None)
        else:
            self.R = make_texture(self.rng, ns, texture, texture_spread, crystal)
        self.sigma = np.zeros((self.n_cells, 3, 3))
        self.Ep = np.zeros((self.n_cells, 3, 3))      # accumulated plastic strain
        self.D = np.zeros((self.n_cells, 3, 3))
        self.Wp = np.zeros((self.n_cells, 3, 3))
        # per-grain initial CRSS (bimodal UFG/CG structure if ufg_fract > 0)
        self.tc0_grain = np.full(ns, tau_c0)
        self.is_ufg = np.zeros(ns, bool)
        if ufg_fract > 0:
            k1 = tau_c0 if tau_ufg is None else tau_ufg
            k2 = tau_c0 if tau_cg is None else tau_cg
            if topology == 'core-shell':
                pick = np.where(self.level[self.sidx] == 1)[0]
            elif topology == 'units':
                k = int(round(ufg_fract * n_sub))
                pick = np.concatenate([j * n_sub + self.rng.permutation(n_sub)[:k]
                                       for j in range(n_sub)])
            else:
                n_ufg = int(round(ufg_fract * ns))
                pick = self.rng.permutation(ns)[:n_ufg]
            self.tc0_grain[:] = k2
            self.tc0_grain[pick] = k1
            self.is_ufg[pick] = True

        # --- per-constituent hardening -----------------------------------
        self.hardening = str(hardening).lower()
        if self.hardening not in ('linear', 'voce'):
            raise ValueError("hardening must be 'linear' or 'voce'")
        self.C1 = np.where(self.is_ufg,
                           C1 if C1_ufg is None else C1_ufg,
                           C1 if C1_cg is None else C1_cg)[:, None]
        self.C2 = np.where(self.is_ufg,
                           C2 if C2_ufg is None else C2_ufg,
                           C2 if C2_cg is None else C2_cg)[:, None]
        d_th = 1.0
        self.theta_h = np.where(self.is_ufg,
                                d_th if theta_ufg is None else theta_ufg,
                                d_th if theta_cg is None else theta_cg)[:, None]
        d_gs = 0.05
        self.gsat = np.where(self.is_ufg,
                             d_gs if gsat_ufg is None else gsat_ufg,
                             d_gs if gsat_cg is None else gsat_cg)[:, None]
        self._hard_par = dict(C1=C1, C2=C2, C1_cg=C1_cg, C2_cg=C2_cg,
                              C1_ufg=C1_ufg, C2_ufg=C2_ufg,
                              theta_cg=theta_cg, theta_ufg=theta_ufg,
                              gsat_cg=gsat_cg, gsat_ufg=gsat_ufg)

        self.tau_c = self.tc0_grain[:, None] * self.crss_ratio[None, :]
        self.gamma = np.zeros((ns, self.K))
        self.Phi = np.zeros((ns, 3))                  # accumulated elastic tilt
        self.eps_p = np.zeros((3, 3))                 # RVE plastic strain
        self.eps_p_eq = 0.0
        self.epq_grain = np.zeros(ns)                 # per-grain eq. plastic strain
        self.time = 0.0
        self._lvl_order = np.argsort(self.level)
        # complex cells, deepest first, and cells of each level (for step)
        self._complex = [i for i in self._lvl_order[::-1] if len(self.children[i])]
        self._by_level = [np.where(self.level == q)[0] for q in range(1, self.level.max() + 1)]

    # ------------------------------------------------------------------ core
    def step(self, dsig0, dt):
        """
        One CA time step under 'soft' loading: dsig0 = stress increment (3x3, MPa).
        Uses the time-integrated form of the self-consistent law (eq. 10):
            sigma_child = sigma_parent + M (Ep_parent - Ep_child)
        which is exact for the linear interaction law and numerically stable.
        """
        # ---- movement upwards: plastic strain of complex cells (eq. 8) ----
        for i in self._complex:
            self.Ep[i] = self.Ep[self.children[i]].mean(axis=0)

        # ---- movement downwards: distribute stresses (eq. 10, integrated) --
        self.sigma[0] = self.sigma[0] + dsig0
        fac = self.accommodation_factor() if self.plastic_accom else None
        for c in self._by_level:
            p = self.parent[c]
            L = self.M_cell[c] if fac is None else fac * self.M_cell[c]
            self.sigma[c] = self.sigma[p] + L * (self.Ep[p] - self.Ep[c])

        # ---- simple cells: crystallographic slip (vectorised) -------------
        S = self.sigma[self.sidx].copy()
        if self.rotations:
            # asymmetric moment stress, eq. (16): rho_ij = -(m/l) e_ijk Phi_k
            f = self.m_rot / self.l_unit
            rho = np.zeros_like(S)
            rho[:, 0, 1] -= f * self.Phi[:, 2]; rho[:, 1, 0] += f * self.Phi[:, 2]
            rho[:, 1, 2] -= f * self.Phi[:, 0]; rho[:, 2, 1] += f * self.Phi[:, 0]
            rho[:, 2, 0] -= f * self.Phi[:, 1]; rho[:, 0, 2] += f * self.Phi[:, 1]
            S = S + rho
        # stress in crystal frame, resolved shear stresses (eq. 7)
        Sc = np.einsum('nji,njk,nkl->nil', self.R, S, self.R)
        tau = np.einsum('kij,nij->nk', self.P_c, Sc)
        x = tau / self.tau_c
        gdot = self.gdot0 * np.sign(x) * np.abs(x) ** (1.0 / self.eta)
        gmax = 2.0 * self.gdot0                       # explicit-scheme stability cap
        gdot = np.clip(gdot, -gmax, gmax)

        # plastic stretching / spin in sample frame (eqs. 3-4)
        Dc = np.einsum('nk,kij->nij', gdot, self.P_c)
        Wc = np.einsum('nk,kij->nij', gdot, self.W_c)
        Dn = np.einsum('nij,njk,nlk->nil', self.R, Dc, self.R)
        Wn = np.einsum('nij,njk,nlk->nil', self.R, Wc, self.R)
        self.D[self.sidx] = Dn
        self.Wp[self.sidx] = Wn
        self.Ep[self.sidx] += Dn * dt
        self.epq_grain += np.sqrt(2.0 / 3.0 * np.einsum('nij,nij->n', Dn, Dn)) * dt

        # hardening (eq. 29)
        dg = np.abs(gdot) * dt
        self.gamma += dg
        tot = self.gamma.sum(axis=1, keepdims=True)
        self.tau_c = (self.tc0_grain[:, None] * self.crss_ratio[None, :] *
                      self._hard_factor(tot))

        # ---- movement upwards: averaging (eq. 8) ---------------------------
        for i in self._complex:
            ch = self.children[i]
            self.D[i] = self.D[ch].mean(axis=0)
            self.Wp[i] = self.Wp[ch].mean(axis=0)

        # ---- rotations & moment relaxation (eqs. 12-25) --------------------
        if self.rotations:
            Wp_par = self.Wp[self.parent[self.sidx]]
            dPhi = np.array([axial(w) for w in (Wn - Wp_par)]) * dt   # eq. 20
            self.Phi += dPhi
            trig = self.m_rot * np.abs(self.Phi) >= self.theta_c      # eq. 21
            if trig.any():
                rel = np.where(trig, self.Phi, 0.0)
                for n in np.where(trig.any(axis=1))[0]:
                    self.R[n] = rotvec_matrix(-rel[n]) @ self.R[n]    # eq. 25
                self.Phi[trig] = 0.0

        # ---- RVE plastic strain ---------------------------------------------
        dEp = 0.5 * (self.D[0] + self.D[0].T) * dt
        self.eps_p += dEp
        self.eps_p_eq += vm_eq_strain(dEp)            # accumulated, eq. (30)
        self.time += dt

    def accommodation_factor(self):
        """Secant plastic-accommodation factor of Berveiller and Zaoui (1978)
        for the current state: 1 / (1 + 1.5 mu eps / sigma), with eps and sigma
        the von Mises plastic strain and stress of the RVE.  It multiplies L in
        eq. (10) when plastic_accom=True; Kroener's elastic accommodation,
        used in the paper, corresponds to 1."""
        s = self.sigma[0] - np.eye(3) * np.trace(self.sigma[0]) / 3
        s = float(np.sqrt(1.5 * np.tensordot(s, s)))
        return 1.0 / (1.0 + 1.5 * self.mu * vm_eq_strain(self.Ep[0]) / s) if s > 1.0 else 1.0

    def step_hard(self, deps0, dt):
        """One step under 'hard' loading (eq. 26): deps0 = full strain increment."""
        E = self.mu * 2 * (1 + self.nu)               # Young's modulus
        lam = self.mu * 2 * self.nu / (1 - 2 * self.nu)
        el = deps0 - 0.5 * (self.D[0] + self.D[0].T) * dt
        dsig0 = 2 * self.mu * el + lam * np.trace(el) * np.eye(3)
        self.step(dsig0, dt)
        return dsig0

    # -------------------------------------------------------------- analyses
    def uniaxial_hard(self, eps_max=0.10, deps=2e-4, record=True):
        """
        Uniaxial extension along z (mixed control): eps_zz prescribed,
        lateral strain increments chosen so that sig_xx = sig_yy = 0.
        Returns (eps_zz[], sig_zz[]).
        """
        e, s = [], []
        n = int(eps_max / deps)
        dt = deps / self.gdot0        # time step consistent with slip-rate scale
        lam = 2 * self.mu * self.nu / (1 - 2 * self.nu)
        acc = 0.0
        dEp_prev = np.zeros((3, 3))
        for _ in range(n):
            # lateral increment driving sig_xx, sig_yy -> 0 (explicit, relaxed)
            sxx = 0.5 * (self.sigma[0][0, 0] + self.sigma[0][1, 1])
            dl = ((-sxx + 2 * self.mu * 0.5 * (dEp_prev[0, 0] + dEp_prev[1, 1])
                   + lam * np.trace(dEp_prev) - lam * deps) / (2 * self.mu + 2 * lam))
            de = np.diag([dl, dl, deps])
            self.step_hard(de, dt)
            dEp_prev = 0.5 * (self.D[0] + self.D[0].T) * dt
            acc += deps
            if record:
                e.append(acc); s.append(self.sigma[0][2, 2])
        return np.array(e), np.array(s)

    def load_path(self, direction, sig_target, dsig=2.0, dt=2e-4, sig_max=None):
        """
        Soft radial loading along `direction` (3x3 tensor, typically unit
        amplitude) until |sigma| reaches sig_target. `sig_max` is the
        user-controllable maximum possible |sigma| along the path (None = no
        cap). Negative sig_target unloads/reverses. Returns reached |sigma|
        increment along the path.
        """
        d = np.asarray(direction, float)
        sgn = 1.0 if sig_target >= 0 else -1.0
        target = abs(sig_target)
        if sig_max is not None:
            target = min(target, abs(sig_max))
        sig = 0.0
        while sig < target:
            self.step(d * dsig * sgn, dt)
            sig += dsig
        return sgn * sig

    def probe_yield_surface(self, n_dirs=36, tol=1e-3, dsig=2.0, dt=2e-4,
                            sig_max=1500.0, **kw):
        """
        Classical yield-surface trace in the (sig_xx, sig_yy) plane:
        radial soft loading until eps_p_eq > tol. Model is rebuilt with the
        same seed for every direction. Returns (n_dirs, 2) array.

        sig_max : user-controllable maximum possible |sigma| along each
                  radial loading path (probing stops there if the tolerance
                  is not reached earlier).
        callback: optional f(i_dir, n_dirs) called after each direction;
                  return False to terminate the calculation early (the
                  points probed so far are returned).
        """
        callback = kw.pop('callback', None)
        pts = []
        init = self._init_kwargs
        for i, th in enumerate(np.linspace(0, 2 * np.pi, n_dirs, endpoint=False)):
            m = CellularPolycrystal(**init)
            d = np.zeros((3, 3)); d[0, 0], d[1, 1] = np.cos(th), np.sin(th)
            sig = 0.0
            while m.eps_p_eq < tol and sig < sig_max:
                m.step(d * dsig, dt)
                sig += dsig
            pts.append([sig * np.cos(th), sig * np.sin(th)])
            if callback is not None and callback(i + 1, n_dirs) is False:
                break
        return np.array(pts)

    # ------------------------------------------------------ volume weights
    def grain_weights(self, mask=None):
        """Volume fractions of the grains (of a subset), normalised to 1."""
        w = self.weight[self.sidx]
        w = w if mask is None else w[np.asarray(mask, bool)]
        return w / w.sum()

    def class_mean(self, values, mask):
        """Volume-weighted mean of a per-grain quantity over a grain subset."""
        mask = np.asarray(mask, bool)
        v = np.asarray(values)[mask]
        w = self.weight[self.sidx][mask]
        if np.ptp(w) < 1e-15:                         # equal grains (depth=1)
            return v.mean(axis=0)
        return np.tensordot(w / w.sum(), v, axes=1)

    def separation_tensor(self):
        """D = <sigma>_UFG - <sigma>_CG (3x3, MPa), volume-weighted means.
        Its von Mises magnitude is the separation of the two stress clouds."""
        S = self.sigma[self.sidx]
        return self.class_mean(S, self.is_ufg) - self.class_mean(S, ~self.is_ufg)

    def yield_lines(self):
        """
        The 'thick yield surface': for every slip system of every simple cell,
        the pair of yield lines  A*sig_xx + B*sig_yy = +/- tau_c  in the
        (sig_xx, sig_yy) section. Returns list of (A, B, tau_c, weight).
        """
        out = []
        Ps = np.einsum('nij,kjl,nml->nkim', self.R, self.P_c, self.R)
        for n, i in enumerate(self.sidx):
            for k in range(self.K):
                A, B = Ps[n, k, 0, 0], Ps[n, k, 1, 1]
                if A * A + B * B > 1e-6:
                    out.append((A, B, self.tau_c[n, k], self.weight[i]))
        return out



    def _hard_factor(self, tot):
        """Hardening multiplier on tau_c0, per grain and slip system.

        'linear' : 1 + C1 gamma^a + C2 sum_(b!=a) gamma^b   (original law)
        'voce'   : 1 + Theta [1 - exp(-Gamma / Gamma_sat)]  (saturating)

        C1, C2, Theta and Gamma_sat are per-grain columns, so the coarse- and
        the ultrafine-grained constituents can harden differently.
        """
        if self.hardening == 'voce':
            return 1.0 + self.theta_h * (1.0 - np.exp(-tot / self.gsat))
        return 1.0 + self.C1 * self.gamma + self.C2 * (tot - self.gamma)

    def hardening_parameters(self):
        """The per-constituent hardening settings actually in force."""
        out = dict(law=self.hardening)
        u = self.is_ufg
        if self.hardening == 'voce':
            for nm, m in (('cg', ~u), ('ufg', u)):
                if m.any():
                    out[nm] = dict(theta=float(self.theta_h[m, 0][0]),
                                   gamma_sat=float(self.gsat[m, 0][0]))
        else:
            for nm, m in (('cg', ~u), ('ufg', u)):
                if m.any():
                    out[nm] = dict(C1=float(self.C1[m, 0][0]),
                                   C2=float(self.C2[m, 0][0]))
        return out

    def yield_lines_by_grain(self):
        """
        As yield_lines(), but tagged: list of
        (A, B, tau_c, weight, grain_index, is_ufg) for every slip system of
        every simple cell whose yield lines are visible in the
        (sig_xx, sig_yy) section.
        """
        out = []
        Ps = np.einsum('nij,kjl,nml->nkim', self.R, self.P_c, self.R)
        for n, i in enumerate(self.sidx):
            for k in range(self.K):
                A, B = Ps[n, k, 0, 0], Ps[n, k, 1, 1]
                if A * A + B * B > 1e-6:
                    out.append((A, B, self.tau_c[n, k], self.weight[i],
                                n, bool(self.is_ufg[n])))
        return out

    def tys_envelopes(self, mask=None, n_th=540, pct_outer=95.0):
        """
        Inner and outer envelopes of the *thick* yield surface of a grain
        subset, in the (sig_xx, sig_yy) section.

        mask      : boolean array over simple cells (None = all grains;
                    e.g. m.is_ufg or ~m.is_ufg for the two constituents).
        n_th      : angular resolution.
        pct_outer : percentile over grains used for the outer envelope.  The
                    95th rather than the maximum keeps one very hard
                    orientation from inflating the band.

        Returns ((xi, yi), (xo, yo)): inner envelope = locus at which the
        FIRST grain of the subset yields; outer envelope = locus at which the
        subset has yielded throughout.  The annulus between them is the thick
        yield surface.
        """
        rows = self.yield_lines_by_grain()
        if mask is not None:
            mask = np.asarray(mask, bool)
            rows = [r for r in rows if mask[r[4]]]
        if not rows:
            return (np.array([]), np.array([])), (np.array([]), np.array([]))
        A = np.array([r[0] for r in rows]); B = np.array([r[1] for r in rows])
        T = np.array([r[2] for r in rows]); G = np.array([r[4] for r in rows])
        th = np.linspace(0, 2 * np.pi, n_th)
        proj = np.abs(np.outer(np.cos(th), A) + np.outer(np.sin(th), B))
        r = np.where(proj > 1e-9, T[None, :] / np.maximum(proj, 1e-12), np.inf)
        per = np.stack([r[:, G == g].min(1) for g in np.unique(G)], 1)
        ri = per.min(1)
        wg = self.weight[self.sidx][np.unique(G)]
        if np.ptp(wg) < 1e-15:                        # equal grains
            ro = np.percentile(per, pct_outer, axis=1)
        else:                                         # percentile of the volume
            o = np.argsort(per, axis=1)
            cw = np.cumsum(wg[o], axis=1) / wg.sum()
            k = np.minimum((cw < pct_outer / 100.0 - 1e-12).sum(1), per.shape[1] - 1)
            ro = np.take_along_axis(per, o, 1)[np.arange(len(per)), k]
        c, s = np.cos(th), np.sin(th)
        return (ri * c, ri * s), (ro * c, ro * s)

    def isc_points(self):
        """'Cloud of internal stresses': (sig_xx, sig_yy, weight) of simple cells."""
        s = self.sigma[self.sidx]
        return np.column_stack([s[:, 0, 0], s[:, 1, 1], self.weight[self.sidx]])

    def yield_crossing(self, angle, mask=None):
        """
        Point where the (current, hardened) yield surface of the grain subset
        `mask` first crosses the radial loading direction `angle` (rad) in the
        (sig_xx, sig_yy) plane. Returns (x, y) in MPa or None.
        """
        Ps = np.einsum('nij,kjl,nml->nkim', self.R, self.P_c, self.R)
        A, B = Ps[:, :, 0, 0], Ps[:, :, 1, 1]
        proj = np.abs(A * np.cos(angle) + B * np.sin(angle))
        r = np.where(proj > 1e-6, self.tau_c / np.maximum(proj, 1e-12), np.inf)
        if mask is not None:
            r = r[mask]
        if r.size == 0 or not np.isfinite(r).any():
            return None
        rm = float(r.min())
        return (rm * np.cos(angle), rm * np.sin(angle))

    def cluster_stats(self, load_angle=None):
        """
        Numerical read-outs of the ISC, overall and per CG/UFG cluster:
        eps_p, diameter, centroids, centroid distance, nearest/furthest
        inter-cluster grain-pair distances, and (if load_angle given) the
        yield-surface crossing points of each cluster along that direction.
        """
        p = self.isc_points()[:, :2]
        u = self.is_ufg
        out = {'eps_p': float(self.eps_p_eq), 'isc_diam': self.isc_diameter(),
               'bimodal': bool(u.any())}

        def _diam(pts):
            if len(pts) < 2:
                return 0.0
            d = 0.0
            for i in range(len(pts)):
                dd = np.hypot(pts[i + 1:, 0] - pts[i, 0], pts[i + 1:, 1] - pts[i, 1])
                if len(dd):
                    d = max(d, dd.max())
            return float(d)

        if u.any() and (~u).any():
            for name, mask in (('cg', ~u), ('ufg', u)):
                pts = p[mask]
                out[name] = {'n': int(mask.sum()),
                             'volume_fraction': float(self.weight[self.sidx][mask].sum()),
                             'eps_p': float(self.class_mean(self.epq_grain, mask)),
                             'diam': _diam(pts),
                             'centroid': tuple(float(x) for x in self.class_mean(p, mask))}
            c1 = np.array(out['cg']['centroid']); c2 = np.array(out['ufg']['centroid'])
            out['centroid_dist'] = float(np.hypot(*(c1 - c2)))
            D = self.separation_tensor()
            Dd = D - np.eye(3) * np.trace(D) / 3
            out['separation_vm'] = float(np.sqrt(1.5 * np.tensordot(Dd, Dd)))
            dd = np.hypot(p[~u][:, None, 0] - p[u][None, :, 0],
                          p[~u][:, None, 1] - p[u][None, :, 1])
            out['pair_nearest'] = float(dd.min())
            out['pair_furthest'] = float(dd.max())
            if load_angle is not None:
                out['cross_cg'] = self.yield_crossing(load_angle, ~u)
                out['cross_ufg'] = self.yield_crossing(load_angle, u)
        elif load_angle is not None:
            out['cross_all'] = self.yield_crossing(load_angle)
        return out

    # ------------------------------------------------------- texture / poles
    def pole_figure_points(self, pole=(1, 1, 1), one_per_grain=False):
        """
        Discrete direct pole figure: stereographic (equal-angle) projection of
        the sample-frame directions of the crystal pole family `pole`.
        Returns (X, Y, grain_index). one_per_grain=True keeps, for each grain,
        only the equivalent pole closest to the projection axis (one point
        per grain).
        """
        fam = _pole_family(np.asarray(pole, float), hexagonal=(self.crystal == 'HCP'))
        X, Y, G = [], [], []
        for n in range(len(self.R)):
            dirs = (self.R[n] @ fam.T).T
            dirs[dirs[:, 2] < 0] *= -1              # upper hemisphere
            if one_per_grain:
                dirs = dirs[[np.argmax(dirs[:, 2])]]
            for v in dirs:
                X.append(v[0] / (1 + v[2])); Y.append(v[1] / (1 + v[2])); G.append(n)
        return np.array(X), np.array(Y), np.array(G)

    def ipf_points(self, axis=(0, 0, 1)):
        """
        Discrete inverse pole figure (one datapoint per grain): the sample
        axis `axis` expressed in crystal coordinates, reduced into the
        standard fundamental triangle (cubic: 001-101-111; hexagonal:
        0001 / <11-20> / <10-10> sector) and projected stereographically.
        Returns (X, Y).
        """
        a = _norm(axis)
        X, Y = [], []
        for R in self.R:
            v = R.T @ a
            if self.crystal == 'HCP':
                z = abs(v[2]); r = np.hypot(v[0], v[1])
                phi = np.degrees(np.arctan2(abs(v[1]), abs(v[0]))) % 60.0
                if phi > 30.0:
                    phi = 60.0 - phi
                rr = r / (1 + z); phi = np.radians(phi)
                X.append(rr * np.cos(phi)); Y.append(rr * np.sin(phi))
            else:
                u = np.sort(np.abs(v))               # u[0]<=u[1]<=u[2]
                x, y, z = u[1], u[0], u[2]           # z>=x>=y>=0 triangle
                X.append(x / (1 + z)); Y.append(y / (1 + z))
        return np.array(X), np.array(Y)

    # --------------------------------------------------------------- export
    def export_data(self, path, fmt='csv', load_angle=None):
        """
        Export the calculation state in a user-controllable format:
        fmt='csv' (grain table with commented stats header) or 'json'
        (full nested dictionary). Returns the path written.
        """
        import json
        st = self.cluster_stats(load_angle)
        p = self.isc_points()
        rows = []
        for k, n in enumerate(self.sidx):
            rows.append({'grain': k, 'class': 'UFG' if self.is_ufg[k] else 'CG',
                         'sig_xx_MPa': float(p[k, 0]), 'sig_yy_MPa': float(p[k, 1]),
                         'weight': float(p[k, 2]), 'eps_p': float(self.epq_grain[k]),
                         'tau_c0_MPa': float(self.tc0_grain[k])})
        if fmt == 'json':
            with open(path, 'w') as f:
                json.dump({'stats': st, 'grains': rows}, f, indent=1)
        else:
            with open(path, 'w') as f:
                f.write('# STYS export\n')
                for k, v in st.items():
                    f.write(f'# {k}: {v}\n')
                keys = list(rows[0].keys())
                f.write(','.join(keys) + '\n')
                for r in rows:
                    f.write(','.join(str(r[k]) for k in keys) + '\n')
        return path

    def isc_diameter(self):
        """Diameter of the ISC in the (sig_xx, sig_yy) section, MPa: a
        quantitative measure of the internal micro-stresses."""
        p = self.isc_points()[:, :2]
        if len(p) < 2:
            return 0.0
        d = 0.0
        for i in range(len(p)):
            dd = np.hypot(p[i + 1:, 0] - p[i, 0], p[i + 1:, 1] - p[i, 1])
            if len(dd):
                d = max(d, dd.max())
        return float(d)


def plot_tys_isc(m, ax, lim=None, title='', show_lines=True, show_legend=True,
                 line_color=PALETTE['slip'], fontsize=None, load_angle=None,
                 cluster_readouts=True):
    """
    Draw the thick yield surface (slip-plane line pairs) and the ISC of model
    `m` on matplotlib axes `ax` in the (sig_xx, sig_yy) section.

    lim         : +/- axis range in MPa; None = auto-rescale to include all
                  calculated data points (ISC, RVE point, line network scale).
    show_lines  : on/off visibility of the slip-plane pairs (TYS network).
    show_legend : on/off visibility of the legend.
    line_color  : user-controllable colour of the slip-plane pairs.
    fontsize    : user-controllable font size for labels/legend (None=rcParams).
    load_angle  : if given (rad), the CG/UFG yield-surface crossing points in
                  this loading direction are computed, marked and listed.
    cluster_readouts : include per-cluster eps_p/diameter/centroid/distance
                  read-outs in the legend (bimodal structures).
    Returns the axis limit used.
    """
    import matplotlib.colors as mcolors
    fs = fontsize if fontsize is not None else plt_rc('font.size', 9)
    lines = m.yield_lines()
    p = m.isc_points()
    s0 = m.sigma[0]
    if lim is None:
        d = np.array([tc / np.hypot(A, B) for A, B, tc, w in lines])
        lim = max(1.25 * np.abs(np.concatenate([p[:, :2].ravel(),
                  [s0[0, 0], s0[1, 1]]])).max() + 50, 2.6 * np.median(d))
    if show_lines:
        from matplotlib.collections import LineCollection
        segs, lws, cols = [], [], []
        base = mcolors.to_rgb(line_color)
        for A, B, tc, w in lines:
            n = np.hypot(A, B); A, B = A / n, B / n
            for sgn in (+1, -1):
                dd = sgn * tc / n
                if abs(B) > abs(A):
                    x0, x1 = -lim, lim
                    y0, y1 = (dd - A * x0) / B, (dd - A * x1) / B
                else:
                    y0, y1 = -lim, lim
                    x0, x1 = (dd - B * y0) / A, (dd - B * y1) / A
                segs.append([(x0, y0), (x1, y1)])
                lws.append(max(30 * w, .2))
                cols.append(base + (min(9 * w, .30),))
        ax.add_collection(LineCollection(segs, linewidths=lws, colors=cols, zorder=1))
    ufg = getattr(m, 'is_ufg', np.zeros(len(p), bool))
    ax.plot(p[~ufg, 0], p[~ufg, 1], 'o', ms=3.5, c=PALETTE['cg'], zorder=5,
            label='ISC (CG grains)' if ufg.any() else 'ISC (grains)')
    if ufg.any():
        ax.plot(p[ufg, 0], p[ufg, 1], '^', ms=4.5, c=PALETTE['ufg'], zorder=6,
                label='ISC (UFG grains)')
    ax.plot(s0[0, 0], s0[1, 1], 's', ms=8, c=PALETTE['macro'], zorder=7, label='macroscopic stress')
    # ---- read-outs in the legend area (symbols keep the diagram colours) ---
    st = m.cluster_stats(load_angle)
    ax.plot([], [], ' ', label=rf'$\varepsilon_p$ = {st["eps_p"]:.4f}   '
            f'ISC ⌀ = {st["isc_diam"]:.0f} MPa')
    if st['bimodal'] and cluster_readouts:
        for nm, key in (('CG', 'cg'), ('UFG', 'ufg')):
            c = st[key]
            ax.plot([], [], ' ', label=rf'{nm}: $\varepsilon_p$={c["eps_p"]:.4f} '
                    f'⌀={c["diam"]:.0f} c=({c["centroid"][0]:.0f},{c["centroid"][1]:.0f})')
        ax.plot([], [], ' ', label=f'Δcentroids={st["centroid_dist"]:.0f} '
                f'near={st["pair_nearest"]:.0f} far={st["pair_furthest"]:.0f} MPa')
        for nm, key, col in (('CG', 'cross_cg', PALETTE['cg']), ('UFG', 'cross_ufg', PALETTE['ufg'])):
            if st.get(key):
                x, y = st[key]
                ax.plot(x, y, 'x', ms=9, mew=2, c=col, zorder=8,
                        label=f'{nm} yield crossing ({x:.0f},{y:.0f})')
    elif st.get('cross_all'):
        x, y = st['cross_all']
        ax.plot(x, y, 'x', ms=9, mew=2, c=PALETTE['cg'], zorder=8,
                label=f'yield crossing ({x:.0f},{y:.0f})')
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect('equal')
    ax.axhline(0, c='gray', lw=.5); ax.axvline(0, c='gray', lw=.5)
    ax.set_title(title, fontsize=fs)
    ax.set_xlabel(r'$\sigma_{xx}$, MPa', fontsize=fs)
    ax.set_ylabel(r'$\sigma_{yy}$, MPa', fontsize=fs)
    ax.tick_params(labelsize=fs * 0.9)
    if show_legend:
        ax.legend(loc='upper right', fontsize=fs * 0.85)
    return lim


plot_tls_isc = plot_tys_isc                       # name used up to version 1.0.0


def plt_rc(key, default):
    try:
        import matplotlib
        return matplotlib.rcParams.get(key, default)
    except Exception:
        return default


def plot_pole_figure(m, ax, pole=(1, 1, 1), one_per_grain=True, fontsize=None):
    """
    Discrete direct pole figure (stereographic projection, one datapoint per
    grain if one_per_grain). CG blue circles, UFG orange triangles.
    """
    fs = fontsize if fontsize is not None else plt_rc('font.size', 9)
    th = np.linspace(0, 2 * np.pi, 200)
    ax.plot(np.cos(th), np.sin(th), c='gray', lw=1)
    ax.plot([-1, 1], [0, 0], c='gray', lw=.4); ax.plot([0, 0], [-1, 1], c='gray', lw=.4)
    X, Y, G = m.pole_figure_points(pole, one_per_grain)
    u = m.is_ufg[G]
    ax.plot(X[~u], Y[~u], 'o', ms=4, c=PALETTE['cg'], label='CG' if u.any() else 'grains')
    if u.any():
        ax.plot(X[u], Y[u], '^', ms=5, c=PALETTE['ufg'], label='UFG')
        ax.legend(fontsize=fs * 0.85, loc='lower right')
    lab = '{' + ''.join(str(int(x)) for x in pole) + '}' if m.crystal != 'HCP' else str(pole)
    ax.set_title(f'{lab} pole figure ({m.crystal}), discrete', fontsize=fs)
    ax.text(1.04, 0, 'RD (x)', fontsize=fs * 0.85, va='center')
    ax.text(0, 1.05, 'TD (y)', fontsize=fs * 0.85, ha='center')
    ax.set_xlim(-1.15, 1.15); ax.set_ylim(-1.15, 1.15)
    ax.set_aspect('equal'); ax.axis('off')


def plot_ipf(m, ax, axis=(0, 0, 1), fontsize=None):
    """
    Discrete inverse pole figure (one datapoint per grain) of a sample axis
    in the standard fundamental triangle/sector.
    """
    fs = fontsize if fontsize is not None else plt_rc('font.size', 9)
    if m.crystal == 'HCP':
        phi = np.radians(np.linspace(0, 30, 60))
        ax.plot(np.cos(phi), np.sin(phi), c='gray', lw=1)
        ax.plot([0, 1], [0, 0], c='gray', lw=1)
        ax.plot([0, np.cos(np.radians(30))], [0, np.sin(np.radians(30))], c='gray', lw=1)
        for t, (x, y) in [('0001', (-0.02, -0.05)), (r'$\langle11\bar20\rangle$', (1.0, -0.06)),
                          (r'$\langle10\bar10\rangle$', (0.88, 0.52))]:
            ax.text(x, y, t, fontsize=fs * 0.9)
    else:
        t = np.linspace(0, 1, 60)
        # 001 -> 101 (y=0), 101 -> 111 (arc), 111 -> 001 (x=y)
        v = np.array([np.ones_like(t), t, np.ones_like(t)]).T
        v = v / np.linalg.norm(v, axis=1)[:, None]
        ax.plot([0, np.sqrt(2) - 1], [0, 0], c='gray', lw=1)
        ax.plot(v[:, 0] / (1 + v[:, 2]), v[:, 1] / (1 + v[:, 2]), c='gray', lw=1)
        w = np.array([t, t, np.ones_like(t)]).T
        w = w / np.linalg.norm(w, axis=1)[:, None]
        ax.plot(w[:, 0] / (1 + w[:, 2]), w[:, 1] / (1 + w[:, 2]), c='gray', lw=1)
        for txt, (x, y) in [('001', (-0.03, -0.045)), ('101', (0.40, -0.045)),
                            ('111', (0.36, 0.38))]:
            ax.text(x, y, txt, fontsize=fs * 0.9)
    X, Y = m.ipf_points(axis)
    u = m.is_ufg
    ax.plot(X[~u], Y[~u], 'o', ms=4, c=PALETTE['cg'], label='CG' if u.any() else 'grains')
    if u.any():
        ax.plot(X[u], Y[u], '^', ms=5, c=PALETTE['ufg'], label='UFG')
        ax.legend(fontsize=fs * 0.85, loc='upper left')
    ax.set_title(f'IPF of axis {tuple(axis)} ({m.crystal}), one point per grain',
                 fontsize=fs)
    ax.set_aspect('equal'); ax.axis('off')



# ----------------------------------------------------------------------------
# Styled plotting of the coupled system of thick yield surfaces
# ----------------------------------------------------------------------------
#
# Everything the figures need is controlled through one nested dictionary.
# Call default_style() to get a fresh copy, edit what you want, pass it to
# plot_cs_tys().  Any key you leave out keeps its default, so
#
#     st = default_style()
#     st['cg']['isc']['marker'] = 'D'          # CG grains as diamonds
#     st['ufg']['tys']['fill']['show'] = False # no shading under the UFG band
#     plot_cs_tys(m, ax, style=st)
#
# is enough.  Per-grain overrides go through the `grain_styles` argument.

def default_style():
    """A fresh, fully-populated style dictionary; edit and pass to plot_cs_tys."""
    def _class(color, fill, marker, label):
        return {
            'label': label,
            'tys': {                       # the thick yield surface of the class
                'show': True,
                'pct_outer': 95.0,         # percentile defining the outer envelope
                'n_th': 540,               # angular resolution of the envelopes
                'inner': {'show': True, 'color': color, 'lw': 0.9, 'ls': '-',
                          'alpha': 1.0, 'zorder': 2},
                'outer': {'show': True, 'color': color, 'lw': 0.9, 'ls': (0, (4, 2)),
                          'alpha': 1.0, 'zorder': 2},
                'fill': {'show': True, 'color': fill, 'alpha': 0.55, 'zorder': 1},
            },
            'isc': {                       # the internal stress cloud of the class
                'show': True, 'marker': marker, 'size': 2.2, 'color': color,
                'edgecolor': 'none', 'edgewidth': 0.0, 'alpha': 0.85, 'zorder': 4,
            },
            'centroid': {                  # centroid of the cloud
                'show': True, 'marker': marker, 'size': 6.0, 'color': color,
                'facecolor': 'w', 'lw': 1.2, 'zorder': 8,
            },
        }

    return {
        'cg': _class(PALETTE['cg'], PALETTE['cg_band'], MARKERS['cg'], 'CG grains'),
        'ufg': _class(PALETTE['ufg'], PALETTE['ufg_band'], MARKERS['ufg'], 'UFG grains'),
        'mean': {'show': True, 'marker': 's', 'size': 4.6, 'color': PALETTE['macro'],
                 'edgecolor': 'w', 'edgewidth': 0.6, 'zorder': 7,
                 'label': 'macroscopic stress'},
        'arrow': {'show': True, 'color': PALETTE['dsigma'], 'lw': 1.1, 'style': '->',
                  'zorder': 5},
        'slip_lines': {'show': False, 'color': PALETTE['slip'], 'lw': 0.4,
                       'alpha': 0.05, 'zorder': 0,
                       'which': 'all'},     # 'all' | 'cg' | 'ufg'
        'axes': {'lim': None, 'equal': True, 'grid': True,
                 'grid_color': '0.85', 'grid_lw': 0.5,
                 'xlabel': r'$\sigma_{xx}$, MPa',
                 'ylabel': r'$\sigma_{yy}$, MPa'},
        'annotation': {'dsigma': True, 'fontsize': 6.4, 'color': PALETTE['dsigma'],
                       'xy': (0.03, 0.965)},
        'legend': {'show': True, 'loc': 'lower left', 'fontsize': 6.6,
                   'frameon': True, 'framealpha': 0.92, 'ncol': 1},
        'title': {'text': None, 'loc': 'left', 'fontweight': 'bold',
                  'fontsize': 8.5},
    }


def _deep_merge(base, over):
    """Recursively merge `over` into a copy of `base`."""
    import copy as _copy
    out = _copy.deepcopy(base)
    if not over:
        return out
    for k, v in over.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = v
    return out


def plot_cs_tys(m, ax, style=None, grain_styles=None, lim=None, title=None,
                load_angle=None, return_handles=False):
    """
    Draw the coupled system of thick yield surfaces and the internal stress
    clouds of model `m` on axes `ax`, in the (sig_xx, sig_yy) section.

    This reproduces Fig. 2 and Fig. 4a,b of the manuscript.

    style        : dict, merged over default_style().  Partial dicts are fine.
                   Per class ('cg', 'ufg') it controls
                     ['tys']['show' | 'pct_outer' | 'n_th']
                     ['tys']['inner'|'outer']  -> show, color, lw, ls, alpha
                     ['tys']['fill']           -> show, color, alpha
                     ['isc']                   -> show, marker, size, color,
                                                  edgecolor, edgewidth, alpha
                     ['centroid']              -> show, marker, size, color,
                                                  facecolor, lw
                   plus 'mean', 'arrow', 'slip_lines', 'axes', 'annotation',
                   'legend' and 'title'.
    grain_styles : optional {grain_index: {'marker':..., 'color':...,
                   'size':..., 'edgecolor':..., 'alpha':...}} overriding the
                   class marker for individual grains.  Grains listed here are
                   drawn separately, on top of the class scatter.
    lim          : +/- axis range in MPa (overrides style['axes']['lim']);
                   None = autoscale to the data and the outer envelopes.
    title        : shorthand for style['title']['text'].
    load_angle   : if given (rad), the yield-surface crossing point of each
                   class along that direction is marked with an 'x'.

    Returns the axis limit used, or (lim, handles) if return_handles=True.
    """
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    st = _deep_merge(default_style(), style)
    if lim is None:
        lim = st['axes'].get('lim')
    if title is not None:
        st['title']['text'] = title

    p = m.isc_points()[:, :2]
    u = np.asarray(m.is_ufg, bool)
    classes = (('cg', ~u), ('ufg', u))
    handles, spans = [], []

    # ---- optional raw slip-line network -----------------------------------
    sl = st['slip_lines']
    if sl['show']:
        rows = m.yield_lines_by_grain()
        if sl.get('which') == 'cg':
            rows = [r for r in rows if not r[5]]
        elif sl.get('which') == 'ufg':
            rows = [r for r in rows if r[5]]
        span = lim if lim else 1.5 * np.abs(p).max()
        for A, B, tc, w, g, isu in rows:
            for s in (+1, -1):
                if abs(B) > 1e-9:
                    x = np.array([-span, span])
                    ax.plot(x, (s * tc - A * x) / B, color=sl['color'],
                            lw=sl['lw'], alpha=sl['alpha'], zorder=sl['zorder'])
                elif abs(A) > 1e-9:
                    ax.axvline(s * tc / A, color=sl['color'], lw=sl['lw'],
                               alpha=sl['alpha'], zorder=sl['zorder'])

    # ---- thick yield surfaces ---------------------------------------------
    for key, mask in classes:
        c = st[key]
        if not (mask.any() and c['tys']['show']):
            continue
        inner, outer = m.tys_envelopes(mask, n_th=c['tys']['n_th'],
                                       pct_outer=c['tys']['pct_outer'])
        if not len(inner[0]):
            continue
        spans.append(np.abs(np.concatenate(outer)).max())
        fl = c['tys']['fill']
        if fl['show']:
            xs = np.concatenate([outer[0], inner[0][::-1]])
            ys = np.concatenate([outer[1], inner[1][::-1]])
            ax.fill(xs, ys, facecolor=fl['color'], edgecolor='none',
                    alpha=fl['alpha'], zorder=fl['zorder'])
            handles.append(Patch(facecolor=fl['color'], edgecolor=c['tys']['inner']['color'],
                                 label='thick yield surface, ' + c['label'].split()[0]))
        for which, xy in (('inner', inner), ('outer', outer)):
            d = c['tys'][which]
            if d['show']:
                ax.plot(xy[0], xy[1], color=d['color'], lw=d['lw'], ls=d['ls'],
                        alpha=d['alpha'], zorder=d['zorder'])

    # ---- internal stress clouds -------------------------------------------
    gs = grain_styles or {}
    for key, mask in classes:
        c = st[key]['isc']
        if not (mask.any() and c['show']):
            continue
        idx = np.where(mask)[0]
        plain = np.array([i for i in idx if i not in gs], int)
        if len(plain):
            ax.plot(p[plain, 0], p[plain, 1], linestyle='none',
                    marker=c['marker'], ms=c['size'], mfc=c['color'],
                    mec=c['edgecolor'], mew=c['edgewidth'], alpha=c['alpha'],
                    zorder=c['zorder'])
            spans.append(np.abs(p[idx]).max())
        handles.append(Line2D([], [], linestyle='none', marker=c['marker'],
                              ms=max(c['size'], 3), mfc=c['color'],
                              mec=c['edgecolor'], label=st[key]['label']))
    for g, o in gs.items():
        if g >= len(p):
            continue
        ax.plot([p[g, 0]], [p[g, 1]], linestyle='none',
                marker=o.get('marker', 'o'), ms=o.get('size', 4.5),
                mfc=o.get('color', 'k'), mec=o.get('edgecolor', 'k'),
                mew=o.get('edgewidth', 0.6), alpha=o.get('alpha', 1.0),
                zorder=o.get('zorder', 8), label=o.get('label'))

    # ---- centroids, mean stress, separation arrow -------------------------
    cen = {}
    for key, mask in classes:
        c = st[key]['centroid']
        if not mask.any():
            continue
        cen[key] = tuple(float(x) for x in m.class_mean(p, mask))
        if c['show']:
            ax.plot([cen[key][0]], [cen[key][1]], linestyle='none',
                    marker=c['marker'], ms=c['size'], mfc=c['facecolor'],
                    mec=c['color'], mew=c['lw'], zorder=c['zorder'])
    mn = st['mean']
    if mn['show']:
        ax.plot([m.sigma[0][0, 0]], [m.sigma[0][1, 1]], linestyle='none',
                marker=mn['marker'], ms=mn['size'], mfc=mn['color'],
                mec=mn['edgecolor'], mew=mn['edgewidth'], zorder=mn['zorder'])
        handles.append(Line2D([], [], linestyle='none', marker=mn['marker'],
                              ms=max(mn['size'] - 1, 3), mfc=mn['color'],
                              mec=mn['edgecolor'], label=mn['label']))
    ar = st['arrow']
    if ar['show'] and 'cg' in cen and 'ufg' in cen:
        ax.annotate('', xy=cen['ufg'], xytext=cen['cg'], zorder=ar['zorder'],
                    arrowprops=dict(arrowstyle=ar['style'], lw=ar['lw'],
                                    color=ar['color']))
    if load_angle is not None:
        for key, mask in classes:
            if not mask.any():
                continue
            pt = m.yield_crossing(load_angle, mask)
            if pt:
                ax.plot([pt[0]], [pt[1]], 'x', ms=5,
                        color=st[key]['isc']['color'], mew=1.2, zorder=6)

    # ---- annotation, axes, legend, title ----------------------------------
    an = st['annotation']
    if an['dsigma'] and 'cg' in cen and 'ufg' in cen:
        d = float(np.hypot(cen['ufg'][0] - cen['cg'][0],
                           cen['ufg'][1] - cen['cg'][1]))
        ax.text(an['xy'][0], an['xy'][1], r'$\Delta\sigma$ = %.0f MPa' % d,
                transform=ax.transAxes, va='top', fontsize=an['fontsize'],
                color=an['color'])

    axs = st['axes']
    if lim is None:
        lim = 50 * np.ceil(1.02 * max(spans) / 50) if spans else 100.0
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    if axs['equal']:
        ax.set_aspect('equal')
    if axs['grid']:
        ax.axhline(0, color=axs['grid_color'], lw=axs['grid_lw'], zorder=0)
        ax.axvline(0, color=axs['grid_color'], lw=axs['grid_lw'], zorder=0)
    if axs['xlabel']:
        ax.set_xlabel(axs['xlabel'])
    if axs['ylabel']:
        ax.set_ylabel(axs['ylabel'])
    lg = st['legend']
    if lg['show'] and handles:
        ax.legend(handles=handles, loc=lg['loc'], fontsize=lg['fontsize'],
                  frameon=lg['frameon'], framealpha=lg['framealpha'],
                  ncol=lg['ncol'], borderpad=.3, handlelength=1.3,
                  labelspacing=.25)
    ti = st['title']
    if ti['text']:
        ax.set_title(ti['text'], loc=ti['loc'], fontweight=ti['fontweight'],
                     fontsize=ti['fontsize'])
    return (lim, handles) if return_handles else lim


def load_path_snapshot(m, direction, sigma_target, dsig=2.0, dt=2e-4):
    """
    Soft radial loading of `m` along `direction` (3x3) up to |sigma| =
    sigma_target, in steps of dsig.  Convenience wrapper used to produce the
    panels of Figs 2 and 4a,b.  Returns the loading angle in the
    (sig_xx, sig_yy) plane, for use as plot_cs_tys(..., load_angle=...).
    """
    d = np.asarray(direction, float)
    d = d / np.sqrt((d ** 2).sum())
    # current position along this radial path, so that repeated calls with
    # increasing targets continue the same loading rather than re-applying it
    sig = float(np.tensordot(m.sigma[0], d))
    while sig < sigma_target - 1e-9:
        step = min(dsig, sigma_target - sig)
        m.step(d * step, dt)
        sig += step
    return float(np.arctan2(d[1, 1], d[0, 0]))


def make_model(**kw):
    """Factory that also remembers constructor args (needed for yield probing)."""
    m = CellularPolycrystal(**kw)
    m._init_kwargs = kw
    return m


# monkey-patch default so probe works on directly-constructed models too
_orig_init = CellularPolycrystal.__init__
def _init(self, *a, **kw):
    _orig_init(self, *a, **kw)
    if not hasattr(self, "_init_kwargs"):
        self._init_kwargs = kw
CellularPolycrystal.__init__ = _init


if __name__ == "__main__":
    # quick self-test: Taylor factor of an untextured FCC polycrystal
    m = make_model(crystal="FCC", n_sub=27, seed=1)
    e, s = m.uniaxial_hard(eps_max=0.05, deps=2e-4)
    print("sigma/tau_c0 at 5%% strain: %.2f  (Taylor: 3.06)" % (s[-1] / 100.0))
