"""Checks that the web app (docs/app/STYS.html) computes what STYS.py computes.

The JavaScript model is extracted from the HTML page and run under Node.js
with the grain orientations and UFG labels of a Python model, so both codes
work on the same aggregate.  Skipped when Node.js is not installed.

Tolerances.  With linear hardening the two codes agree to round-off.  Under
Voce hardening, single-grain trajectories under stress control become
sensitive to round-off once the material flows (a relative change of 1e-14
in Python alone moves single grains by tens of MPa at 2 % plastic strain;
see docs/USER_GUIDE.md, Section 8), so there the test compares the
uniaxial curve, the plastic strain and the cloud statistics.
"""
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import STYS as ty

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "docs" / "app" / "STYS.html"
RUNNER = Path(__file__).resolve().parent / "web_model_runner.js"
NODE = shutil.which("node")
pytestmark = pytest.mark.skipif(NODE is None, reason="Node.js not installed")

CASES = {
    "linear_single_fcc": dict(par=dict(crystal="FCC", n_sub=64, seed=3, tau_c0=100.0),
                              target=300.0, nsteps=300),
    "linear_bimodal_bcc": dict(par=dict(crystal="BCC", n_sub=64, seed=5, ufg_fract=0.3,
                                        tau_cg=80.0, tau_ufg=250.0), target=300.0, nsteps=300),
    "voce_paper": dict(par=dict(crystal="FCC", n_sub=216, seed=11, ufg_fract=0.43,
                                tau_cg=43.4, tau_ufg=135.0, hardening="voce",
                                theta_cg=2.65, gsat_cg=0.27, theta_ufg=0.1062, gsat_ufg=0.05),
                       target=330.0, nsteps=450),
}


def _python(par, target, nsteps, deps=1e-4):
    m = ty.make_model(**par)
    R = [r.ravel().tolist() for r in m.R]
    isU = m.is_ufg.astype(int).tolist()
    dt, lam, dEp, T = deps / m.gdot0, 2 * m.mu * m.nu / (1 - 2 * m.nu), np.zeros((3, 3)), []
    for _ in range(nsteps):
        sxx = 0.5 * (m.sigma[0][0, 0] + m.sigma[0][1, 1])
        dl = (-sxx + m.mu * (dEp[0, 0] + dEp[1, 1]) + lam * np.trace(dEp) - lam * deps) / (2 * m.mu + 2 * lam)
        m.step_hard(np.diag([dl, dl, deps]), dt)
        dEp = 0.5 * (m.D[0] + m.D[0].T) * dt
        T.append(m.sigma[0][2, 2])
    m2 = ty.make_model(**par)
    ty.load_path_snapshot(m2, np.diag([1.0, 0, 0]), target)
    mask = m2.is_ufg if m2.is_ufg.any() else None
    (xi, yi), (xo, yo) = m2.tys_envelopes(mask=mask, n_th=360)
    return R, isU, dict(tension=np.array(T), isc=m2.isc_points()[:, :2], is_ufg=m2.is_ufg,
                        ri=np.hypot(xi, yi), ro=np.hypot(xo, yo), epq=m2.eps_p_eq)


def _opts(par):
    bim = par.get("ufg_fract", 0) > 0
    t0 = par.get("tau_c0", 100.0)
    return dict(crystal=par["crystal"], ngr=par["n_sub"], tc0=t0, bimod=bim,
                ufgf=par.get("ufg_fract", 0), k1=par.get("tau_ufg", t0), k2=par.get("tau_cg", t0),
                hlaw=par.get("hardening", "linear"), thCG=par.get("theta_cg"), gsCG=par.get("gsat_cg"),
                thUFG=par.get("theta_ufg"), gsUFG=par.get("gsat_ufg"))


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("web")
    py, inp = {}, {}
    for name, c in CASES.items():
        R, isU, ref = _python(c["par"], c["target"], c["nsteps"])
        py[name] = ref
        inp[name] = dict(R=R, isU=isU, opts=_opts(c["par"]), deps=1e-4, nsteps=c["nsteps"],
                         target=c["target"], cls=1 if any(isU) else None)
    (tmp / "in.json").write_text(json.dumps(inp))
    subprocess.run([NODE, str(RUNNER), str(APP), str(tmp / "in.json"), str(tmp / "out.json")],
                   check=True, timeout=600)
    js = json.loads((tmp / "out.json").read_text())
    return py, js


@pytest.mark.parametrize("name", ["linear_single_fcc", "linear_bimodal_bcc"])
def test_linear_hardening_identical(results, name):
    py, js = results
    p, j = py[name], js[name]
    assert np.max(abs(p["tension"] - np.array(j["tension"]))) < 1e-6
    assert np.max(abs(p["isc"] - np.array(j["isc"]))) < 1e-6
    assert np.max(abs(p["ri"] - np.array(j["ri"]))) < 1e-6
    assert np.max(abs(p["ro"] - np.array(j["ro"]))) < 1e-6
    assert p["epq"] == pytest.approx(j["epq"], rel=1e-9)


def test_voce_paper_parameters(results):
    py, js = results
    p, j = py["voce_paper"], js["voce_paper"]
    assert np.max(abs(p["tension"] - np.array(j["tension"]))) < 0.01          # MPa
    assert p["epq"] == pytest.approx(j["epq"], rel=1e-3)
    u = p["is_ufg"]
    sep = lambda X: np.hypot(*(X[u].mean(0) - X[~u].mean(0)))
    assert abs(sep(p["isc"]) - sep(np.array(j["isc"]))) < 3.0                  # MPa


def test_two_level_arrangements(tmp_path):
    """Volume fractions, and equivalence with one level, in the web model."""
    base = dict(crystal="FCC", ngr=12, seed=5, accom=1, mu=80, c1=3.0, c2=3.0, rot=False, tc0=100, bimod=True,
                ufgf=0.42, k1=135.0, k2=43.4, hlaw="linear", texture="random", texspread=0, fractal=True, ffrac=1.0)
    out = {}
    for topo in ("core-shell", "units"):
        for a2 in (None, 0.25):
            js = """const fs=require('fs'),vm=require('vm');const html=fs.readFileSync(process.argv[1],'utf8');
const c={Math,Float64Array,Uint8Array,Array,Object,isFinite,console};vm.createContext(c);
vm.runInContext(html.split('<script>')[1].split('/* ============================ UI state')[0]+';this.Model=Model;',c);
const m=new c.Model(JSON.parse(process.argv[2]));const d=new Float64Array(9);d[0]=2;for(let i=0;i<100;i++)m.step(d,2e-4);
const s=[0,0];m.sidx.forEach((i,n)=>{s[0]+=m.weight[i]*m.sig[i][0]});
let r=0;m.sidx.forEach(i=>{for(let a=0;a<9;a++)r=Math.max(r,Math.abs(m.sig[i][a]-m.sig[0][a]-m.M*(m.Ep0[a]-m.EpP[i][a])))});
const st=m.clusterStats(0);console.log(JSON.stringify({f:st.ufg.volume_fraction,mean:s[0],r,sep:st.separation_vm}));"""
            js = js.replace("for(let i=0;i<100;i++)m.step(d,2e-4);",
                            "for(let i=0;i<99;i++)m.step(d,2e-4);m.EpP=m.Ep.map(e=>Float64Array.from(e));m.step(d,2e-4);m.Ep0=m.Ep[0];")
            r = subprocess.run([NODE, "-e", js, str(APP), json.dumps(dict(base, topo=topo, accom2=a2))],
                               capture_output=True, text=True, check=True)
            out[topo, a2] = json.loads(r.stdout)
    for (topo, a2), o in out.items():
        assert o["f"] == pytest.approx(5 / 12)
        assert o["mean"] == pytest.approx(200.0, abs=1e-6)          # volume average = applied stress
        # with one modulus every grain obeys the one-level law, Eq. (G9)
        assert (o["r"] < 1e-6) if a2 is None else (o["r"] > 1.0)
