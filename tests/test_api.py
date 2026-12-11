"""Smoke tests of the public interface of thick_yield.py.

These do not check physics (test_thick_yield.py does).  They check that every
documented entry point runs and returns objects of the documented shape, so
that changes in numpy or matplotlib that break the interface are caught.
"""
import json

import numpy as np
import pytest

import thick_yield as ty

BIMODAL = dict(crystal="FCC", n_sub=27, seed=2, ufg_fract=0.4,
               tau_cg=43.4, tau_ufg=135.0, hardening="voce",
               theta_cg=2.65, gsat_cg=0.270, theta_ufg=0.1062, gsat_ufg=0.050)


@pytest.mark.parametrize("crystal,nsys", [("FCC", 12), ("BCC", 12), ("HCP", None)])
def test_crystal_catalogues(crystal, nsys):
    m = ty.make_model(crystal=crystal, n_sub=8, seed=0)
    if nsys is not None:
        assert m.K == nsys
    assert m.P_c.shape == (m.K, 3, 3)
    assert np.allclose(np.trace(m.P_c, axis1=1, axis2=2), 0.0, atol=1e-12)


def test_hardening_parameters_voce_and_linear():
    hp = ty.make_model(**BIMODAL).hardening_parameters()
    assert hp["law"] == "voce"
    assert hp["cg"] == {"theta": 2.65, "gamma_sat": 0.27}
    assert hp["ufg"]["theta"] == pytest.approx(0.1062)
    lin = ty.make_model(crystal="FCC", n_sub=27, seed=1, ufg_fract=0.4,
                        tau_ufg=135.0, C1_ufg=0.5).hardening_parameters()
    assert lin["law"] == "linear" and lin["ufg"]["C1"] == 0.5


def test_bad_hardening_law_rejected():
    with pytest.raises(ValueError):
        ty.make_model(crystal="FCC", n_sub=8, hardening="kinematic")


def test_two_level_hierarchy():
    m = ty.make_model(crystal="FCC", n_sub=8, depth=2, fractal_fraction=0.5, seed=4)
    assert m.n_cells > 9
    assert np.isclose(m.weight[m.sidx].sum(), 1.0)
    m.load_path(np.diag([1.0, 0, 0]), 200.0)
    assert np.isfinite(m.sigma).all()


@pytest.mark.parametrize("texture", ["random", "cube", "goss", "copper"])
def test_textures(texture):
    m = ty.make_model(crystal="FCC", n_sub=16, seed=3, texture=texture)
    R = m.R
    assert np.allclose(np.einsum("nij,nkj->nik", R, R), np.eye(3), atol=1e-10)


def test_uniaxial_and_readouts(tmp_path):
    m = ty.make_model(**BIMODAL)
    e, s = m.uniaxial_hard(eps_max=0.01, deps=2e-4)
    assert e.shape == s.shape == (50,)
    st = m.cluster_stats(load_angle=0.0)
    for key in ("eps_p", "isc_diam", "cg", "ufg", "centroid_dist", "cross_cg", "cross_ufg"):
        assert key in st
    (xi, yi), (xo, yo) = m.tys_envelopes(mask=m.is_ufg, n_th=90)
    assert xi.shape == xo.shape == (90,)
    assert np.all(np.hypot(xo, yo) >= np.hypot(xi, yi) - 1e-9)
    assert m.isc_points().shape == (27, 3)
    assert len(m.yield_lines()) > 0
    csv = m.export_data(tmp_path / "s.csv", fmt="csv", load_angle=0.0)
    assert open(csv).read().count("\n") > 27
    js = json.load(open(m.export_data(tmp_path / "s.json", fmt="json")))
    assert len(js["grains"]) == 27


def test_probe_yield_surface_shape():
    m = ty.make_model(crystal="FCC", n_sub=8, seed=1)
    pts = m.probe_yield_surface(n_dirs=8, tol=1e-3, dsig=4.0)
    assert pts.shape == (8, 2)
    assert np.all(np.hypot(pts[:, 0], pts[:, 1]) > 0)


def test_texture_projections():
    m = ty.make_model(crystal="FCC", n_sub=16, seed=5)
    X, Y, G = m.pole_figure_points((1, 1, 1), one_per_grain=True)
    assert len(X) == len(Y) == len(G) == 16
    assert np.all(X ** 2 + Y ** 2 <= 1 + 1e-9)
    X, Y = m.ipf_points((0, 0, 1))
    assert len(X) == 16


def test_plotting_functions():
    mpl = pytest.importorskip("matplotlib")
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    m = ty.make_model(**BIMODAL)
    ang = ty.load_path_snapshot(m, np.diag([1.0, 0, 0]), 250.0)
    fig, axes = plt.subplots(1, 4)
    assert ty.plot_cs_tys(m, axes[0], load_angle=ang) > 0
    assert ty.plot_tls_isc(m, axes[1], load_angle=ang) > 0
    ty.plot_pole_figure(m, axes[2])
    ty.plot_ipf(m, axes[3])
    plt.close(fig)
