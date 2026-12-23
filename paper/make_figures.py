"""Data figures of the paper, drawn from the model and the stored results.

    python paper/make_figures.py [output folder]      # about 15 s; default paper/figures/

Writes, as vector PDF, 1000 dpi TIFF (LZW) and 600 dpi PNG:
  Figure_2  S-TYS and stress clouds in uniaxial tension (realisation seed 11)
  Figure_3  calibration against in situ diffraction (mean of seeds 3, 11, 23)
  Figure_4  loading-path dependence (a, b: seed 11; c: 20 realisations,
            reference_results/B_angle_sweep.json)
  Figure_S1 convexity (seed 11; reference_results/E_convexity.json)
  Graphical_abstract  1328 x 531 pixels times 3
Figure 1 is a schematic drawn by hand and is not made here.

One colour and one symbol per quantity in every figure (STYS.PALETTE):
CG blue circles, UFG orange triangles, macroscopic stress black squares,
cloud separation purple diamonds.
"""
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import AutoMinorLocator, MultipleLocator

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
import STYS as ty

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "figures"
OUT.mkdir(parents=True, exist_ok=True)
MM = 1 / 25.4
C, B = ty.PALETTE, {"cg": ty.PALETTE["cg_band"], "ufg": ty.PALETTE["ufg_band"]}
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic", "mathtext.bf": "sans:bold",
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.linewidth": 0.7, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7, "pdf.fonttype": 42, "legend.frameon": False,
    "axes.unicode_minus": True})
CAL = dict(crystal="FCC", n_sub=216, ufg_fract=0.43, tau_cg=43.4, tau_ufg=135.0, hardening="voce",
           theta_cg=2.65, gsat_cg=0.270, theta_ufg=0.1062, gsat_ufg=0.050)
UNI, EB, PS = np.diag([1.0, 0, 0]), np.diag([1.0, 1, 0]), np.diag([1.0, -1, 0])
EXP = json.load(open(HERE / "sl2023_clean.json"))["data"]
X = {k: np.array([r[k] for r in EXP]) for k in EXP[0]}
KROMAN = {"cg": "CG", "ufg": "UFG"}


def save_tiff(fig, name, dpi):
    """RGB TIFF without transparency, LZW compression."""
    import io
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    b = io.BytesIO(); fig.savefig(b, dpi=dpi, format="png", facecolor="w"); b.seek(0)
    Image.open(b).convert("RGB").save(OUT / f"{name}.tif", compression="tiff_lzw", dpi=(dpi, dpi))


def save(fig, name, tiff_dpi=1000):
    fig.savefig(OUT / f"{name}.pdf")
    fig.savefig(OUT / f"{name}.png", dpi=600)
    save_tiff(fig, name, tiff_dpi)
    plt.close(fig)
    print("written", OUT / name)


def vm(s):
    d = s - np.eye(3) * np.trace(s) / 3
    return float(np.sqrt(1.5 * np.tensordot(d, d)))


def load_vm(m, d, target):
    d = d / np.linalg.norm(d)
    while vm(m.sigma[0]) < target - 1e-9:
        m.step(d * 2.0, 2e-4)


def letter(ax, t, x=0.965, y=0.955, ha="right"):
    ax.text(x, y, f"({t})", transform=ax.transAxes, ha=ha, va="top", fontsize=9.5, fontweight="bold", zorder=20)


def stress_plane(ax, m, lim, dsigma=None, ms=1.0):
    """Thick yield surfaces, stress clouds, centroids and separation arrow."""
    ax.axhline(0, color="0.88", lw=0.5, zorder=0); ax.axvline(0, color="0.88", lw=0.5, zorder=0)
    p, u = m.isc_points()[:, :2], m.is_ufg
    for k, mask, z in (("ufg", u, 1), ("cg", ~u, 3)):
        (xi, yi), (xo, yo) = m.tys_envelopes(mask, n_th=1081)
        ax.fill(np.r_[xo, xi[::-1]], np.r_[yo, yi[::-1]], fc=B[k], ec="none", alpha=0.75, zorder=z)
        ax.plot(xi, yi, color=C[k], lw=1.0, zorder=z + 1)
        ax.plot(xo, yo, color=C[k], lw=0.8, ls=(0, (3.5, 1.8)), zorder=z + 1)
    ax.plot(*p[u].T, "^", ms=2.3 * ms, mfc=C["ufg"], mec="none", zorder=6)
    ax.plot(*p[~u].T, "o", ms=2.1 * ms, mfc=C["cg"], mec="none", zorder=7)
    a, b = p[~u].mean(0), p[u].mean(0)
    n = np.hypot(*(b - a))
    if n > 40:                                       # arrow from the CG to the UFG centroid
        ax.annotate("", xy=b, xytext=a, zorder=10, arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.32",
                    color=C["dsigma"], lw=1.3, shrinkA=2.0 * ms, shrinkB=2.2 * ms))
    ax.plot(m.sigma[0][0, 0], m.sigma[0][1, 1], "s", ms=4.0 * ms, mfc=C["macro"], mec="w", mew=0.5, zorder=10.5)
    ax.plot(*b, "^", ms=5.6 * ms, mfc="w", mec=C["ufg"], mew=1.2, zorder=11)
    ax.plot(*a, "o", ms=5.0 * ms, mfc="w", mec=C["cg"], mew=1.2, zorder=11)
    if dsigma:
        ax.text(0.04, 0.955, rf"$\Delta\sigma$ = {n:.0f} MPa", transform=ax.transAxes, va="top", color=C["dsigma"], fontsize=8)
    ax.set(xlim=(-lim, lim), ylim=(-lim, lim), aspect="equal")
    for a_ in (ax.xaxis, ax.yaxis):
        a_.set_major_locator(MultipleLocator(200 if lim < 580 else 400)); a_.set_minor_locator(MultipleLocator(100 if lim < 580 else 200))
    ax.tick_params(which="minor", length=1.8, width=0.5)
    return n


def plane_legend(fig, y, ncol=4, **kw):
    h = [Line2D([], [], ls="", marker="o", ms=3.4, mfc=C["cg"], mec="none", label="CG grain"),
         Line2D([], [], ls="", marker="^", ms=3.8, mfc=C["ufg"], mec="none", label="UFG grain"),
         Line2D([], [], ls="", marker="s", ms=4, mfc=C["macro"], mec="none", label="macroscopic stress"),
         Line2D([], [], ls="", marker="o", ms=4.6, mfc="w", mec="0.25", mew=1.1, label="cloud centroid"),
         Patch(fc=B["cg"], label="TYS, CG"), Patch(fc=B["ufg"], label="TYS, UFG"),
         Line2D([], [], color="0.25", lw=1.0, label="inner boundary"),
         Line2D([], [], color="0.25", lw=0.8, ls=(0, (3.5, 1.8)), label="outer boundary (95 %)")]
    fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.53, y), ncol=ncol, handlelength=1.7, columnspacing=1.5,
               handletextpad=0.5, labelspacing=0.35, **kw)


def figure_2():
    fig, axes = plt.subplots(2, 2, figsize=(140 * MM, 150 * MM), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.105, right=0.985, top=0.988, bottom=0.148, hspace=0.035, wspace=0.035)
    m = ty.make_model(seed=11, **CAL)
    for ax, t, l in zip(axes.flat, (100, 170, 240, 330), "abcd"):
        load_vm(m, UNI, t)
        n = stress_plane(ax, m, 560, dsigma=True)
        letter(ax, l)
        ax.text(0.04, 0.885, rf"$\sigma_\mathrm{{vM}}$ = {t} MPa", transform=ax.transAxes, va="top", fontsize=8)
        print(f"Fig. 2{l}: in-plane separation {n:.0f} MPa")
    for ax in axes[1]: ax.set_xlabel(r"$\sigma_{xx}$ (MPa)")
    for ax in axes[:, 0]: ax.set_ylabel(r"$\sigma_{yy}$ (MPa)", labelpad=1)
    plane_legend(fig, 0.0)
    save(fig, "Figure_2")


def tension(seed, deps=1e-4):
    m = ty.make_model(seed=seed, **CAL)
    u, dt, lam = m.is_ufg, deps / m.gdot0, 2 * m.mu * m.nu / (1 - 2 * m.nu)
    dEp, r = np.zeros((3, 3)), []
    for k in range(450):
        sxx = 0.5 * (m.sigma[0][0, 0] + m.sigma[0][1, 1])
        dl = (-sxx + m.mu * (dEp[0, 0] + dEp[1, 1]) + lam * np.trace(dEp) - lam * deps) / (2 * m.mu + 2 * lam)
        m.step_hard(np.diag([dl, dl, deps]), dt)
        dEp = 0.5 * (m.D[0] + m.D[0].T) * dt
        z = m.sigma[m.sidx][:, 2, 2]
        r.append([(k + 1) * deps, m.sigma[0][2, 2], z[~u].mean(), z[u].mean(),
                  *np.percentile(z[~u], (10, 90)), *np.percentile(z[u], (10, 90))])
    return np.array(r)


def smooth(y, passes=2):
    """Binomial filter (1/4, 1/2, 1/4): removes the alternation of successive
    strain increments of the explicit scheme and leaves the curve otherwise as it is."""
    for _ in range(passes):
        y = np.r_[y[0], 0.25 * y[:-2] + 0.5 * y[1:-1] + 0.25 * y[2:], 0.5 * (y[-2] + y[-1])]
    return y


def figure_3():
    r = np.mean([tension(s) for s in (3, 11, 23)], 0)
    e = 100 * r[:, 0]
    q = np.column_stack([smooth(r[:, j]) for j in range(1, 8)])       # removes the step-to-step alternation
    macro, cg, ufg, c10, c90, u10, u90 = q.T
    ex = 100 * X["strain"]
    bound = [[float(v) if v else np.nan for v in row] for row in csv.reader(open(HERE / "sl2023_epsrms_bound.csv")) if row and row[0][0].isdigit()]
    bound = np.array(bound)
    fig, (a, b, c) = plt.subplots(3, 1, figsize=(90 * MM, 176 * MM))
    fig.subplots_adjust(left=0.155, right=0.975, top=0.992, bottom=0.055, hspace=0.24)
    kw = dict(mfc="w", mew=0.9, ls="", zorder=6)
    # (a) stress partitioning
    a.axvspan(1, 4, color="0.92", lw=0, zorder=0)
    a.fill_between(e, u10, u90, color=B["ufg"], alpha=0.9, lw=0, zorder=1); a.fill_between(e, c10, c90, color=B["cg"], alpha=0.9, lw=0, zorder=1)
    for y, k in ((ufg, "ufg"), (macro, "macro"), (cg, "cg")): a.plot(e, y, color=C[k], lw=1.4, zorder=4)
    a.plot(ex, X["fg"], "^", ms=4.6, mec=C["ufg"], **kw); a.plot(ex, X["macro"], "s", ms=3.9, mec=C["macro"], **kw); a.plot(ex, X["cg"], "o", ms=4.2, mec=C["cg"], **kw)
    a.text(2.5, 22, "calibration range", ha="center", fontsize=7.5, color="0.35")
    a.set(ylabel="True stress (MPa)", ylim=(0, 560), xlabel="Macroscopic true strain (%)")
    a.yaxis.set_major_locator(MultipleLocator(100))
    h = [Line2D([], [], color=C[k], lw=1.4, marker=mk, ms=4.2, mfc="w", mec=C[k], mew=0.9, label=l) for k, mk, l in
         (("macro", "s", "macroscopic"), ("cg", "o", "CG"), ("ufg", "^", "UFG"))]
    a.legend(handles=h, loc="upper left", ncol=3, bbox_to_anchor=(0.0, 0.995), columnspacing=1.0, handlelength=2.0, handletextpad=0.5, borderaxespad=0.3)
    # (b) cloud width between its bounds
    for lo, hi, k, col in ((c10, c90, "cg", 1), (u10, u90, "ufg", 2)):
        b.plot(e, np.maximum(hi - lo, 1e-3), color=C[k], lw=1.4, zorder=4)
        b.plot(bound[:, 0], bound[:, col], color=C[k], lw=1.4, ls=(0, (1.0, 1.1)) if k == "cg" else (0, (3, 1.2)), zorder=4)
    b.plot(ex, X["cg_hi"] - X["cg_lo"], "o", ms=4.2, mec=C["cg"], **kw); b.plot(ex, X["fg_hi"] - X["fg_lo"], "^", ms=4.6, mec=C["ufg"], **kw)
    b.set_yscale("log"); b.set(ylim=(2, 1000), ylabel="ISC width (MPa)", xlabel="Macroscopic true strain (%)")
    b.set_yticks([10, 100, 1000], ["10", "100", "1000"])
    b.text(2.3, 560, r"upper bound, $E\,\varepsilon_\mathrm{rms}^*$", ha="center", fontsize=7.5, color="0.25")
    b.text(2.45, 135, "model", ha="center", fontsize=7.5, color="0.25"); b.text(2.45, 4.6, r"lower bound, measured $\langle hkl\rangle$ band", ha="center", fontsize=7.5, color="0.25")
    # (c) separation of the cloud centroids along the loading axis
    raw = r[:, 3] - r[:, 2]
    s_, d_ = smooth(r[:, 1]), smooth(raw)
    c.plot(s_, d_, color=C["dsigma"], lw=1.4, label="model")
    c.plot(X["macro"], X["fg"] - X["cg"], "D", ms=3.9, mec=C["dsigma"], label="experiment", **kw)
    c.set(xlim=(100, 360), ylim=(0, 210), xlabel="Macroscopic true stress (MPa)", ylabel=r"$\Delta\sigma=\sigma^\mathrm{UFG}-\sigma^\mathrm{CG}$ (MPa)")
    c.legend(loc="lower right", handlelength=2.0)
    for ax, l in ((a, "a"), (b, "b"), (c, "c")):
        letter(ax, l, x=0.975, y=0.96)
        ax.xaxis.set_minor_locator(AutoMinorLocator(2)); ax.tick_params(which="minor", length=1.8, width=0.5)
    for ax in (a, b): ax.set_xlim(0, 4.5); ax.xaxis.set_major_locator(MultipleLocator(1))
    i = int(np.argmax(d_)); print(f"Fig. 3c: peak {d_[i]:.0f} MPa at {s_[i]:.0f} MPa")
    save(fig, "Figure_3")


def figure_4():
    fig = plt.figure(figsize=(190 * MM, 70 * MM))
    h = 0.755; w = h * 70 / 190
    axa = fig.add_axes([0.066, 0.225, w, h]); axb = fig.add_axes([0.066 + w + 0.008, 0.225, w, h], sharey=axa)
    axc = fig.add_axes([0.066 + 2 * w + 0.088, 0.225, 0.985 - (0.066 + 2 * w + 0.088), h])
    for ax, d, l in ((axa, EB, "a"), (axb, PS, "b")):
        m = ty.make_model(seed=11, **CAL); load_vm(m, d, 330.0)
        n = stress_plane(ax, m, 600, ms=0.92); letter(ax, l, x=0.04, ha="left"); ax.set_xlabel(r"$\sigma_{xx}$ (MPa)", labelpad=1.5)
        print(f"Fig. 4{l}: in-plane separation {n:.0f} MPa")
    axa.set_ylabel(r"$\sigma_{yy}$ (MPa)", labelpad=1); axb.tick_params(labelleft=False)
    q = json.load(open(HERE / "reference_results" / "B_angle_sweep.json")); x = np.array(q["phi"])
    for k, st, mk, lab, col, yt in (("vm", (0, (4, 1.6)), "o", "von Mises magnitude", "0.25", 214), ("inplane", "-", "D", "in-plane separation", C["dsigma"], 124)):
        y, ci = np.array(q[k]), np.array(q[k + "_ci"])
        axc.fill_between(x, y - ci, y + ci, color=col, alpha=0.18, lw=0)
        axc.plot(x, y, color=col, lw=1.3, ls=st, marker=mk, ms=3.6, mfc=col if k == "inplane" else "w", mec=col, mew=0.9)
        axc.text(-44 if k == "inplane" else 46, 160 if k == "inplane" else 205, lab, color=col, fontsize=8, ha="left" if k == "inplane" else "right")
    axc.axhline(2.903 * (135.0 - 43.4), color="0.45", lw=0.9, ls="-.")
    axc.text(44, 2.903 * 91.6 + 4, r"$M\,\Delta\tau_\mathrm{c}$", ha="right", color="0.35", fontsize=8)
    axc.set(xlim=(-48, 48), ylim=(0, 300), ylabel=r"$\Delta\sigma$ (MPa)")
    axc.set_xticks([-45, 0, 45], ["pure shear", "uniaxial\ntension", "equi-biaxial\ntension"]); axc.tick_params(axis="x", length=3)
    axc.get_xticklabels()[0].set_ha("left"); axc.get_xticklabels()[2].set_ha("right")
    axc.xaxis.set_minor_locator(MultipleLocator(7.5)); axc.tick_params(which="minor", length=1.8, width=0.5)
    axc.yaxis.set_major_locator(MultipleLocator(50)); letter(axc, "c", x=0.03, y=0.14, ha="left")
    fig.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.4, mfc=C["cg"], mec="none", label="CG grain"),
                        Line2D([], [], ls="", marker="^", ms=3.8, mfc=C["ufg"], mec="none", label="UFG grain"),
                        Line2D([], [], ls="", marker="s", ms=4, mfc=C["macro"], mec="none", label="macroscopic stress"),
                        Line2D([], [], ls="", marker="o", ms=4.6, mfc="w", mec="0.25", mew=1.1, label="cloud centroid")],
               loc="lower left", bbox_to_anchor=(0.045, -0.012), ncol=4, handletextpad=0.3, columnspacing=1.2, handlelength=1.2)
    save(fig, "Figure_4")


def figure_S1():
    from scipy.spatial import ConvexHull
    fig, (a, b) = plt.subplots(1, 2, figsize=(190 * MM, 96 * MM))
    fig.subplots_adjust(left=0.07, right=0.99, top=0.985, bottom=0.115, wspace=0.17)
    m = ty.make_model(seed=11, **CAL); load_vm(m, UNI, 330.0)
    for k, mask in (("ufg", m.is_ufg), ("cg", ~m.is_ufg)):
        (xi, yi), (xo, yo) = m.tys_envelopes(mask, n_th=1441)
        P = np.column_stack([xo, yo]); H = P[np.r_[ConvexHull(P).vertices, ConvexHull(P).vertices[0]]]
        a.plot(*H.T, color="0.6", lw=0.8); a.plot(xi, yi, color=C[k], lw=1.2); a.plot(xo, yo, color=C[k], lw=0.9, ls=(0, (3.5, 1.8)))
    a.legend(handles=[Line2D([], [], color=C["cg"], lw=1.2, label="CG"), Line2D([], [], color=C["ufg"], lw=1.2, label="UFG"),
                      Line2D([], [], color="0.25", lw=1.2, label="inner boundary"), Line2D([], [], color="0.25", lw=0.9, ls=(0, (3.5, 1.8)), label="outer boundary (95 %)"),
                      Line2D([], [], color="0.6", lw=0.8, label="convex hull of outer")], loc="lower right", fontsize=7, labelspacing=0.3, handlelength=2.2)
    a.set(xlim=(-600, 600), ylim=(-600, 600), aspect="equal", xlabel=r"$\sigma_{xx}$ (MPa)", ylabel=r"$\sigma_{yy}$ (MPa)")
    E = json.load(open(HERE / "reference_results" / "E_convexity.json"))["macro"]
    for o, col, lab in (("0.0001", "#9EBCDA", "0.01 %"), ("0.0005", "#6A86B8", "0.05 %"), ("0.002", "#1F2E5A", "0.2 %")):
        for st, ls in (("virgin", "-"), ("prestrained", (0, (3.5, 1.8)))):
            L = E[f"{st}_{o}"]; b.plot(L["x"] + L["x"][:1], L["y"] + L["y"][:1], color=col, lw=1.2, ls=ls)
    b.legend(handles=[Line2D([], [], color=q, lw=1.2, label="offset " + l) for q, l in (("#9EBCDA", "0.01 %"), ("#6A86B8", "0.05 %"), ("#1F2E5A", "0.2 %"))]
             + [Line2D([], [], color="0.25", lw=1.2, label="virgin"), Line2D([], [], color="0.25", lw=1.2, ls=(0, (3.5, 1.8)), label="after prestrain")],
             loc="lower right", fontsize=7, labelspacing=0.3, handlelength=2.2)
    b.set(xlim=(-420, 420), ylim=(-420, 420), aspect="equal", xlabel=r"$\bar\sigma_{xx}$ (MPa)", ylabel=r"$\bar\sigma_{yy}$ (MPa)")
    for ax, l in ((a, "a"), (b, "b")): letter(ax, l, x=0.03, ha="left"); ax.xaxis.set_major_locator(MultipleLocator(200)); ax.yaxis.set_major_locator(MultipleLocator(200))
    save(fig, "Figure_S1")


def graphical_abstract():
    """1328 x 531 pixels (width x height) times 3; readable at 13 x 5 cm."""
    fig = plt.figure(figsize=(130 * MM, 130 * 531 / 1328 * MM))
    m = ty.make_model(seed=11, **CAL); load_vm(m, UNI, 240.0)
    a = fig.add_axes([0.083, 0.255, 0.70 * 531 / 1328, 0.70]); stress_plane(a, m, 560, ms=0.8)
    a.set_xlabel(r"$\sigma_{xx}$ (MPa)", labelpad=0, fontsize=7.5); a.set_ylabel(r"$\sigma_{yy}$ (MPa)", labelpad=-2, fontsize=7.5); a.tick_params(labelsize=7)
    x0 = 0.405
    for y, k, t1, t2 in ((0.86, "cg", "coarse grains", "o"), (0.75, "ufg", "ultrafine grains", "^")):
        fig.add_artist(Line2D([x0], [y + 0.018], marker=t2, ms=5, mfc=C[k], mec="none", ls=""))
        fig.text(x0 + 0.018, y, t1, fontsize=8.5, color=C[k], fontweight="bold")
    fig.text(x0 - 0.007, 0.565, "each with its own thick\nyield surface and\nstress cloud", fontsize=7.5, va="center", linespacing=1.25)
    fig.text(x0 + 0.01, 0.31, r"$\Delta\sigma \approx M\,\Delta\tau_\mathrm{c}$", fontsize=11, color=C["dsigma"])
    fig.add_artist(Line2D([0.283, x0], [0.598, 0.365], color=C["dsigma"], lw=0.7, ls=(0, (2, 1.5))))
    r = np.mean([tension(s) for s in (3, 11, 23)], 0)
    c = fig.add_axes([0.70, 0.255, 0.288, 0.70])
    c.plot(smooth(r[:, 1]), smooth(r[:, 3] - r[:, 2]), color=C["dsigma"], lw=1.6)
    c.plot(X["macro"], X["fg"] - X["cg"], "D", ms=3.8, mfc="w", mec=C["dsigma"], mew=0.9)
    c.set(xlim=(150, 360), ylim=(0, 215)); c.set_xlabel("Macroscopic stress (MPa)", labelpad=0, fontsize=7.5); c.set_ylabel(r"$\Delta\sigma$ (MPa)", labelpad=1, fontsize=7.5)
    c.tick_params(labelsize=7); c.xaxis.set_major_locator(MultipleLocator(50))
    c.legend(handles=[Line2D([], [], color=C["dsigma"], lw=1.6, label="model"), Line2D([], [], ls="", marker="D", ms=3.8, mfc="w", mec=C["dsigma"], label="synchrotron XRD")],
             loc="lower right", fontsize=7, handlelength=1.5, title="rms misfit 11 MPa", title_fontsize=7, alignment="left")
    fig.text(0.225, 0.035, "System of thick yield surfaces", ha="center", fontsize=8, fontweight="bold")
    fig.text(0.80, 0.035, "Calibrated on harmonic-structure Ni", ha="center", fontsize=8, fontweight="bold")
    dpi = 3 * 1328 / (130 * MM)
    fig.savefig(OUT / "Graphical_abstract.pdf"); fig.savefig(OUT / "Graphical_abstract.png", dpi=dpi)
    save_tiff(fig, "Graphical_abstract", dpi); plt.close(fig)
    print("written", OUT / "Graphical_abstract")


if __name__ == "__main__":
    figure_2(); figure_3(); figure_4(); figure_S1(); graphical_abstract()
