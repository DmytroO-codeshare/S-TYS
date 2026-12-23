"""Shape, orientation and mutual arrangement of the internal stress clouds
for three loading paths (Supplementary Section S3, "Structure of the clouds").

The calibrated model is loaded radially to sigma_vM = 330 MPa in equi-biaxial
tension (EB), uniaxial tension (UT) and pure shear (PS), 10 realisations each.
For every constituent the grain stress deviators are written as 5-component
vectors in an orthonormal deviatoric basis scaled by sqrt(3/2), so that the
length of a vector equals the von Mises magnitude of the tensor.

Measures
  sep_vm         length of the separation vector D between the CG and UFG centroids
  rms            root-mean-square radius of a cloud, sqrt(trace of its covariance)
  eig            eigenvalues of the covariance divided by its trace (shape)
  dist           Frobenius distance between trace-normalised covariances of two
                 clouds; 0 for identical shape and orientation
  axis angles    angle between principal axes, or between a principal axis and D
  ip_ratio       axis ratio of a cloud projected on the (sig_xx, sig_yy) plane

    python cloud_structure_paths.py      # about 15 s; writes sims/cloud_structure_paths.json
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))   # works without installation too
import STYS as ty

PARAMS = dict(crystal="FCC", n_sub=216, ufg_fract=0.43, tau_cg=43.4, tau_ufg=135.0, hardening="voce",
              theta_cg=2.65, gsat_cg=0.270, theta_ufg=0.1062, gsat_ufg=0.050)
PATHS = {"EB": np.diag([1.0, 1, 0]), "UT": np.diag([1.0, 0, 0]), "PS": np.diag([1.0, -1, 0])}
SEEDS = (3, 11, 23, 5, 7, 13, 17, 19, 29, 31)
SIG_VM = 330.0

_B = [np.diag([1, -1, 0]) / np.sqrt(2), np.diag([1, 1, -2]) / np.sqrt(6)]
for (i, j) in ((0, 1), (1, 2), (0, 2)):
    E = np.zeros((3, 3)); E[i, j] = E[j, i] = 1 / np.sqrt(2); _B.append(E)
BASIS = np.array(_B) * np.sqrt(1.5)


def vec(S):
    """5-component deviatoric vectors; |vec| = von Mises magnitude."""
    D = S - np.eye(3) * (np.trace(S, axis1=-2, axis2=-1) / 3)[..., None, None]
    return np.einsum("kij,...ij->...k", BASIS, D)


def axis_angle(a, b):
    c = abs(np.dot(a, b)) / np.linalg.norm(a) / np.linalg.norm(b)
    return float(np.degrees(np.arccos(min(1.0, c))))


def mean_sd(a):
    a = np.asarray(a, float)
    return [float(a.mean()), float(a.std(ddof=1))]


def main():
    runs = {p: [] for p in PATHS}
    for seed in SEEDS:
        for name, d in PATHS.items():
            m = ty.make_model(seed=seed, **PARAMS)
            dd = d / np.linalg.norm(d)
            while np.linalg.norm(vec(m.sigma[0])) < SIG_VM:
                m.step(dd * 2.0, 2e-4)
            X, u = vec(m.sigma[m.sidx]), m.is_ufg
            S2 = m.sigma[m.sidx][:, [0, 1], [0, 1]]
            r = {"eps_p": float(m.eps_p_eq)}
            for cl, mask in (("CG", ~u), ("UFG", u)):
                C = np.cov(X[mask].T)
                w, V = np.linalg.eigh(C)
                wp, Vp = np.linalg.eigh(np.cov(S2[mask].T))
                r[cl] = dict(c=X[mask].mean(0), C=C / np.trace(C), rms=float(np.sqrt(w.sum())), e1=V[:, -1],
                             ip_ratio=float(np.sqrt(wp[-1] / wp[0])),
                             ip_angle=float(np.degrees(np.arctan2(Vp[1, -1], Vp[0, -1])) % 180))
            r["D"] = r["UFG"]["c"] - r["CG"]["c"]
            runs[name].append(r)

    out = {"settings": dict(sigma_vM=SIG_VM, seeds=list(SEEDS), params=PARAMS), "paths": {}, "between_paths": {}}
    for name, L in runs.items():
        s = {"sep_vm_MPa": mean_sd([np.linalg.norm(r["D"]) for r in L]),
             "eps_p": mean_sd([r["eps_p"] for r in L])}
        for cl in ("CG", "UFG"):
            Cm = np.mean([r[cl]["C"] for r in L], 0)
            w, V = np.linalg.eigh(Cm)
            s[cl] = {"rms_MPa": mean_sd([r[cl]["rms"] for r in L]),
                     "mean_shape_eigenvalues": [float(x) for x in w[::-1]],
                     "smallest_variance_fraction": float(w[0]),
                     "axis_to_D_deg": mean_sd([axis_angle(r[cl]["e1"], r["D"]) for r in L]),
                     "inplane_axis_ratio": mean_sd([r[cl]["ip_ratio"] for r in L]),
                     "inplane_major_axis_deg": mean_sd([r[cl]["ip_angle"] for r in L]),
                     "dist_within_path": mean_sd([np.linalg.norm(a["C"] - b["C"]) for a, b in
                                                  itertools.combinations([r[cl] for r in L], 2)])}
            s[cl]["_mean_axis"] = V[:, -1]
        out["paths"][name] = s
    for cl in ("CG", "UFG"):
        within = [np.linalg.norm(a[cl]["C"] - b[cl]["C"]) for p in PATHS
                  for a, b in itertools.combinations(runs[p], 2)]
        out["between_paths"][f"{cl}_dist_within_path_all"] = mean_sd(within)
        for a, b in (("EB", "UT"), ("UT", "PS"), ("EB", "PS")):
            pair = [np.linalg.norm(x[cl]["C"] - y[cl]["C"]) for x in runs[a] for y in runs[b]]
            ma = np.mean([r[cl]["C"] for r in runs[a]], 0); mb = np.mean([r[cl]["C"] for r in runs[b]], 0)
            out["between_paths"][f"{cl}_{a}-{b}"] = {
                "dist_pairwise": mean_sd(pair),
                "dist_mean_shapes": float(np.linalg.norm(ma - mb)),
                "ratio_to_within": float(np.mean(pair) / np.mean(within)),
                "mean_axis_angle_deg": axis_angle(out["paths"][a][cl]["_mean_axis"], out["paths"][b][cl]["_mean_axis"])}
    for name in PATHS:
        for cl in ("CG", "UFG"):
            out["paths"][name][cl].pop("_mean_axis")

    dest = HERE / "sims"; dest.mkdir(exist_ok=True)
    (dest / "cloud_structure_paths.json").write_text(json.dumps(out, indent=1))
    for name, s in out["paths"].items():
        print(f"{name}: |D| {s['sep_vm_MPa'][0]:.0f} MPa; rms CG {s['CG']['rms_MPa'][0]:.0f}, UFG {s['UFG']['rms_MPa'][0]:.0f} MPa; "
              f"smallest variance CG {100 * s['CG']['smallest_variance_fraction']:.0f} %, UFG {100 * s['UFG']['smallest_variance_fraction']:.0f} %; "
              f"in-plane ratio CG {s['CG']['inplane_axis_ratio'][0]:.1f}, UFG {s['UFG']['inplane_axis_ratio'][0]:.1f}")
    for k, v in out["between_paths"].items():
        print(k, {kk: (round(vv, 3) if isinstance(vv, float) else [round(x, 3) for x in vv]) for kk, vv in v.items()} if isinstance(v, dict) else [round(x, 3) for x in v])


if __name__ == "__main__":
    main()
