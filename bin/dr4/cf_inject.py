"""Semi-empirical injections for the CF rings (plan v2 step 6: docs/PLAN_2026-12-16_sif_cf_kinematics.md).

For the real stars of a target ring (positions, G, crowding, quoted covariances): cluster velocities drawn from the
adopted AGIS dispersions (sigma_R, sigma_T) with the CF-fitted mean_T; field stars (fraction and 2-D Gaussian from the
real CF fit). Errors are NOT drawn from the model: each star gets a real CF - HST residual vector of a calibration star
with similar G (+-0.25 mag) and crowding (same tercile), whitened with that star's model core covariance and divided
by K_HST of its band, then re-coloured with the target star's calibrated covariance times K_true (= the K fitted on the
real ring). This keeps the empirical wings, anisotropy and non-Gaussianity. The ring is refitted with
cf_rings.fit (K free). Gates (frozen): |mean bias| < 0.3 sigma_stat, >= 44/50 of the 68 % intervals... reported as
coverage of the +-1 sigma interval (expected 34/50) and of +-2 sigma (expected >= 46/50 -> gate 44/50).
Outputs: results/dr4/cf/injections.json, plots/cf_injections.png.
Usage: PYTHONPATH=src python bin/dr4/cf_inject.py [--n 50] [--procs 5]
"""

from __future__ import annotations

import argparse
import json
import sys
from multiprocessing import Pool

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.paths import project_root

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from cf_rings import MU_SYS, OUT, fit, prepare, ring_data  # noqa: E402

TRUTH = {"300-380": (0.517, 0.503), "380-460": (0.489, 0.421)}   # adopted DR4 AGIS rings (results/dr4/profile_dr4.ecsv)
G = {}


def _init():
    S, cal, model = prepare()
    C = dict(np.load(OUT / "calib_residuals.npz"))
    band_k = {b: v[0] for b, v in cal["K_HST"].items()}
    bk = np.select([C["r"] < 150, C["r"] < 225, C["r"] < 300], [band_k["0-150"], band_k["150-225"], band_k["225-300"]],
                   band_k["300-380"])
    sc = model.scale(C["g"], C["crowd"])
    z1, z2 = cf.whitened(C["da"], C["dd"], C["ea"], C["ed"], C["rho"], C["ha"], C["hd"], s=sc)
    C["z1"], C["z2"] = z1 / bk, z2 / bk
    terc = np.quantile(np.log10(C["crowd"] + 1e-3), [1 / 3, 2 / 3])
    C["ct"] = np.digitize(np.log10(C["crowd"] + 1e-3), terc)
    G.update(S=S, cal=cal, model=model, C=C, terc=terc)


def draw_errors(rng, g, crowd):
    C = G["C"]; ct = np.digitize(np.log10(crowd + 1e-3), G["terc"])
    z = np.empty((len(g), 2))
    for t in range(3):
        pool = np.flatnonzero(C["ct"] == t)
        order = pool[np.argsort(C["g"][pool])]; gs = C["g"][order]
        idx = np.flatnonzero(ct == t)
        lo = np.searchsorted(gs, g[idx] - 0.25); hi = np.searchsorted(gs, g[idx] + 0.25)
        pick = lo + (rng.random(len(idx)) * np.maximum(hi - lo, 1)).astype(int)
        pick = order[np.clip(pick, 0, len(order) - 1)]
        z[idx, 0], z[idx, 1] = C["z1"][pick], C["z2"][pick]
    return z


def one(args):
    ring, seed = args
    S, model = G["S"], G["model"]
    lo, hi = map(float, ring.split("-"))
    real = json.loads((OUT / "rings.json").read_text())["rings"][ring]["cal"]
    m = ~S["in_agis"].astype(bool) & (S["r"] >= lo) & (S["r"] < hi)
    rng = np.random.default_rng(seed)
    n = int(m.sum()); phi = S["phi"][m]; c, s = np.sin(phi), np.cos(phi)
    sr, st = TRUTH[ring]
    vr = sr * rng.standard_normal(n); vt = st * rng.standard_normal(n) + real["mean_t"]
    dz = rng.standard_normal(n) * np.sqrt(S["depth_var"][m])          # line-of-sight depth, along mu_sys
    mh = np.array(MU_SYS) / np.hypot(*MU_SYS)
    a = vr * c - vt * s + dz * mh[0]
    d = vr * s + vt * c + dz * mh[1]
    fld = rng.random(n) < real["f_field"]
    sfa, sfd, rf = np.exp(real["log_sfa"]), np.exp(real["log_sfd"]), np.tanh(real["t_rho"])
    cov = np.array([[sfa ** 2, rf * sfa * sfd], [rf * sfa * sfd, sfd ** 2]])
    fv = rng.multivariate_normal([real["fa"], real["fd"]], cov, fld.sum())
    a[fld] = fv[:, 0] - MU_SYS[0]; d[fld] = fv[:, 1] - MU_SYS[1]
    K = real["K"]
    z = draw_errors(rng, S["g"][m], S["crowd"][m])
    sk = S["s_cal"][m] * K
    ea, ed, rho = S["ea"][m] * sk, S["ed"][m] * sk, S["rho_ad"][m]
    a += ea * z[:, 0]
    d += ed * (rho * z[:, 0] + np.sqrt(1 - rho ** 2) * z[:, 1])
    rd = ring_data(S, m, S["s_cal"], pm=(a, d))
    o = fit(rd, model.fw, model.w, 0.0, False, starts=((sr, st), (0.9 * sr, 0.9 * st)))
    return ring, seed, o["sigma_r"], o["sigma_r_err"], o["sigma_t"], o["sigma_t_err"], o["K"], o["K_err"], K


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=50)
    ap.add_argument("--procs", type=int, default=5)
    a = ap.parse_args(argv)
    jobs = [(ring, 1000 + i) for ring in TRUTH for i in range(a.n)]
    with Pool(a.procs, initializer=_init) as pool:
        rows = pool.map(one, jobs, chunksize=1)
    res = {}
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for k, ring in enumerate(TRUTH):
        R = np.array([r[2:] for r in rows if r[0] == ring], float)
        sr, st = TRUTH[ring]
        out = {"truth": [sr, st, R[0, 6]], "n": len(R)}
        for j, (name, tv) in enumerate((("sigma_r", sr), ("sigma_t", st), ("K", R[0, 6]))):
            v, e = R[:, 2 * j], R[:, 2 * j + 1]
            pull = (v - tv) / e
            out[name] = {"mean_bias": float(np.mean(v - tv)), "bias_err": float(np.std(v) / np.sqrt(len(v))),
                         "scatter": float(np.std(v)), "median_err": float(np.median(e)),
                         "bias_over_stat": float(np.mean(v - tv) / np.median(e)), "pull_sd": float(np.std(pull)),
                         "cover1": int(np.sum(np.abs(pull) < 1)), "cover2": int(np.sum(np.abs(pull) < 2))}
            ax[j].hist(pull, bins=np.linspace(-4, 4, 17), histtype="step", label=ring)
        res[ring] = out
        print(ring, json.dumps(out, indent=None), flush=True)
    for j, nm in enumerate(("sigma_R", "sigma_T", "K")):
        ax[j].set_xlabel(f"pull of {nm}"); ax[j].legend(fontsize=8)
    fig.suptitle("CF semi-empirical injections (empirical CF-HST residuals as errors)")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "cf_injections.png", dpi=110)
    (OUT / "injections.json").write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
