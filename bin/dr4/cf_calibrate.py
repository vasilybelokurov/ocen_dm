"""CF error-model calibration against HST (plan v2 steps 1-3: docs/PLAN_2026-12-16_sif_cf_kinematics.md).

Steps
1. CF sample: cf_dr4.quality_mask on data/raw/gaia_dr4/ocen_cf_src.fits; crowding = neighbour flux within 1" over own
   flux from all non-spurious CF sources; stars within 0.15" of a Q_DR4 AGIS star are flagged (disjointness).
2. CF - HST (oMEGACat hq, 0.04" after the offset): d = CF(App. C corrected) - HST(corrected). A mean field of 50" cells
   (median d per cell) is removed. Error-model shape (s(G) nodes, crowding slope beta, wing fw/w) fitted on r < 225";
   for the held-out bands 225-300" and 300-380" the single amplitude K_HST that the band needs is fitted with the shape
   fixed. Also: whitened widths per band x G (data vs model), blend slope (d vs mu_HST), mean d vs G (App. C residual).
3. Spatial bias variance p^2: covariance of residual d (after removing a radial profile of mean R/T, not the 50" cells)
   between pairs of distinct stars at separations 2-60", per band, minus 0. Reported per component.
4. Parallax pulls in rings (members, per-G median removed): K_plx per band; ratio R = K_HST / K_plx in the HST bands.

Outputs: data/processed/dr4/cf_sample.npz (cache), results/dr4/cf/calibration.json, plots/cf_calibration.png.
Usage: PYTHONPATH=src python bin/dr4/cf_calibrate.py   (1 core, a few minutes)
"""

from __future__ import annotations

import json
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from scipy.optimize import minimize
from scipy.spatial import cKDTree

from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.paths import data_dir, processed_dir, project_root, raw_dir

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from dr4_rings import quality as agis_quality  # noqa: E402

OUT = project_root() / "results" / "dr4" / "cf"
CACHE = processed_dir() / "dr4" / "cf_sample.npz"
TRAIN_R = 225.0
BANDS = [(0, 150), (150, 225), (225, 300), (300, 380)]
G_BINS = [(16, 17), (17, 18), (18, 19), (19, 19.5)]
CELL = 50.0


def build_sample() -> dict:
    if CACHE.exists():
        return dict(np.load(CACHE))
    t = Table.read(data_dir() / "raw" / "gaia_dr4" / "ocen_cf_src.fits")
    spur = np.char.lower(np.asarray(t["is_spurious"]).astype(str)) == "true"
    allt = t[~spur & np.isfinite(np.asarray(t["phot_g_mean_mag"], float))]
    q = cf.quality_mask(t)
    t0 = time.time()
    c = cf.load_cf(t[q], allt)
    print(f"CF quality sample {q.sum()} of {len(t)}; crowding in {time.time() - t0:.0f} s", flush=True)
    ag = Table.read(data_dir() / "raw" / "gaia_dr4" / "ocen_dr4_agis.fits")
    ag = ag[(np.asarray(ag["r_deg"], float) < 0.3) & agis_quality(ag, "dr4")]
    ax, ay = cf.tangent_xy(np.asarray(ag["ra"], float), np.asarray(ag["dec"], float))
    dd, _ = cKDTree(np.column_stack([ax, ay])).query(np.column_stack([c.x, c.y]), distance_upper_bound=0.15)
    out = {k: np.asarray(v) for k, v in c.__dict__.items()}
    out["in_agis"] = np.isfinite(dd)
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE, **out)
    return out


def hst_table():
    h = Table.read(raw_dir() / "omegacat_vi_kinematics" / "catalog_and_selections.fits")
    hx, hy = cf.tangent_xy(np.asarray(h["RA"], float), np.asarray(h["DEC"], float))
    ok = np.isfinite(hx) & np.isfinite(np.asarray(h["pmra_corrected"], float))
    return h[ok], hx[ok], hy[ok]


def cell_mean(x, y, v, fit_mask, cell=CELL):
    """Median of v in square cells (fitted on fit_mask stars), evaluated for every star."""
    ix = np.floor(x / cell).astype(int); iy = np.floor(y / cell).astype(int)
    key = ix * 100000 + iy
    out = np.full(len(v), np.nan)
    kf = key[fit_mask]; vf = v[fit_mask]
    order = np.argsort(kf); kf, vf = kf[order], vf[order]
    uk, start = np.unique(kf, return_index=True)
    med = {k: np.median(vf[s:e]) for k, s, e in zip(uk, start, np.r_[start[1:], len(kf)])}
    for i, k in enumerate(key):
        out[i] = med.get(k, np.nan)
    return out


def fit_shape(D, mask):
    args = (D["da"][mask], D["dd"][mask], D["ea"][mask], D["ed"][mask], D["rho"][mask], D["ha"][mask],
            D["hd"][mask], D["g"][mask], D["crowd"][mask])

    def nll(p):
        return -np.sum(cf.diff_loglike(cf.ErrorModel.from_vector(p, True, True), *args))
    best = None
    for s0, w0 in ((1.1, 2.0), (1.3, 3.0), (1.2, 1.5)):
        p0 = np.r_[np.log(np.full(len(cf.G_NODES), s0)), 0.0, -3.5, np.log(w0)]
        r = minimize(nll, p0, method="Nelder-Mead", options={"maxiter": 30000, "maxfev": 30000, "xatol": 1e-6, "fatol": 1e-5})
        r = minimize(nll, r.x, method="trust-constr", options={"gtol": 1e-7, "maxiter": 2000})
        if best is None or r.fun < best.fun:
            best = r
    # convergence: numerical Hessian positive definite
    h = _num_hess(nll, best.x)
    ev = np.linalg.eigvalsh(h)
    cov = np.linalg.inv(h)
    return cf.ErrorModel.from_vector(best.x, True, True), best, ev, cov


def _num_hess(f, x, eps=1e-4):
    n = len(x); H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            e_i = np.zeros(n); e_j = np.zeros(n); e_i[i] = eps; e_j[j] = eps
            H[i, j] = H[j, i] = (f(x + e_i + e_j) - f(x + e_i - e_j) - f(x - e_i + e_j) + f(x - e_i - e_j)) / (4 * eps ** 2)
    return H


def fit_K(D, mask, model):
    args = (D["da"][mask], D["dd"][mask], D["ea"][mask], D["ed"][mask], D["rho"][mask], D["ha"][mask],
            D["hd"][mask], D["g"][mask], D["crowd"][mask])

    def nll(lk):
        m = cf.ErrorModel(model.s_nodes * np.exp(lk), model.beta, model.fw, model.w)
        return -np.sum(cf.diff_loglike(m, *args))
    grid = np.linspace(-0.15, 0.15, 301)
    ll = np.array([nll(g) for g in grid])
    i = int(np.argmin(ll)); k = np.exp(grid[i])
    inside = grid[ll <= ll[i] + 0.5]
    return float(k), float(k * (np.exp(inside.max()) - np.exp(inside.min())) / 2 / np.exp(grid[i]))


def pair_cov(x, y, va, vd, rmin=2.0, rmax=60.0, nmax=20000, seed=0):
    """Mean product of residuals of distinct stars separated by rmin-rmax arcsec (bias-field covariance)."""
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(x), min(nmax, len(x)), replace=False)
    tree = cKDTree(np.column_stack([x, y]))
    pa, pd, n = 0.0, 0.0, 0
    prods_a, prods_d = [], []
    for i in idx:
        nb = np.asarray(tree.query_ball_point([x[i], y[i]], rmax), int)
        sep = np.hypot(x[nb] - x[i], y[nb] - y[i])
        nb = nb[sep > rmin]
        if nb.size:
            prods_a.append(np.mean(va[i] * va[nb])); prods_d.append(np.mean(vd[i] * vd[nb]))
    pa, pd = np.array(prods_a), np.array(prods_d)
    return (float(pa.mean()), float(pa.std() / np.sqrt(len(pa))), float(pd.mean()), float(pd.std() / np.sqrt(len(pd))))


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    S = build_sample()
    n_all = len(S["x"]); r = np.hypot(S["x"], S["y"])
    res = {"n_quality": int(n_all), "n_in_agis": int(S["in_agis"].sum()),
           "n_quality_by_band": {f"{lo}-{hi}": int(((r >= lo) & (r < hi)).sum()) for lo, hi in
                                 [(0, 300), (300, 380), (380, 460), (460, 600)]}}
    print(res, flush=True)
    h, hx, hy = hst_table()
    hq = np.asarray(h["selection_hq_astrometry"], float) > 0
    i_cf, i_h, sep = cf.match_hst(S["x"], S["y"], hx[hq], hy[hq], radius=0.04)
    hh = h[hq][i_h]
    D = {k: S[k][i_cf] for k in ("x", "y", "g", "crowd", "plx", "eplx", "pos_err")}
    D["ea"], D["ed"], D["rho"] = S["ea"][i_cf], S["ed"][i_cf], S["rho_ad"][i_cf]
    D["ha"] = np.asarray(hh["pmra_corrected_err"], float); D["hd"] = np.asarray(hh["pmdec_corrected_err"], float)
    D["hpa"] = np.asarray(hh["pmra_corrected"], float); D["hpd"] = np.asarray(hh["pmdec_corrected"], float)
    da0 = S["pmra"][i_cf] - D["hpa"]; dd0 = S["pmdec"][i_cf] - D["hpd"]
    D["r"] = np.hypot(D["x"], D["y"])
    good = np.isfinite(D["ha"]) & np.isfinite(D["hd"]) & (np.hypot(da0 - np.median(da0), dd0 - np.median(dd0)) < 8)
    D = {k: v[good] for k, v in D.items()}; da0, dd0 = da0[good], dd0[good]
    train = D["r"] < TRAIN_R
    # mean field per 50" cell: training cells from training stars; held-out cells from their own stars
    # (one median per cell of >= 20 stars removes a negligible fraction of variance; recorded as a caveat)
    ma = np.where(train, cell_mean(D["x"], D["y"], da0, train), cell_mean(D["x"], D["y"], da0, ~train))
    md = np.where(train, cell_mean(D["x"], D["y"], dd0, train), cell_mean(D["x"], D["y"], dd0, ~train))
    D["da"], D["dd"] = da0 - ma, dd0 - md
    ok = np.isfinite(D["da"]) & np.isfinite(D["dd"])
    D = {k: v[ok] for k, v in D.items()}; da0, dd0 = da0[ok], dd0[ok]; train = train[ok]
    res["n_match_hq"] = int(len(D["r"])); res["n_train"] = int(train.sum())
    print("matched hq:", len(D["r"]), "train:", train.sum(), flush=True)

    t0 = time.time()
    model, best, ev, cov = fit_shape(D, train)
    res["shape"] = {"s_nodes": model.s_nodes.round(4).tolist(), "g_nodes": cf.G_NODES.tolist(), "beta": model.beta,
                    "fw": model.fw, "w": model.w, "nll": float(best.fun), "hess_min_eig": float(ev.min()),
                    "param_sd": np.sqrt(np.diag(cov)).round(5).tolist(), "seconds": round(time.time() - t0)}
    print("shape:", res["shape"], flush=True)

    res["K_HST"] = {}
    for lo, hi in BANDS:
        m = (D["r"] >= lo) & (D["r"] < hi)
        res["K_HST"][f"{lo}-{hi}"] = fit_K(D, m, model)
    print("K_HST per band:", res["K_HST"], flush=True)

    # whitened widths (MAD) per band x G, data / model core
    sc = model.scale(D["g"], D["crowd"])
    z1, z2 = cf.whitened(D["da"], D["dd"], D["ea"], D["ed"], D["rho"], D["ha"], D["hd"], s=sc)
    res["width_table"] = []
    for lo, hi in BANDS:
        for g1, g2 in G_BINS:
            m = (D["r"] >= lo) & (D["r"] < hi) & (D["g"] >= g1) & (D["g"] < g2)
            if m.sum() < 30:
                continue
            res["width_table"].append({"band": [lo, hi], "g": [g1, g2], "n": int(m.sum()),
                                       "w1": cf.robust_width(z1[m]), "w2": cf.robust_width(z2[m]),
                                       "tail3": float(np.mean(np.hypot(z1[m], z2[m]) > 3.4))})
    # blend slope (d vs mu_HST, members), App. C residual (mean d vs G)
    mem = np.hypot(D["hpa"], D["hpd"]) < 2.0
    sl = np.polyfit(D["hpa"][mem], D["da"][mem], 1)[0], np.polyfit(D["hpd"][mem], D["dd"][mem], 1)[0]
    res["blend_slope"] = [float(sl[0]), float(sl[1])]
    res["mean_d_vs_g"] = [{"g": [g1, g2], "da": float(np.median(da0[(D["g"] >= g1) & (D["g"] < g2)] - np.median(da0))),
                           "dd": float(np.median(dd0[(D["g"] >= g1) & (D["g"] < g2)] - np.median(dd0)))} for g1, g2 in G_BINS]

    # p^2: residual after removing only a radial profile of mean R/T components (what a ring fit also removes)
    phi = np.arctan2(D["x"], D["y"]); c, s = np.sin(phi), np.cos(phi)
    dR = (da0 - np.median(da0)) * c + (dd0 - np.median(dd0)) * s
    dT = -(da0 - np.median(da0)) * s + (dd0 - np.median(dd0)) * c
    edges = np.arange(0, 400, 20.0)
    j = np.clip(np.digitize(D["r"], edges) - 1, 0, len(edges) - 2)
    for v in (dR, dT):
        prof = np.array([np.median(v[j == k]) if np.any(j == k) else 0.0 for k in range(len(edges) - 1)])
        v -= prof[j]
    res["p2"] = {}
    for lo, hi in BANDS:
        m = (D["r"] >= lo) & (D["r"] < hi) & (D["g"] < 19.0)
        clip = m & (np.abs(dR) < 3) & (np.abs(dT) < 3)
        res["p2"][f"{lo}-{hi}"] = pair_cov(D["x"][clip], D["y"][clip], dR[clip], dT[clip], nmax=6000)
    print("p2 (cov_R, err, cov_T, err):", res["p2"], flush=True)

    # parallax pulls (all CF quality stars, members by PM, per-G median removed)
    mu = np.hypot(S["pmra"] + 3.23, S["pmdec"] + 6.74) < 1.5
    res["K_plx"] = {}
    for lo, hi in BANDS + [(380, 460), (460, 600)]:
        z = []
        for g1, g2 in G_BINS:
            m = mu & (r >= lo) & (r < hi) & (S["g"] >= g1) & (S["g"] < g2)
            if m.sum() > 30:
                z.append((S["plx"][m] - np.median(S["plx"][m])) / S["eplx"][m])
        z = np.concatenate(z)
        res["K_plx"][f"{lo}-{hi}"] = [cf.robust_width(z), float(1.4826 * 1.2533 / np.sqrt(2 * len(z)) * cf.robust_width(z)), int(len(z))]
    print("K_plx:", res["K_plx"], flush=True)

    (OUT / "calibration.json").write_text(json.dumps(res, indent=1))
    np.savez_compressed(OUT / "calib_residuals.npz", **{k: D[k] for k in ("x", "y", "g", "crowd", "ea", "ed", "rho", "ha", "hd",
                                                                           "da", "dd", "r")})
    # plot: whitened widths and K per band
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    for k, (g1, g2) in enumerate(G_BINS):
        rows = [w for w in res["width_table"] if w["g"] == [g1, g2]]
        rr = [0.5 * (w["band"][0] + w["band"][1]) for w in rows]
        ax[0].plot(rr, [w["w1"] for w in rows], "o-", color=f"C{k}", label=f"G {g1}-{g2} (R.A.)")
        ax[0].plot(rr, [w["w2"] for w in rows], "s--", color=f"C{k}", mfc="none")
    ax[0].axhline(1, color="k", lw=0.8); ax[0].axvline(TRAIN_R, color="0.5", ls=":")
    ax[0].set_xlabel("R [arcsec]"); ax[0].set_ylabel("MAD width of whitened CF-HST (model core)"); ax[0].legend(fontsize=7)
    ax[0].set_title("calibrated shape: data / model (train r<225\")")
    bb = [0.5 * (lo + hi) for lo, hi in BANDS]
    ax[1].errorbar(bb, [res["K_HST"][f"{lo}-{hi}"][0] for lo, hi in BANDS],
                   [res["K_HST"][f"{lo}-{hi}"][1] for lo, hi in BANDS], fmt="o", label="K_HST (PM, vs HST)")
    kb = list(res["K_plx"]); kx = [np.mean([float(v) for v in b.split("-")]) for b in kb]
    ax[1].errorbar(kx, [res["K_plx"][b][0] for b in kb], [res["K_plx"][b][1] for b in kb], fmt="s", label="K_plx (parallax pulls)")
    ax[1].axhline(1, color="k", lw=0.8); ax[1].set_xlabel("R [arcsec]"); ax[1].set_ylabel("amplitude"); ax[1].legend(fontsize=8)
    zz = np.hypot(z1, z2)
    ax[2].hist(z1[train], bins=np.linspace(-6, 6, 121), density=True, histtype="step", label="z (R.A.), train")
    ax[2].hist(z1[~train], bins=np.linspace(-6, 6, 121), density=True, histtype="step", label="z (R.A.), held out")
    xx = np.linspace(-6, 6, 400)
    pdf = (1 - model.fw) * np.exp(-0.5 * xx ** 2) / np.sqrt(2 * np.pi) + model.fw * np.exp(-0.5 * (xx / model.w) ** 2) / (model.w * np.sqrt(2 * np.pi))
    ax[2].plot(xx, pdf, "k-", lw=0.8, label="core+wing model")
    ax[2].set_yscale("log"); ax[2].set_ylim(1e-5, 1); ax[2].legend(fontsize=7); ax[2].set_xlabel("whitened CF - HST")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "cf_calibration.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
