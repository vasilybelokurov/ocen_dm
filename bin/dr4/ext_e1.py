"""E1 of docs/PLAN_2026-12-03_dr4_outer_members.md (v3): velocity-blind measurements before the freeze.

No dispersion is computed. PM enters only as counts in fixed windows (|dmu| from the star-by-star systemic PM).

1. Tail axis vs radius: core (|dmu| < 0.5 mas/yr) / shell (1 <= |dmu| < 2) count ratio in 15-deg PA bins at 1-2, 2-3,
   3-4.5 deg; axis = axial mean of the positive excess over the 3.75-4.5 deg all-PA ratio.
2. Latitude dependence of the field near the cluster PM: the shell fraction (shell / all stars) vs db in the far field
   (2-4.5 deg, tail sectors excluded), fitted as f0 (1 + a db + c db^2) by Poisson likelihood.
3. Cluster CMD window (S3): dereddened CMD at 0.45-0.67 deg minus the area-scaled 2.0-3.0 deg CMD (full azimuth), per
   0.25-mag G bin a Gaussian ridge + width; reddening spread from the ridge in four PA quadrants.
4. Parallax cut (S2): cluster parallax and error scale k from core-PM stars at 300-900 arcsec (inner, calibration only).

Sample: Q_DR4 (bin/dr4/dr4_rings.quality) and G < 20.5, AGIS astrometry; cone (data/raw/gaia_dr4/ocen_dr4_agis.fits)
for r < 2 deg, far field (ocen_dr4_far.fits) for 2-4.5 deg.
Outputs: results/dr4/ext/e1.json, plots/dr4_ext_e1_cmd.png, plots/dr4_ext_e1_tail_lat.png.
Usage: PYTHONPATH=src python bin/dr4/ext_e1.py
"""

from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table, vstack
from scipy.optimize import curve_fit, minimize

from ocen_dm.paths import data_dir, project_root
from ocen_dm.selection.dr4_outer import axis_distance, deredden, galactic_offsets, pm_offset, position_angle

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from dr4_rings import quality  # noqa: E402

RAW = data_dir() / "raw" / "gaia_dr4"
OUT = project_root() / "results" / "dr4" / "ext"
COLS = ["source_id", "ra", "dec", "r_deg", "pmra", "pmdec", "pmra_error", "pmdec_error", "parallax", "parallax_error",
        "tentative_parallax_bias", "phot_g_mean_mag", "bp_rp", "astro_pipeline", "astrometric_params", "quality_flag",
        "unreliable_astrometry", "ruwe", "ipd_frac_multi_peak"]


def load() -> Table:
    out = []
    for name, rsel in (("ocen_dr4_agis", (0.0, 2.0)), ("ocen_dr4_far", (2.0, 4.5))):
        with fits.open(RAW / f"{name}.fits", memmap=True) as h:
            d = h[1].data
            t = Table({c: np.array(d[c]) for c in COLS})
        for c in ("astro_pipeline", "astrometric_params", "quality_flag", "ipd_frac_multi_peak"):
            t[c] = np.asarray(t[c], float)
        r = np.asarray(t["r_deg"], float)
        g = np.asarray(t["phot_g_mean_mag"], float)
        out.append(t[quality(t, "dr4") & (r >= rsel[0]) & (r < rsel[1]) & np.isfinite(g) & (g < 20.5)])
    return vstack(out)


def tail_axis(t, dm, r, pa) -> dict:
    core, shell = dm < 0.5, (dm >= 1.0) & (dm < 2.0)
    ref = core[(r >= 3.75)].sum() / shell[(r >= 3.75)].sum()
    bins = np.arange(0, 361, 15); cen = 0.5 * (bins[1:] + bins[:-1])
    res = {"ref_ratio_3.75_4.5": float(ref), "pa_centres": cen.tolist()}
    for lo, hi in ((1.0, 2.0), (2.0, 3.0), (3.0, 4.5)):
        m = (r >= lo) & (r < hi)
        c = np.histogram(pa[m & core], bins)[0].astype(float); s = np.histogram(pa[m & shell], bins)[0].astype(float)
        exc = c - ref * s                                  # excess core counts over the far-field expectation
        w = np.clip(exc, 0, None)
        phi = 0.5 * np.degrees(np.arctan2(np.sum(w * np.sin(np.radians(2 * cen))), np.sum(w * np.cos(np.radians(2 * cen)))))
        # bootstrap over PA bins (Poisson) for the axis error
        rng = np.random.default_rng(1); phis = []
        for _ in range(300):
            cb, sb = rng.poisson(c), rng.poisson(s)
            wb = np.clip(cb - ref * sb, 0, None)
            phis.append(0.5 * np.degrees(np.arctan2(np.sum(wb * np.sin(np.radians(2 * cen))), np.sum(wb * np.cos(np.radians(2 * cen))))))
        dphi = np.degrees(np.angle(np.exp(1j * np.radians(2 * (np.array(phis) - phi))))) / 2
        res[f"{lo}-{hi}"] = {"core": c.tolist(), "shell": s.tolist(), "excess": exc.round(1).tolist(),
                             "axis_pa": float(phi % 180), "axis_err": float(np.std(dphi)),
                             "excess_total": float(exc.sum()), "excess_err": float(np.sqrt(c.sum() + ref ** 2 * s.sum()))}
    return res


def latitude(dm, r, db, off_axis) -> dict:
    """Shell fraction (field near the cluster PM, tails excluded by |dmu| >= 1) vs db in the far field."""
    m = (r >= 2.0) & off_axis
    shell = ((dm >= 1.0) & (dm < 2.0))[m]; x = db[m]

    def nll(p):
        f = p[0] * (1 + p[1] * x + p[2] * x * x)
        if np.any(f <= 0) or np.any(f >= 1):
            return 1e30
        return -np.sum(np.where(shell, np.log(f), np.log1p(-f)))
    best = minimize(nll, [shell.mean(), 0.0, 0.0], method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-4, "maxiter": 4000})
    # Hessian by finite differences for errors
    p0 = best.x; h = np.array([1e-4, 1e-3, 1e-4]); H = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            ei, ej = np.eye(3)[i] * h[i], np.eye(3)[j] * h[j]
            H[i, j] = (nll(p0 + ei + ej) - nll(p0 + ei - ej) - nll(p0 - ei + ej) + nll(p0 - ei - ej)) / (4 * h[i] * h[j])
    err = np.sqrt(np.diag(np.linalg.inv(H)))
    bins = np.arange(-4.5, 4.51, 0.75)
    k = np.digitize(x, bins) - 1
    fb = [float(shell[k == i].mean()) if np.sum(k == i) > 200 else np.nan for i in range(len(bins) - 1)]
    nb = [int(np.sum(k == i)) for i in range(len(bins) - 1)]
    return {"f0": float(p0[0]), "a_per_deg": float(p0[1]), "c_per_deg2": float(p0[2]),
            "errors": err.tolist(), "bins": bins.tolist(), "binned_frac": fb, "binned_n": nb,
            "converged": bool(best.success)}


def gauss(x, a, mu, s):
    return a * np.exp(-0.5 * ((x - mu) / s) ** 2)


def cmd_window(g0, c0, r, pa) -> dict:
    """Ridge and width per G bin from the background-subtracted CMD, then smooth polynomials in G0.

    Bright stars (G0 < 17.5) are too few at 0.45-0.67 deg, so their ridge comes from 0.25-0.67 deg (BP/RP blending,
    which biases faint stars inside 0.25 deg, is negligible for giants there); faint stars from 0.45-0.67 deg.
    Bins: 0.5 mag for G0 < 17, 0.25 mag beyond. Background: 2.0-3.0 deg full azimuth, area-scaled.
    """
    bkg = (r >= 2.0) & (r < 3.0)
    gb = np.concatenate([np.arange(12.0, 17.0, 0.5), np.arange(17.0, 20.51, 0.25)])
    cb = np.arange(-0.5, 3.0, 0.02); cc = 0.5 * (cb[1:] + cb[:-1])
    rows = []
    for lo, hi in zip(gb[:-1], gb[1:]):
        rin = 0.25 if hi <= 17.5 else 0.45
        clus = (r >= rin) & (r < 0.67)
        scale = (0.67 ** 2 - rin ** 2) / (3.0 ** 2 - 2.0 ** 2)
        mg = (g0 >= lo) & (g0 < hi)
        hc = np.histogram(c0[clus & mg], cb)[0].astype(float); hb = np.histogram(c0[bkg & mg], cb)[0].astype(float)
        res = hc - scale * hb; var = hc + scale ** 2 * hb
        sm = np.convolve(res, np.ones(7) / 7, mode="same")
        j = int(np.argmax(sm)); sel = slice(max(j - 20, 0), min(j + 21, len(cc)))
        try:
            p, cov = curve_fit(gauss, cc[sel], res[sel], p0=[max(sm[j], 1), cc[j], 0.06],
                               sigma=np.sqrt(np.maximum(var[sel], 1)), absolute_sigma=True, maxfev=4000,
                               bounds=([0, cc[j] - 0.3, 0.015], [np.inf, cc[j] + 0.3, 0.4]))
            n_g = float(p[0] * p[2] * np.sqrt(2 * np.pi) / 0.02)
            rows.append((0.5 * (lo + hi), float(p[1]), float(p[2]), float(np.sqrt(cov[1, 1])), float(np.sqrt(cov[2, 2])),
                         n_g, float(res.sum()), float(np.sqrt(var.sum())), rin))
        except (RuntimeError, ValueError):
            rows.append((0.5 * (lo + hi), np.nan, np.nan, np.nan, np.nan, np.nan, float(res.sum()), float(np.sqrt(var.sum())), rin))
    a = np.array(rows, float)
    good = np.isfinite(a[:, 1]) & (a[:, 5] >= 30)          # >= 30 stars in the Gaussian
    g, rid, wid = a[good, 0], a[good, 1], a[good, 2]
    # nodes = the per-bin fits themselves (linear interpolation follows the data, incl. the SGB turn); the width
    # gets a 3-point running median against single-bin noise
    wsm = np.array([np.median(wid[max(i - 1, 0):i + 2]) for i in range(len(wid))])
    ridge_at = lambda x: np.interp(x, g, rid)
    # reddening spread: ridge offset per PA quadrant, faint bins only (0.45-0.67 deg), median colour within +-0.15
    q_off = []
    clus = (r >= 0.45) & (r < 0.67)
    for q in range(4):
        mq = clus & (pa >= 90 * q) & (pa < 90 * (q + 1))
        offs = []
        for lo in np.arange(17.5, 19.5, 0.25):
            mg = (g0 >= lo) & (g0 < lo + 0.25); rr = ridge_at(lo + 0.125)
            ok = mq & mg & (np.abs(c0 - rr) < 0.15)
            if ok.sum() > 30:
                offs.append(np.median(c0[ok]) - rr)
        q_off.append(float(np.median(offs)) if offs else np.nan)
    return {"columns": ["g0", "ridge", "width", "ridge_err", "width_err", "n_gauss", "n_excess", "n_excess_err", "r_in"],
            "rows": rows, "used": good.tolist(), "nodes_g0": g.tolist(), "nodes_ridge": rid.tolist(),
            "nodes_width": wsm.tolist(),
            "g0_range": [float(g.min()), float(g.max())],
            "quadrant_ridge_offsets": q_off, "reddening_spread": float(np.nanstd(q_off)),
            "background": "2.0-3.0 deg, full azimuth, area-scaled",
            "cluster_region": "0.25-0.67 deg for G0<17.5, 0.45-0.67 deg beyond"}


def parallax_model(t, dm, r) -> dict:
    """Cluster parallax and error scale from core-PM stars at 300-900 arcsec (calibration only)."""
    m = (dm < 0.5) & (r * 3600 >= 300) & (r * 3600 < 900)
    plx = np.asarray(t["parallax"], float)[m] - np.asarray(t["tentative_parallax_bias"], float)[m]
    e = np.asarray(t["parallax_error"], float)[m]; g = np.asarray(t["phot_g_mean_mag"], float)[m]
    ok = np.isfinite(plx) & np.isfinite(e)
    plx, e, g = plx[ok], e[ok], g[ok]
    w = 1 / e ** 2
    c = float(np.sum(w * plx) / np.sum(w))
    for _ in range(5):                                    # clip > 5 sigma, iterate
        pull = (plx - c) / e; k = 1.4826 * np.median(np.abs(pull - np.median(pull)))
        keep = np.abs(pull) < 5 * k
        c = float(np.sum(w[keep] * plx[keep]) / np.sum(w[keep]))
    kg = []
    for lo in (12, 15, 17, 18, 19, 20):
        s = keep & (g >= lo) & (g < {12: 15, 15: 17, 17: 18, 18: 19, 19: 20, 20: 20.5}[lo])
        p = (plx[s] - c) / e[s]
        kg.append((lo, int(s.sum()), float(1.4826 * np.median(np.abs(p - np.median(p)))) if s.sum() > 20 else np.nan,
                   float(np.median(p)) if s.sum() > 20 else np.nan))
    return {"plx_c": c, "plx_c_err": float(1 / np.sqrt(np.sum(w[keep]))), "k_all": float(k), "n": int(keep.sum()),
            "k_by_g": kg, "note": "tentative_parallax_bias subtracted; MAD-based k; 5 sigma clipped"}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    t = load()
    print("sample", len(t), flush=True)
    mu = tuple(json.loads((project_root() / "results" / "dr4" / "bridge_rings.json").read_text())["B"]["mu_sys"])
    dm = pm_offset(t, mu)
    r = np.asarray(t["r_deg"], float); pa = position_angle(t["ra"], t["dec"])
    _, db = galactic_offsets(t["ra"], t["dec"])
    res = {"mu_sys": list(mu)}
    res["tail"] = tail_axis(t, dm, r, pa)
    axis = res["tail"]["3.0-4.5"]["axis_pa"]
    res["latitude"] = latitude(dm, r, db, axis_distance(pa, axis) > 45.0)
    res["latitude"]["mask_axis_pa"] = axis
    g0, c0, ebv = deredden(t["ra"], t["dec"], t["phot_g_mean_mag"], t["bp_rp"])
    res["ebv_sf11_percentiles_1_50_99"] = np.nanpercentile(ebv, [1, 50, 99]).round(3).tolist()
    res["cmd"] = cmd_window(g0, c0, r, pa)
    res["parallax"] = parallax_model(t, dm, r)
    (OUT / "e1.json").write_text(json.dumps(res, indent=1))

    # ---- plots
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
    cen = np.array(res["tail"]["pa_centres"])
    for k, col in (("1.0-2.0", "C0"), ("2.0-3.0", "C1"), ("3.0-4.5", "C3")):
        d = res["tail"][k]
        ax[0].plot(cen, np.array(d["excess"]), "o-", color=col, label=f"{k} deg: axis {d['axis_pa']:.0f}+-{d['axis_err']:.0f}")
    ax[0].axhline(0, color="k", lw=0.5); ax[0].set_xlabel("PA [deg]"); ax[0].set_ylabel("core excess (counts per 15 deg)")
    ax[0].axvline(352 % 180, color="0.6", ls=":"); ax[0].axvline(352 - 180, color="0.6", ls=":")
    ax[0].legend(fontsize=8); ax[0].set_title("tail axis (core |dmu|<0.5 minus far-field expectation)")
    L = res["latitude"]; b = np.array(L["bins"]); bc = 0.5 * (b[1:] + b[:-1])
    fb = np.array(L["binned_frac"]); nb = np.array(L["binned_n"])
    ax[1].errorbar(bc, fb, np.sqrt(fb * (1 - fb) / np.maximum(nb, 1)), fmt="o", label="far field, off tail axis")
    xx = np.linspace(-4.5, 4.5, 100)
    ax[1].plot(xx, L["f0"] * (1 + L["a_per_deg"] * xx + L["c_per_deg2"] * xx ** 2), "r-",
               label=f"a={L['a_per_deg']:.3f}+-{L['errors'][1]:.3f}, c={L['c_per_deg2']:.4f}+-{L['errors'][2]:.4f}")
    ax[1].set_xlabel("db [deg]"); ax[1].set_ylabel("fraction in 1<=|dmu|<2 mas/yr"); ax[1].legend(fontsize=8)
    ax[1].set_title("field near the cluster PM vs latitude")
    P = res["parallax"]; kg = np.array([x[2] for x in P["k_by_g"]]); gg = np.array([x[0] for x in P["k_by_g"]])
    ax[2].plot(gg, kg, "o-"); ax[2].set_xlabel("G (bin lower edge)"); ax[2].set_ylabel("parallax pull MAD-sd (k)")
    ax[2].set_title(f"cluster plx {P['plx_c']:.4f}+-{P['plx_c_err']:.4f} mas, k_all {P['k_all']:.3f}")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_ext_e1_tail_lat.png", dpi=110)

    fig, ax = plt.subplots(1, 3, figsize=(15, 6), sharey=True)
    clus = (r >= 0.45) & (r < 0.67); bkg = (r >= 2.0) & (r < 3.0)
    scale = (0.67 ** 2 - 0.45 ** 2) / (3.0 ** 2 - 2.0 ** 2)
    eb = [np.arange(-0.5, 3.0, 0.03), np.arange(12, 20.51, 0.1)]
    hc = np.histogram2d(c0[clus], g0[clus], eb)[0]; hb = np.histogram2d(c0[bkg], g0[bkg], eb)[0] * scale
    for a, h, ttl in ((ax[0], hc, "0.45-0.67 deg"), (ax[1], hb, "2-3 deg, area-scaled"), (ax[2], hc - hb, "difference")):
        a.imshow(h.T, origin="lower", aspect="auto", extent=[eb[0][0], eb[0][-1], eb[1][0], eb[1][-1]],
                 cmap="gray_r", vmin=0, vmax=np.percentile(hc, 99.5))
        a.set_title(ttl); a.set_xlabel("(BP-RP)0")
    rw = np.array(res["cmd"]["rows"], float); C = res["cmd"]
    gg = np.linspace(*C["g0_range"], 200); rr = np.interp(gg, C["nodes_g0"], C["nodes_ridge"])
    ww = np.interp(gg, C["nodes_g0"], C["nodes_width"]); hw = 3 * np.sqrt(ww ** 2 + C["reddening_spread"] ** 2)
    for a in ax:
        a.plot(rw[:, 1], rw[:, 0], "c.", ms=4)
        a.plot(rr, gg, "r-", lw=0.8); a.plot(rr - hw, gg, "r--", lw=0.6); a.plot(rr + hw, gg, "r--", lw=0.6)
    ax[0].set_ylabel("G0"); ax[0].invert_yaxis(); ax[0].set_xlim(-0.3, 2.5)
    fig.suptitle("S3: background-subtracted CMD (Q_DR4, G<20.5, SF11 dereddened); cyan: per-bin ridge; red: interpolated ridge +- 3 sqrt(w^2+s_red^2)")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_ext_e1_cmd.png", dpi=110)
    print(json.dumps({k: res[k] for k in ("latitude", "parallax", "ebv_sf11_percentiles_1_50_99")}, indent=1)[:3000])
    for k in ("1.0-2.0", "2.0-3.0", "3.0-4.5"):
        d = res["tail"][k]; print("tail", k, "axis", round(d["axis_pa"], 1), "+-", round(d["axis_err"], 1),
                                  "excess", round(d["excess_total"]), "+-", round(d["excess_err"]))
    print("cmd quadrant offsets", np.round(res["cmd"]["quadrant_ridge_offsets"], 3), "spread", round(res["cmd"]["reddening_spread"], 3))
    for row in res["cmd"]["rows"]:
        print("G0 %.2f ridge %.3f width %.3f (errs %.3f, %.3f)  n_gauss %.0f n_excess %.0f+-%.0f r_in %.2f" % tuple(row))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
