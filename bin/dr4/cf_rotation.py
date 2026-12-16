"""Rotation curve of omega Cen from Gaia DR4 crowded-field (CF) proper motions, with bias checks
(user request 2026-12-16; plan in JOURNAL 2026-12-16 "CF rotation").

1. Curve: per ring (0-600"), ML fit of cf_rings.fit with the error amplitude FIXED (K_HST of the band inside 380",
   K_plx x R beyond) -> mean_R, mean_T (+ sigma_R, sigma_T, frame offset as nuisances). CF stars within 0.15" of a
   Q_DR4 AGIS star are excluded (independent of the AGIS rings).
2. CF vs AGIS, same stars (300-900"): CF minus AGIS (Q_DR4) PM of the identical stars, projected to R/T; robust
   error-weighted mean per ring. A non-zero mean d_T is a CF (or AGIS) bias that mimics rotation.
3. CF vs HST, same stars (< 345"): HST oMEGACat PMs are corrected for the local mean (rotation removed), so
   mean(CF - HST)_T per ring should equal the rotation; compared with oMEGACat II Table 10 (Gaia FPR - HST).
4. Sanity: mean_R ~ 0; bright (G < 18) vs faint (18-19.5) rotation from simple weighted means of members; mean_T in
   8 position-angle sectors (150-600") fitted with A0 + A2 cos 2(phi - phi2): phi2 should follow the known axis
   (PA 104 deg, i = 44: oMEGACat II; our rotation-field fit 104.2).
Sign: our mean_T is negative for the cluster's sense of rotation; Table 10 quotes |mu_T|. Amplitudes are compared.
Outputs: results/dr4/cf/rotation.json, plots/cf_rotation.png.
Usage: PYTHONPATH=src python bin/dr4/cf_rotation.py   (1 core, ~20 min)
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
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.paths import data_dir, processed_dir, project_root

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from cf_calibrate import hst_table  # noqa: E402
from cf_rings import MU_SYS, OUT, fit, prepare, ring_data  # noqa: E402
from dr4_rings import quality as agis_quality  # noqa: E402

# oMEGACat II Table 10 (Haeberle et al. 2024, arXiv:2404.03722): ring edges ["], median radius ["], <mu_T>, error
# [mas/yr] (copied from bin/measure_inner_pm_rotation.py)
T10 = np.array([[0, 30, 20.66, .0548, .0324], [30, 60, 47.6, .086, .0181], [60, 90, 76.65, .1478, .0131],
                [90, 120, 105.91, .2088, .0105], [120, 150, 135.99, .2556, .0093], [150, 180, 165.6, .2562, .0083],
                [180, 210, 195.11, .2678, .008], [210, 240, 225.38, .2648, .0078], [240, 270, 254.06, .2797, .0083],
                [270, 300, 282.86, .2619, .0103], [300, 330, 309.92, .2658, .0176], [330, 360, 340.91, .2455, .0421]])

EDGES = np.array([0, 30, 60, 90, 120, 150, 180, 210, 240, 270, 300, 340, 380, 460, 600], float)
BAND_MID = {"0-150": 75, "150-225": 187.5, "225-300": 262.5, "300-380": 340}


def wmean(v, e2, sig2, nboot=200, seed=0):
    """Error-weighted mean of v (weights 1/(sig2 + e2)) with a bootstrap error."""
    w = 1.0 / (sig2 + e2)
    m = np.sum(w * v) / np.sum(w)
    rng = np.random.default_rng(seed)
    bs = [np.sum(w[i] * v[i]) / np.sum(w[i]) for i in (rng.integers(0, len(v), len(v)) for _ in range(nboot))]
    return float(m), float(np.std(bs))


def rt(a, d, phi):
    c, s = np.sin(phi), np.cos(phi)
    return a * c + d * s, -a * s + d * c


def main() -> int:
    t0 = time.time()
    S, cal, model = prepare()
    p2 = {b: 0.5 * (v[0] + v[2]) for b, v in cal["p2"].items()}
    R = np.mean([cal["K_HST"][b][0] / cal["K_plx"][b][0] for b in ("150-225", "225-300", "300-380")])
    kx = np.array(list(BAND_MID.values())); ky = np.array([cal["K_HST"][b][0] for b in BAND_MID])
    keep = ~S["in_agis"].astype(bool)
    hs = Table.read(processed_dir() / "kinematics" / "ocen_pm_dispersion_hst_ours.ecsv")
    res = {"rings": [], "K_rule": "K_HST interpolated in r inside 380\", K_plx x R beyond", "R": float(R)}

    # ---- 1. ML curve
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        rm = 0.5 * (lo + hi)
        K = float(np.interp(rm, kx, ky)) if hi <= 380 else cal["K_plx"]["380-460" if hi <= 460 else "460-600"][0] * R
        m = keep & (S["r"] >= lo) & (S["r"] < hi)
        sg = float(np.interp(max(rm, 80), hs["r_median"], hs["sigma_pm"])) if rm < 340 else 0.5
        band = "0-150" if hi <= 150 else "150-225" if hi <= 225 else "225-300" if hi <= 300 else "300-380"
        o = fit(ring_data(S, m, S["s_cal"], kfix=K), model.fw, model.w, p2[band], True,
                starts=((sg, 0.9 * sg),))
        o.update({"lo": lo, "hi": hi, "r_med": float(np.median(S["r"][m])), "K_fixed": K})
        res["rings"].append(o)
        print(f"{lo:3.0f}-{hi:3.0f} N {o['n']:6d}  mT {o['mean_t']:+.3f}+-{o['mean_t_err']:.3f}  mR {o['mean_r']:+.3f}+-"
              f"{o['mean_r_err']:.3f}  sR {o['sigma_r']:.3f} sT {o['sigma_t']:.3f}  off ({o['off_a']:+.3f},{o['off_d']:+.3f})",
              flush=True)

    # ---- 2. CF vs AGIS, same stars
    ag = Table.read(data_dir() / "raw" / "gaia_dr4" / "ocen_dr4_agis.fits")
    ag = ag[(np.asarray(ag["r_deg"], float) < 0.26) & agis_quality(ag, "dr4")]
    ax_, ay_ = cf.tangent_xy(np.asarray(ag["ra"], float), np.asarray(ag["dec"], float))
    dist, j = cKDTree(np.column_stack([ax_, ay_])).query(np.column_stack([S["x"], S["y"]]), distance_upper_bound=0.15)
    mm = np.isfinite(dist)
    ia = np.flatnonzero(mm); ja = j[mm]
    da = S["pmra"][ia] - np.asarray(ag["pmra"], float)[ja]; dd = S["pmdec"][ia] - np.asarray(ag["pmdec"], float)[ja]
    e2 = (S["s_cal"][ia] ** 2) * 0.5 * (S["ea"][ia] ** 2 + S["ed"][ia] ** 2) \
        + 0.5 * (np.asarray(ag["pmra_error"], float)[ja] ** 2 + np.asarray(ag["pmdec_error"], float)[ja] ** 2)
    dR, dT = rt(da - np.median(da), dd - np.median(dd), S["phi"][ia])
    res["cf_minus_agis"] = {"median_offset": [float(np.median(da)), float(np.median(dd))], "rings": []}
    ok = (np.abs(dR) < 5 * np.sqrt(e2) + 0.5) & (np.abs(dT) < 5 * np.sqrt(e2) + 0.5)
    for lo, hi in ((300, 380), (380, 460), (460, 600), (600, 900)):
        k = ok & (S["r"][ia] >= lo) & (S["r"][ia] < hi)
        if k.sum() < 50:
            continue
        mT = wmean(dT[k], e2[k], 0.0); mR = wmean(dR[k], e2[k], 0.0, seed=1)
        res["cf_minus_agis"]["rings"].append({"lo": lo, "hi": hi, "n": int(k.sum()), "dT": mT, "dR": mR})
        print(f"CF-AGIS {lo}-{hi} N {k.sum():5d}  dT {mT[0]:+.4f}+-{mT[1]:.4f}  dR {mR[0]:+.4f}+-{mR[1]:.4f}", flush=True)

    # ---- 3. CF vs HST, same stars
    h, hx, hy = hst_table()
    i_cf, i_h, _ = cf.match_hst(S["x"], S["y"], hx, hy, radius=0.04)
    hh = h[i_h]
    ha = np.asarray(hh["pmra_corrected"], float); hd = np.asarray(hh["pmdec_corrected"], float)
    da3 = S["ra_res"][i_cf] - ha; dd3 = S["dec_res"][i_cf] - hd
    good3 = np.isfinite(da3) & np.isfinite(dd3)
    off3 = (float(np.median(da3[good3])), float(np.median(dd3[good3])))   # constant frame offset (rotation averages out)
    dR3, dT3 = rt(da3 - off3[0], dd3 - off3[1], S["phi"][i_cf])
    e23 = (S["s_cal"][i_cf] ** 2) * 0.5 * (S["ea"][i_cf] ** 2 + S["ed"][i_cf] ** 2)
    ok3 = good3 & (np.abs(dR3) < 5 * np.sqrt(e23) + 0.5) & (np.abs(dT3) < 5 * np.sqrt(e23) + 0.5)
    res["cf_minus_hst"] = []
    for lo, hi, rmed, t10, t10e in T10:
        k = ok3 & (S["r"][i_cf] >= lo) & (S["r"][i_cf] < hi)
        mT = wmean(dT3[k], e23[k], 0.0); mR = wmean(dR3[k], e23[k], 0.0, seed=1)
        res["cf_minus_hst"].append({"lo": lo, "hi": hi, "n": int(k.sum()), "r_med": float(np.median(S["r"][i_cf][k])),
                                    "dT": mT, "dR": mR, "t10": [t10, t10e]})
        print(f"CF-HST {lo:3.0f}-{hi:3.0f} N {k.sum():6d}  |dT| {abs(mT[0]):.3f}+-{mT[1]:.3f}  T10 {t10:.3f}+-{t10e:.3f}"
              f"  ({(abs(mT[0]) - t10) / np.hypot(mT[1], t10e):+.1f} sig)  dR {mR[0]:+.3f}+-{mR[1]:.3f}", flush=True)

    # ---- 4. bright vs faint, sectors (simple weighted means of members)
    vR, vT = rt(S["ra_res"], S["dec_res"], S["phi"])
    e2s = (S["s_cal"] ** 2) * 0.5 * (S["ea"] ** 2 + S["ed"] ** 2)
    mem = keep & (np.hypot(S["ra_res"], S["dec_res"]) < 2.5)
    res["g_split"] = []
    for lo, hi in ((0, 150), (150, 300), (300, 460), (460, 600)):
        row = {"lo": lo, "hi": hi}
        for nm, (g1, g2) in (("bright", (0, 18)), ("faint", (18, 19.5))):
            k = mem & (S["r"] >= lo) & (S["r"] < hi) & (S["g"] >= g1) & (S["g"] < g2)
            row[nm] = wmean(vT[k], e2s[k], 0.3) + (int(k.sum()),)
        res["g_split"].append(row)
        print(f"G split {lo}-{hi}: bright mT {row['bright'][0]:+.3f}+-{row['bright'][1]:.3f} (N {row['bright'][2]})"
              f"  faint {row['faint'][0]:+.3f}+-{row['faint'][1]:.3f} (N {row['faint'][2]})", flush=True)
    res["sectors"] = []
    for lo, hi in ((150, 300), (300, 600)):
        k0 = mem & (S["r"] >= lo) & (S["r"] < hi)
        pa = np.degrees(S["phi"]) % 360
        cen, mt, me = [], [], []
        for s0 in range(0, 360, 45):
            k = k0 & (pa >= s0) & (pa < s0 + 45)
            v, e = wmean(vT[k], e2s[k], 0.3); cen.append(s0 + 22.5); mt.append(v); me.append(e)
        cen, mt, me = np.radians(cen), np.array(mt), np.array(me)
        f = lambda p: (p[0] + p[1] * np.cos(2 * (cen - p[2])) - mt) / me
        best = min((least_squares(f, [mt.mean(), 0.05, s]) for s in np.radians([0, 45, 90, 135])), key=lambda r: r.cost)
        J = best.jac; cov = np.linalg.inv(J.T @ J) * max(2 * best.cost / (len(mt) - 3), 1.0)
        a2, ph = best.x[1], np.degrees(best.x[2]) % 180
        if a2 < 0:
            a2, ph = -a2, (ph + 90) % 180
        res["sectors"].append({"lo": lo, "hi": hi, "pa_deg": (np.degrees(cen)).tolist(), "mean_t": mt.tolist(),
                               "err": me.tolist(), "A0": float(best.x[0]), "A2": float(a2),
                               "A2_err": float(np.sqrt(cov[1, 1])), "phi2_deg": float(ph),
                               "phi2_err_deg": float(np.degrees(np.sqrt(cov[2, 2]))), "chi2": float(2 * best.cost)})
        print(f"sectors {lo}-{hi}: A0 {best.x[0]:+.3f}  A2 {a2:.3f}+-{np.sqrt(cov[1, 1]):.3f}  phi2 {ph:.0f}+-"
              f"{np.degrees(np.sqrt(cov[2, 2])):.0f} deg  chi2 {2 * best.cost:.1f}/5", flush=True)
    res["seconds"] = round(time.time() - t0)
    (OUT / "rotation.json").write_text(json.dumps(res, indent=1))

    # ---- plot
    ag_p = Table.read(project_root() / "results" / "dr4" / "profile_dr4.ecsv"); ag_p = ag_p[ag_p["r_lower"] < 1500]
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.8))
    a = axs[0]
    rr = res["rings"]
    a.errorbar([o["r_med"] for o in rr], [-o["mean_t"] for o in rr], [o["mean_t_err"] for o in rr], fmt="D", color="C3",
               label="CF ring fit, -mean_T")
    a.errorbar([o["r_med"] - 3 for o in rr], [o["mean_r"] for o in rr], [o["mean_r_err"] for o in rr], fmt="d", mfc="none",
               color="C3", label="CF ring fit, mean_R")
    a.errorbar([x["r_med"] + 3 for x in res["cf_minus_hst"]], [abs(x["dT"][0]) for x in res["cf_minus_hst"]],
               [x["dT"][1] for x in res["cf_minus_hst"]], fmt="^", color="C2", label="|CF - HST|_T, same stars")
    a.errorbar(T10[:, 2], T10[:, 3], T10[:, 4], fmt="s", color="k", ms=4, label="oMEGACat II Table 10")
    a.errorbar(ag_p["r_median"], -ag_p["mean_pmt"], 0 * ag_p["mean_pmt"] + 0.005, fmt="o", color="C0", mfc="none",
               label="Gaia DR4 AGIS rings, -mean_T")
    a.axhline(0, color="k", lw=0.6); a.set_xlabel("R [arcsec]"); a.set_ylabel("mean PM [mas/yr]"); a.legend(fontsize=7)
    a.set_title("rotation: CF vs HST-based and AGIS")
    a = axs[1]
    ca = res["cf_minus_agis"]["rings"]
    a.errorbar([0.5 * (x["lo"] + x["hi"]) for x in ca], [x["dT"][0] for x in ca], [x["dT"][1] for x in ca], fmt="o", label="d_T")
    a.errorbar([0.5 * (x["lo"] + x["hi"]) + 8 for x in ca], [x["dR"][0] for x in ca], [x["dR"][1] for x in ca], fmt="s", label="d_R")
    a.axhline(0, color="k", lw=0.6); a.set_xlabel("R [arcsec]"); a.set_ylabel("CF - AGIS, same stars [mas/yr]")
    a.legend(fontsize=8); a.set_title("bias check: CF minus AGIS")
    a = axs[2]
    for k, sct in enumerate(res["sectors"]):
        pa = np.array(sct["pa_deg"]); xx = np.linspace(0, 360, 200)
        a.errorbar(pa + 3 * k, sct["mean_t"], sct["err"], fmt="o", color=f"C{k}", label=f"{sct['lo']}-{sct['hi']}\"")
        a.plot(xx, sct["A0"] + sct["A2"] * np.cos(2 * np.radians(xx - sct["phi2_deg"])), color=f"C{k}", lw=0.8)
    a.axvline(104, color="k", ls=":", lw=0.8); a.axvline(284, color="k", ls=":", lw=0.8)
    a.set_xlabel("position angle [deg]"); a.set_ylabel("mean_T of members [mas/yr]"); a.legend(fontsize=8)
    a.set_title("mean_T by sector (dotted: major-axis PA 104)")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "cf_rotation.png", dpi=110)
    print(f"done in {res['seconds']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
