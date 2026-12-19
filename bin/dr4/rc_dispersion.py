"""CF root cause, part B: the dispersion gap (docs/PLAN_2026-12-19_cf_rootcause_v3.md, tests B1-B3).

B1 K without HST: the CF error amplitude K that the CF - AGIS and CF - DR3 differences need, with the calibrated CF
   error-model shape (s(G, crowd), wing fw/w) and the reference catalogue's own quoted covariance; same mixture
   likelihood as the HST calibration. Mean field removed per ring: offsets per G bin + constant vT, vR (rc_common).
   The same code is run on CF - HST (mutual matches) to check that it reproduces K_HST.
B2 HST like-for-like: HST sigma_R, sigma_T with the CF ring estimator (cf_dr4.ring_loglike, K = 1, no wing) on
   (a) all HST hq members in the ring (random subsample <= 40k), (b) HST stars matched to CF; each with depth term on
   and off; (c) CF on the same matched stars with K = K_HST(band) and, as a sensitivity case only, K = K_AGIS(600-900")
   from B1 (DR3 quoted errors are too small in the crowded field to calibrate K: B1 gives K_DR3 = 1.0-1.6); (d) HST quoted-error
   terciles at fixed magnitude (f625w 17.5-19.5).
B3 same-star MUSE: HST catalogue stars with selection_hq_pm_and_los, matched to CF, r < 100": sigma_LOS (ML with
   vlos_err) / (4.74 sigma_PM) for CF and HST PMs of the identical stars.

Outputs: results/dr4/cf/rc_dispersion.json.
Usage: VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=src:bin/dr4 python bin/dr4/rc_dispersion.py --procs 4
"""

from __future__ import annotations

import argparse
import json
import time
from multiprocessing import Pool

import numpy as np
from astropy.table import Table
from scipy.optimize import minimize, minimize_scalar

import rc_common as rc
from cf_rings import MU_SYS, fit, prepare, ring_data
from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.paths import project_root, raw_dir

OUT = project_root() / "results" / "dr4" / "cf"
GB = [12.0, 16.0, 17.0, 18.0, 18.75, 19.5]
K_BANDS = {"0-150": (0, 150), "150-225": (150, 225), "225-300": (225, 300), "300-380": (300, 380),
           "380-460": (380, 460), "460-600": (460, 600), "600-900": (600, 900)}
B2_RINGS = [(30, 90), (90, 150), (150, 225), (225, 300)]
CAL = json.loads((OUT / "calibration.json").read_text())
MODEL = cf.ErrorModel(np.array(CAL["shape"]["s_nodes"]), CAL["shape"]["beta"], CAL["shape"]["fw"], CAL["shape"]["w"])
G = {}


def gbin(g):
    return np.clip(np.digitize(g, GB[1:-1]), 0, len(GB) - 2)


def _g2(da, dd, caa, cdd, cad):
    return cf._gauss2_logpdf(da, dd, caa, cdd, cad)


def k_fit(D, sel, s, f_out=1e-3, out_sd=5.0):
    """ML K for the mixture: core (1 - fw - f_out) N(0, K^2 s^2 C_CF + C_ref) + fw N(0, w^2 K^2 s^2 C_CF + C_ref)
    + f_out N(0, out_sd^2 I). D carries residual differences (mean field removed) and separate CF/ref covariances."""
    da, dd = D["ra"][sel], D["rd"][sel]
    s2 = s[sel] ** 2
    c1 = (s2 * D["cf_caa"][sel], s2 * D["cf_cdd"][sel], s2 * D["cf_cad"][sel])
    r1 = (D["ref_caa"][sel], D["ref_cdd"][sel], D["ref_cad"][sel])
    fw, w = MODEL.fw, MODEL.w

    def nll(lk):
        K2 = np.exp(2 * lk)
        t = [np.log1p(-fw - f_out) + _g2(da, dd, K2 * c1[0] + r1[0], K2 * c1[1] + r1[1], K2 * c1[2] + r1[2]),
             np.log(fw) + _g2(da, dd, w * w * K2 * c1[0] + r1[0], w * w * K2 * c1[1] + r1[1], w * w * K2 * c1[2] + r1[2]),
             np.log(f_out) + _g2(da, dd, out_sd ** 2, out_sd ** 2, 0.0)]
        return -np.sum(np.logaddexp.reduce(np.vstack(t), axis=0))
    r = minimize_scalar(nll, bounds=(np.log(0.5), np.log(2.0)), method="bounded", options={"xatol": 1e-6})
    h = 1e-3
    curv = (nll(r.x + h) - 2 * nll(r.x) + nll(r.x - h)) / h ** 2
    K = float(np.exp(r.x))
    fref = float(np.median((r1[0] + r1[1]) / (K * K * (c1[0] + c1[1]) + r1[0] + r1[1])))
    return {"K": K, "K_err": float(K / np.sqrt(curv)) if curv > 0 else None, "n": int(sel.sum()), "f_ref_var": fref}


def residuals(D, ring):
    """Per-ring mean-field removal: offsets per G bin + vT + vR (GLS, 4-sigma clip). Returns residual vectors."""
    r = np.hypot(D["x"], D["y"]); sel = (r >= ring[0]) & (r < ring[1])
    idx = np.flatnonzero(sel)
    th, _ = rc.gls(D, ["vT", "vR"], idx=idx, groups=gbin(D["g"]), ngroups=len(GB) - 1)
    A = rc.design_g(D["x"][idx], D["y"][idx], ["vT", "vR"], gbin(D["g"])[idx], len(GB) - 1)
    m = np.einsum("nip,p->ni", A, th)
    ra = np.full(len(r), np.nan); rd = np.full(len(r), np.nan)
    ra[idx] = D["a"][idx] - m[:, 0]; rd[idx] = D["d"][idx] - m[:, 1]
    return ra, rd, sel


def b1(C, refs, s_cal):
    out = {}
    for name, (R, rad) in refs.items():
        ic, ir, _, _ = rc.mutual_match(C, R, rad)
        D = rc.diff(C, R, ic, ir)
        D["cf_caa"] = C["ea"][ic] ** 2; D["cf_cdd"] = C["ed"][ic] ** 2; D["cf_cad"] = C["rho"][ic] * C["ea"][ic] * C["ed"][ic]
        D["ref_caa"] = R["ea"][ir] ** 2; D["ref_cdd"] = R["ed"][ir] ** 2
        D["ref_cad"] = R["rho"][ir] * R["ea"][ir] * R["ed"][ir]
        s = s_cal[ic]
        res = {}
        for band, ring in K_BANDS.items():
            ra, rd, sel = residuals(D, ring)
            if sel.sum() < 100:
                continue
            D["ra"], D["rd"] = ra, rd
            row = {"all": k_fit(D, sel, s)}
            for k in range(len(GB) - 1):
                m = sel & (gbin(D["g"]) == k)
                if m.sum() >= 100:
                    row[f"G{GB[k]}-{GB[k + 1]}"] = k_fit(D, m, s)
            res[band] = row
            print(f"B1 {name} {band}: K {row['all']['K']:.3f}+-{row['all']['K_err']:.3f} N {row['all']['n']}"
                  f" f_ref {row['all']['f_ref_var']:.2f}  (K_HST {CAL['K_HST'].get(band, [np.nan])[0]:.3f})", flush=True)
        out[name] = res
    return out


# ------------------------------------------------------------------------- B2 / B3 ---------------------------------
def rdata(x, y, a, d, ea, ed, rho, depth_on):
    phi = np.arctan2(x, y); r = np.hypot(x, y)
    dv = np.interp(r, G["rr"], G["dv"]) if depth_on else np.zeros(len(x))
    mu_hat = np.array(MU_SYS) / np.hypot(*MU_SYS)
    return cf.RingData(a, d, np.sin(phi), np.cos(phi), ea ** 2, ed ** 2, rho * ea * ed, dv, mu_hat,
                       a + MU_SYS[0], d + MU_SYS[1])


def init():
    S, cal, model = prepare()
    G["S"] = S
    o = np.argsort(S["r"]); G["rr"] = S["r"][o]; G["dv"] = S["depth_var"][o]
    H = rc.load_hst(hq=True)
    G["H"] = H
    C = rc.load_cf()
    ic, ih, _, _ = rc.mutual_match(C, H, 0.04)
    G["ic"], G["ih"] = ic, ih
    h = Table.read(raw_dir() / "omegacat_vi_kinematics" / "catalog_and_selections.fits")
    ok = np.isfinite(np.asarray(h["pmra_corrected"], float)) & np.isfinite(np.asarray(h["RA"], float)) \
        & (np.asarray(h["selection_hq_astrometry"], float) > 0)
    h = h[ok]
    G["vlos"] = np.asarray(h["vlos"], float); G["vlos_err"] = np.asarray(h["vlos_err"], float)
    G["pm_los"] = np.asarray(h["selection_hq_pm_and_los"], float) > 0
    G["eterr"] = np.sqrt(0.5 * (H["ea"] ** 2 + H["ed"] ** 2))


def b2_task(spec):
    H, S = G["H"], G["S"]
    lo, hi = spec["ring"]
    r = np.hypot(H["x"], H["y"])
    if spec["sample"] in ("hst_all", "hst_tercile"):
        m = (r >= lo) & (r < hi) & H["member"]
        if spec["sample"] == "hst_tercile":
            m &= (H["g"] >= 17.5) & (H["g"] < 19.5)
            q = np.nanpercentile(G["eterr"][m], [0, 33.3, 66.7, 100])
            k = spec["tercile"]
            m &= (G["eterr"] >= q[k]) & (G["eterr"] <= q[k + 1])
        idx = np.flatnonzero(m)
        if len(idx) > 40000:
            idx = np.sort(np.random.default_rng(0).choice(idx, 40000, replace=False))
        rd = rdata(H["x"][idx], H["y"][idx], H["a"][idx], H["d"][idx], H["ea"][idx], H["ed"][idx],
                   np.zeros(len(idx)), spec["depth"])
        o = fit(rd, 0.0, 3.0, 0.0, True, offset=False)
        o["median_err"] = float(np.median(G["eterr"][idx]))
    else:
        ic, ih = G["ic"], G["ih"]
        rr = np.hypot(H["x"][ih], H["y"][ih])
        sel = (rr >= lo) & (rr < hi)
        ic, ih = ic[sel], ih[sel]
        o_ = np.argsort(ic); ic, ih = ic[o_], ih[o_]
        if spec["sample"] == "hst_matched":
            rd = rdata(S["x"][ic], S["y"][ic], H["a"][ih], H["d"][ih], H["ea"][ih], H["ed"][ih], np.zeros(len(ih)),
                       spec["depth"])
            o = fit(rd, 0.0, 3.0, 0.0, True, offset=False)
        else:   # CF on the matched stars, K fixed
            m = np.zeros(len(S["r"]), bool); m[ic] = True
            rd = ring_data(S, m, S["s_cal"], kfix=spec["K"])
            if not spec["depth"]:
                rd.depth_var[:] = 0.0
            p2 = {b: 0.5 * (v[0] + v[2]) for b, v in CAL["p2"].items()}
            band = "0-150" if hi <= 150 else "150-225" if hi <= 225 else "225-300"
            o = fit(rd, MODEL.fw, MODEL.w, p2[band], True)
    print(f"B2 {spec} N {o['n']} sR {o['sigma_r']:.4f}+-{o['sigma_r_err']:.4f} sT {o['sigma_t']:.4f}+-"
          f"{o['sigma_t_err']:.4f}", flush=True)
    return dict(spec, **{k: o[k] for k in ("n", "sigma_r", "sigma_r_err", "sigma_t", "sigma_t_err", "f_field",
                                            "mean_t", "hess_min_eig")}, **({"median_err": o["median_err"]}
                                                                         if "median_err" in o else {}))


def sig1d(v, e):
    """ML mean and dispersion of v with errors e (5-sigma clip, iterated)."""
    keep = np.isfinite(v) & np.isfinite(e)
    for _ in range(5):
        f = lambda p: np.sum(0.5 * (v[keep] - p[0]) ** 2 / (p[1] ** 2 + e[keep] ** 2) + 0.5 * np.log(p[1] ** 2 + e[keep] ** 2))
        r = minimize(f, [np.median(v[keep]), np.std(v[keep])], method="Nelder-Mead")
        new = np.isfinite(v) & (np.abs(v - r.x[0]) < 5 * np.sqrt(r.x[1] ** 2 + e ** 2))
        if np.array_equal(new, keep):
            break
        keep = new
    h = 1e-3 * abs(r.x[1]); x0 = r.x.copy()
    fpp = (f(x0 + [0, h]) - 2 * f(x0) + f(x0 - [0, h])) / h ** 2
    return float(r.x[0]), abs(float(r.x[1])), float(1 / np.sqrt(fpp)), int(keep.sum())


def b3(K_by_band):
    H, S = G["H"], G["S"]
    ic, ih = G["ic"], G["ih"]
    out = []
    for lo, hi in ((0, 50), (50, 100), (0, 100)):
        rr = np.hypot(H["x"][ih], H["y"][ih])
        sel = (rr >= lo) & (rr < hi) & G["pm_los"][ih] & np.isfinite(G["vlos"][ih])
        a, b = ic[sel], ih[sel]
        o_ = np.argsort(a); a, b = a[o_], b[o_]
        mu, sl, sle, nl = sig1d(G["vlos"][b], G["vlos_err"][b])
        rd = rdata(S["x"][a], S["y"][a], H["a"][b], H["d"][b], H["ea"][b], H["ed"][b], np.zeros(len(b)), True)
        oh = fit(rd, 0.0, 3.0, 0.0, True, offset=False)
        m = np.zeros(len(S["r"]), bool); m[a] = True
        p2 = {k: 0.5 * (v[0] + v[2]) for k, v in CAL["p2"].items()}
        row = {"lo": lo, "hi": hi, "n": int(len(a)), "sigma_los": [sl, sle, nl], "hst": [oh["sigma_r"], oh["sigma_r_err"],
                                                                                        oh["sigma_t"], oh["sigma_t_err"]]}
        for tag, K in K_by_band.items():
            oc = fit(ring_data(S, m, S["s_cal"], kfix=K), MODEL.fw, MODEL.w, p2["0-150"], True)
            row["cf_" + tag] = [oc["sigma_r"], oc["sigma_r_err"], oc["sigma_t"], oc["sigma_t_err"], K]
        for tag in [k for k in row if k == "hst" or k.startswith("cf_")]:
            sr, ser, st, ste = row[tag][:4]
            spm = np.sqrt(0.5 * (sr ** 2 + st ** 2)); spe = np.sqrt((sr * ser) ** 2 + (st * ste) ** 2) / (2 * spm)
            D = sl / (4.740470446 * spm); De = D * np.hypot(sle / sl, spe / spm)
            row[tag + "_Dkin"] = [float(D), float(De), float(spm)]
        out.append(row)
        print("B3", {k: (np.round(v, 4).tolist() if isinstance(v, list) else v) for k, v in row.items()}, flush=True)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args(argv)
    t0 = time.time()
    init()
    S = G["S"]
    C = rc.load_cf()
    assert np.array_equal(C["source_id"], S["source_id"])
    refs = {"AGIS": (rc.load_agis("dr4"), 0.15), "DR3": (rc.load_dr3(), 0.15), "HST": (G["H"], 0.04)}
    res = {"B1": b1(C, refs, S["s_cal"])}
    Kh = CAL["K_HST"]
    K_agis = res["B1"]["AGIS"].get("300-380", {}).get("all", {}).get("K")
    K_out = res["B1"]["AGIS"].get("600-900", {}).get("all", {}).get("K")
    specs = []
    for ring in B2_RINGS:
        band = "0-150" if ring[1] <= 150 else "150-225" if ring[1] <= 225 else "225-300"
        for depth in (False, True):
            specs.append({"sample": "hst_all", "ring": ring, "depth": depth})
            specs.append({"sample": "hst_matched", "ring": ring, "depth": depth})
        specs.append({"sample": "cf_matched", "ring": ring, "depth": True, "K": Kh[band][0], "K_tag": "K_HST"})
        if K_out is not None:   # sensitivity: K from CF - AGIS at 600-900" applied inside (not adopted)
            specs.append({"sample": "cf_matched", "ring": ring, "depth": True, "K": K_out, "K_tag": "K_AGIS_out"})
        for t in range(3):
            specs.append({"sample": "hst_tercile", "ring": ring, "depth": False, "tercile": t})
    with Pool(a.procs, initializer=init) as pool:
        res["B2"] = pool.map(b2_task, specs, chunksize=1)
    res["B3"] = b3({"K_HST": Kh["0-150"][0], **({"K_AGIS_out": K_out} if K_out else {})})
    res["K_AGIS_300_380"] = K_agis
    res["seconds"] = round(time.time() - t0)
    (OUT / "rc_dispersion.json").write_text(json.dumps(res, indent=1, default=float))
    print(f"done in {res['seconds']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
