"""CF proper-motion dispersion rings with the HST-calibrated error model (plan v2 steps 4, 5, 7:
docs/PLAN_2026-12-16_sif_cf_kinematics.md). Needs bin/dr4/cf_calibrate.py outputs.

Fits per ring (cf_dr4.ring_loglike): sigma_R, sigma_T, mean_R, mean_T, error amplitude K, field fraction, free 2-D
Gaussian field in absolute PM, constant frame offset. Variants:
  raw    quoted CF errors (s = 1, no wing, K = 1): the reference
  cal    calibrated shape s(G, crowding) + core/wing + p^2, K FREE (primary)
  calK   as cal with K fixed to the parallax-transfer prediction K_plx(ring) x R (R = K_HST / K_plx at 150-380")
  cal0   as cal with p^2 = 0
Same-star validation at 225-300" and 300-380": CF (cal) vs HST hq on identical stars (HST: quoted errors, K = 1).
Target rings: 300-380, 380-460, 460-600" (CF stars not within 0.15" of a Q_DR4 AGIS star) and G < 18 / 18-19.5 at
380-460".
Optimiser: Nelder-Mead from 3 starts, trust-region polish, numerical Hessian (must be positive definite) -> errors.
Outputs: results/dr4/cf/rings.json, plots/cf_rings.png.
Usage: PYTHONPATH=src python bin/dr4/cf_rings.py   (1 core, ~10-20 min)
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

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as DIST, OCEN_RA, OCEN_VSYS_KMS
from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.kinematics.outer_gaia import _composite_tracer
from ocen_dm.kinematics.perspective import depth_dispersion, systemic_pm_field, systemic_velocity_vector
from ocen_dm.paths import processed_dir, project_root

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from cf_calibrate import hst_table  # noqa: E402

OUT = project_root() / "results" / "dr4" / "cf"
MU_SYS = tuple(json.loads((project_root() / "results" / "dr4" / "bridge_rings.json").read_text())["B"]["mu_sys"])
NAMES = cf.PARAMS


def prepare():
    S = dict(np.load(processed_dir() / "dr4" / "cf_sample.npz"))
    cal = json.loads((OUT / "calibration.json").read_text())
    sh = cal["shape"]
    model = cf.ErrorModel(np.array(sh["s_nodes"]), sh["beta"], sh["fw"], sh["w"])
    ra, dec = cf.tangent_to_radec(S["x"], S["y"])
    v0 = systemic_velocity_vector(OCEN_RA, OCEN_DEC, MU_SYS[0], MU_SYS[1], OCEN_VSYS_KMS, DIST)
    fa, fd = systemic_pm_field(ra, dec, v0, DIST)
    S["ra_res"], S["dec_res"] = S["pmra"] - fa, S["pmdec"] - fd
    S["r"] = np.hypot(S["x"], S["y"]); S["phi"] = np.arctan2(S["x"], S["y"])
    tr = _composite_tracer(DIST)
    rr = np.linspace(0, 700, 141)
    dsd = depth_dispersion(tr, rr * DIST * 1e3 / 206264.806, float(np.hypot(*MU_SYS)), DIST)
    S["depth_var"] = np.interp(S["r"], rr, dsd) ** 2
    S["s_cal"] = model.scale(S["g"], S["crowd"])
    return S, cal, model


def ring_data(S, m, s_scale, kfix=1.0, pm=None, err=None):
    """RingData for stars m. s_scale multiplies the quoted errors (calibrated shape, or 1 for raw)."""
    a, d = (S["ra_res"][m], S["dec_res"][m]) if pm is None else pm
    ea, ed, rho = (S["ea"][m], S["ed"][m], S["rho_ad"][m]) if err is None else err
    s2 = (np.broadcast_to(s_scale, S["r"].shape)[m] * kfix) ** 2
    phi = S["phi"][m]
    mu_hat = np.array(MU_SYS) / np.hypot(*MU_SYS)
    return cf.RingData(a, d, np.sin(phi), np.cos(phi), s2 * ea ** 2, s2 * ed ** 2, s2 * rho * ea * ed,
                       S["depth_var"][m], mu_hat, a + MU_SYS[0], d + MU_SYS[1])


def num_hess(f, x, eps):
    n = len(x); H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            ei = np.zeros(n); ej = np.zeros(n); ei[i] = eps[i]; ej[j] = eps[j]
            H[i, j] = H[j, i] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * eps[i] * eps[j])
    return H


def fit(rd, fw, w, p2, fix_K, starts=((0.5, 0.45), (0.4, 0.4), (0.6, 0.55)), offset=True):
    free = np.ones(13, bool)
    if fix_K:
        free[4] = False
    if not offset:
        free[11:] = False

    def full(q):
        p = np.zeros(13); p[free] = q; return p

    f = lambda q: -cf.ring_loglike(full(q), rd, fw, w, p2, fix_K=fix_K)
    best = None
    for sr0, st0 in starts:
        p0 = np.array([sr0, st0, 0.0, -0.2, 0.0, 0.03, 0.0, 0.0, np.log(3.0), np.log(2.5), 0.0, 0.0, 0.0])
        r = minimize(f, p0[free], method="Nelder-Mead",
                     options={"maxiter": 60000, "maxfev": 60000, "xatol": 1e-6, "fatol": 1e-6, "adaptive": True})
        if best is None or r.fun < best.fun:
            best = r
    pol = minimize(f, best.x, method="trust-constr", options={"gtol": 1e-6, "maxiter": 3000})
    x = pol.x if pol.fun <= best.fun + 1e-9 else best.x
    eps = np.full(len(x), 1e-3)
    H = num_hess(f, x, eps)
    ev = np.linalg.eigvalsh(H) if np.all(np.isfinite(H)) else np.array([np.nan])   # non-finite -> reported, no errors
    cov = np.linalg.inv(H) if np.nanmin(ev) > 0 else np.full_like(H, np.nan)
    p = full(x); sd = np.zeros(13); sd[free] = np.sqrt(np.clip(np.diag(cov), 0, None))
    names = np.array(NAMES)
    out = {n: float(v) for n, v in zip(names, p)}
    out.update({n + "_err": float(v) for n, v in zip(names, sd)})
    out["K"] = float(np.exp(p[4])) if not fix_K else None
    out["K_err"] = float(np.exp(p[4]) * sd[4]) if not fix_K else None
    out.update({"n": int(len(rd.a)), "nll": float(f(x)), "hess_min_eig": float(ev.min()),
                "grad_norm": float(np.linalg.norm(pol.grad)) if hasattr(pol, "grad") else None,
                "corr_sr_K": float(cov[0, 4] / np.sqrt(cov[0, 0] * cov[4, 4])) if not fix_K and ev.min() > 0 else None,
                "corr_st_K": float(cov[1, 4] / np.sqrt(cov[1, 1] * cov[4, 4])) if not fix_K and ev.min() > 0 else None})
    return out


def show(tag, o):
    k = "" if o["K"] is None else f" K {o['K']:.3f}+-{o['K_err']:.3f}"
    print(f"{tag:34s} N {o['n']:6d}  sR {o['sigma_r']:.3f}+-{o['sigma_r_err']:.3f}  sT {o['sigma_t']:.3f}+-{o['sigma_t_err']:.3f}"
          f"  mT {o['mean_t']:+.3f}{k}  f {o['f_field']:.3f}  hess_min {o['hess_min_eig']:.2g}", flush=True)


def main() -> int:
    t0 = time.time()
    S, cal, model = prepare()
    p2 = {b: 0.5 * (v[0] + v[2]) for b, v in cal["p2"].items()}
    R = np.mean([cal["K_HST"][b][0] / cal["K_plx"][b][0] for b in ("150-225", "225-300", "300-380")])
    res = {"mu_sys": MU_SYS, "p2": p2, "R_pm_over_plx": float(R), "model": cal["shape"], "rings": {}, "same_star": {}}
    keep = ~S["in_agis"].astype(bool)

    # --- same-star validation
    h, hx, hy = hst_table()
    hq = np.asarray(h["selection_hq_astrometry"], float) > 0
    i_cf, i_h, _ = cf.match_hst(S["x"], S["y"], hx[hq], hy[hq], radius=0.04)
    hh = h[hq][i_h]
    for lo, hi in ((225, 300), (300, 380)):
        sel = (S["r"][i_cf] >= lo) & (S["r"][i_cf] < hi)
        idx = i_cf[sel]; hs = hh[sel]
        m = np.zeros(len(S["r"]), bool); m[idx] = True
        order = np.argsort(idx)                     # RingData uses S order of m; align HST rows to it
        idx, hs = idx[order], hs[order]
        o_cf = fit(ring_data(S, m, S["s_cal"]), model.fw, model.w, p2[f"{lo}-{hi}"], False)
        pmh = (np.asarray(hs["pmra_corrected"], float), np.asarray(hs["pmdec_corrected"], float))
        erh = (np.asarray(hs["pmra_corrected_err"], float), np.asarray(hs["pmdec_corrected_err"], float), np.zeros(len(hs)))
        o_h = fit(ring_data(S, m, 1.0, pm=pmh, err=erh), 0.0, 3.0, 0.0, True, offset=False)
        res["same_star"][f"{lo}-{hi}"] = {"cf": o_cf, "hst": o_h}
        show(f"same-star CF  {lo}-{hi}", o_cf); show(f"same-star HST {lo}-{hi}", o_h)

    # --- target rings
    rings = {"300-380": (300, 380, 0, 30), "380-460": (380, 460, 0, 30), "460-600": (460, 600, 0, 30),
             "380-460 G<18": (380, 460, 0, 18), "380-460 G18-19.5": (380, 460, 18, 30)}
    for name, (lo, hi, g1, g2) in rings.items():
        m = keep & (S["r"] >= lo) & (S["r"] < hi) & (S["g"] >= g1) & (S["g"] < g2)
        pb = p2["300-380"] if lo >= 300 else p2[f"{lo}-{hi}"]
        out = {}
        out["cal"] = fit(ring_data(S, m, S["s_cal"]), model.fw, model.w, pb, False)
        show(f"{name} cal (K free)", out["cal"])
        if " G" not in name:
            out["raw"] = fit(ring_data(S, m, 1.0), 0.0, 3.0, 0.0, True)
            show(f"{name} raw quoted errors", out["raw"])
            kp = cal["K_plx"][f"{lo}-{hi}"][0] * R
            out["calK"] = fit(ring_data(S, m, S["s_cal"], kfix=kp), model.fw, model.w, pb, True)
            out["calK"]["K_fixed"] = float(kp)
            show(f"{name} cal K=Kplx*R={kp:.3f}", out["calK"])
            out["cal0"] = fit(ring_data(S, m, S["s_cal"]), model.fw, model.w, 0.0, False)
            show(f"{name} cal p2=0", out["cal0"])
        res["rings"][name] = out
    res["seconds"] = round(time.time() - t0)
    (OUT / "rings.json").write_text(json.dumps(res, indent=1))

    # --- plot: CF vs AGIS vs HST profiles
    ag = Table.read(project_root() / "results" / "dr4" / "profile_dr4.ecsv"); ag = ag[ag["r_lower"] < 700]
    hs = Table.read(processed_dir() / "kinematics" / "ocen_pm_dispersion_hst_ours.ecsv"); hs = hs[hs["r_lower"] > 150]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    for k, comp in enumerate(("r", "t")):
        a = ax[k]
        a.errorbar(hs["r_median"], hs[f"sigma_pm{comp}"], hs[f"sigma_pm{comp}_err"], fmt="s", color="0.4", ms=4, label="HST (ours)")
        a.errorbar(ag["r_median"], ag[f"sigma_pm{comp}"], ag[f"sigma_pm{comp}_err"], fmt="o", color="C0", label="Gaia DR4 AGIS (adopted)")
        for j, (name, (lo, hi, g1, g2)) in enumerate(list(rings.items())[:3]):
            for var, col, dx in (("cal", "C3", 0), ("raw", "C2", 6), ("calK", "C1", -6)):
                o = res["rings"][name][var]
                a.errorbar(0.5 * (lo + hi) + dx, o[f"sigma_{comp}"], o[f"sigma_{comp}_err"], fmt="D", color=col,
                           label={"cal": "CF calibrated, K free", "raw": "CF quoted errors", "calK": "CF K from parallax"}[var] if j == 0 else None)
        for name, ss in res["same_star"].items():
            lo, hi = map(float, name.split("-"))
            a.errorbar(0.5 * (lo + hi) - 3, ss["cf"][f"sigma_{comp}"], ss["cf"][f"sigma_{comp}_err"], fmt="^", mfc="none", color="C3",
                       label="same stars: CF" if name == "225-300" else None)
            a.errorbar(0.5 * (lo + hi) + 3, ss["hst"][f"sigma_{comp}"], ss["hst"][f"sigma_{comp}_err"], fmt="v", mfc="none", color="k",
                       label="same stars: HST" if name == "225-300" else None)
        a.set_xlabel("R [arcsec]"); a.set_title(f"sigma_{comp.upper()}"); a.set_xlim(150, 650)
    ax[0].set_ylabel("PM dispersion [mas/yr]"); ax[0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "cf_rings.png", dpi=110)
    print(f"done in {res['seconds']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
