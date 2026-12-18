"""Gaia DR4 crowded-field (CF) kinematic profiles compared with HST (oMEGACat), MUSE and standard Gaia DR4 (AGIS).
Plan: JOURNAL 2026-12-18 "CF comparison" (user-approved).

1. CF rings 0-600" with the error amplitude FIXED (K_HST inside 380", K_plx x R beyond; same rule and rings as
   bin/dr4/cf_rotation.py, CF stars within 0.15" of a Q_DR4 AGIS star excluded). Full-ring fits are read from
   results/dr4/cf/rotation.json; errors here come from a leave-one-quadrant jackknife (4 x 90 deg position-angle
   sectors): var = (n-1)/n sum (theta_i - theta_bar)^2.
2. Figure: rotation (-mean_T), sigma_R, sigma_T, sigma_T/sigma_R vs R in km/s (D = OCEN_DISTANCE_KPC), with HST
   (ours; oMEGACat VI), oMEGACat II Table 10 rotation, Gaia DR4 AGIS rings, MUSE LOS rotation x cot i (i from Table 10
   vs MUSE, tan i = 0.947) ; residual rows CF - reference (interpolated to the CF radius) in units of combined error.
3. MUSE dispersion: kinematic distance D_kin = sigma_LOS / (4.74 sigma_1D,PM), sigma_1D = sqrt((sR^2 + sT^2)/2),
   for CF and HST(ours) per MUSE-overlap ring. CF drifting while HST stays flat -> radius-dependent CF bias.
4. Same stars: CF - HST and CF - AGIS mean dR, dT (rotation.json) and same-star sigma (diag_samestar.json).
Outputs: results/dr4/cf/compare.json, plots/cf_compare.png, plots/cf_compare_samestar.png.
Usage: VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=src python bin/dr4/cf_compare.py [--procs 5]   (~5 min on 5 cores)
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DISTANCE_KPC as D
from ocen_dm.paths import processed_dir, project_root

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from cf_rings import OUT, fit, prepare, ring_data  # noqa: E402
from cf_rotation import BAND_MID, EDGES, T10  # noqa: E402

KV = 4.74047 * D           # km/s per mas/yr
COT_I = 1.0 / 0.947        # Table 10 vs MUSE (JOURNAL 2026-12-16)
KEYS = ("mean_t", "mean_r", "sigma_r", "sigma_t")
G = {}


def ring_setup(cal):
    p2 = {b: 0.5 * (v[0] + v[2]) for b, v in cal["p2"].items()}
    R = np.mean([cal["K_HST"][b][0] / cal["K_plx"][b][0] for b in ("150-225", "225-300", "300-380")])
    kx = np.array(list(BAND_MID.values())); ky = np.array([cal["K_HST"][b][0] for b in BAND_MID])
    out = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        rm = 0.5 * (lo + hi)
        K = float(np.interp(rm, kx, ky)) if hi <= 380 else cal["K_plx"]["380-460" if hi <= 460 else "460-600"][0] * R
        band = "0-150" if hi <= 150 else "150-225" if hi <= 225 else "225-300" if hi <= 300 else "300-380"
        out.append((lo, hi, K, p2[band]))
    return out


def jk_task(args):
    lo, hi, K, p2, q, sg = args
    S, model = G["S"], G["model"]
    pa = np.degrees(S["phi"]) % 360
    m = G["keep"] & (S["r"] >= lo) & (S["r"] < hi) & ~((pa >= 90 * q) & (pa < 90 * (q + 1)))
    o = fit(ring_data(S, m, S["s_cal"], kfix=K), model.fw, model.w, p2, True, starts=((sg, 0.9 * sg),))
    return lo, q, {k: o[k] for k in KEYS}


def run_jackknife(procs):
    S, cal, model = prepare()
    G.update(S=S, model=model, keep=~S["in_agis"].astype(bool))
    full = {o["lo"]: o for o in json.loads((OUT / "rotation.json").read_text())["rings"]}
    tasks = [(lo, hi, K, p2, q, max(full[lo]["sigma_r"], 0.3)) for lo, hi, K, p2 in ring_setup(cal) for q in range(4)]
    with mp.get_context("fork").Pool(procs) as pool:
        res = pool.map(jk_task, tasks)
    rings = []
    for lo, hi, K, _ in ring_setup(cal):
        th = np.array([[r[k] for k in KEYS] for (l, q, r) in sorted((x for x in res if x[0] == lo), key=lambda x: x[1])])
        err = np.sqrt(3 / 4 * np.sum((th - th.mean(0)) ** 2, 0))
        o = {k: full[lo][k] for k in KEYS} | {k + "_jk": float(e) for k, e in zip(KEYS, err)}
        o.update(lo=lo, hi=hi, r_med=full[lo]["r_med"], n=full[lo]["n"], K_fixed=K, jk=th.tolist())
        rings.append(o)
        print(f"{lo:3.0f}-{hi:3.0f} N {o['n']:6d}  " + "  ".join(f"{k} {o[k]:+.3f}+-{o[k + '_jk']:.3f}" for k in KEYS),
              flush=True)
    return rings


def interp_ref(r, rr, v, e):
    """Reference profile value and error at radius r (linear in r); NaN outside its range."""
    if r < rr.min() or r > rr.max():
        return np.nan, np.nan
    return float(np.interp(r, rr, v)), float(np.interp(r, rr, e))


def main() -> int:
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=5); ap.add_argument("--replot", action="store_true")
    a = ap.parse_args()
    fj = OUT / "compare.json"
    if a.replot:
        res = json.loads(fj.read_text())
    else:
        res = {"rings": run_jackknife(a.procs), "D_kpc": D, "cot_i": COT_I}
    rot = json.loads((OUT / "rotation.json").read_text())
    rr = res["rings"]
    r = np.array([o["r_med"] for o in rr])
    cfv = {k: np.array([o[k] for o in rr]) * KV for k in KEYS}
    cfe = {k: np.array([o[k + "_jk"] for o in rr]) * KV for k in KEYS}
    an = cfv["sigma_t"] / cfv["sigma_r"]; ane = an * np.hypot(cfe["sigma_t"] / cfv["sigma_t"], cfe["sigma_r"] / cfv["sigma_r"])

    # references (mas/yr -> km/s)
    kin = processed_dir() / "kinematics"
    h = Table.read(kin / "ocen_pm_dispersion_hst_ours.ecsv")
    hr = np.asarray(h["r_median"], float)
    H = {"sigma_r": (np.asarray(h["sigma_pmr"]) * KV, np.asarray(h["sigma_pmr_err"]) * KV),
         "sigma_t": (np.asarray(h["sigma_pmt"]) * KV, np.asarray(h["sigma_pmt_err"]) * KV)}
    vr = Table.read(kin / "omegacat_vi_pm_radial.ecsv"); vt = Table.read(kin / "omegacat_vi_pm_tangential.ecsv")
    vir = np.asarray(vr["r_median"], float)
    VI = {"sigma_r": (np.asarray(vr["sigma_pmr"]) * KV, 0.5 * (np.asarray(vr["sigma_pmr_err_lo"]) + np.asarray(vr["sigma_pmr_err_hi"])) * KV),
          "sigma_t": (np.asarray(vt["sigma_pmt"]) * KV, 0.5 * (np.asarray(vt["sigma_pmt_err_lo"]) + np.asarray(vt["sigma_pmt_err_hi"])) * KV)}
    g = Table.read(project_root() / "results" / "dr4" / "profile_dr4.ecsv"); g = g[g["r_lower"] < 1000]
    gr = np.asarray(g["r_median"], float)
    GA = {"sigma_r": (np.asarray(g["sigma_pmr"]) * KV, np.asarray(g["sigma_pmr_err"]) * KV),
          "sigma_t": (np.asarray(g["sigma_pmt"]) * KV, np.asarray(g["sigma_pmt_err"]) * KV),
          # AGIS mean_T error not stored: sigma_T / sqrt(N) (ring members)
          "rot": (-np.asarray(g["mean_pmt"]) * KV, np.asarray(g["sigma_pmt"]) / np.sqrt(np.asarray(g["n_cluster"])) * KV)}
    T = {"rot": (T10[:, 3] * KV, T10[:, 4] * KV)}
    mr = Table.read(kin / "omegacat_vi_los_rotation.ecsv"); mrr = np.asarray(mr["r_median"], float)
    MU = {"rot": (np.asarray(mr["v_rot"]) * COT_I, 0.5 * (np.asarray(mr["v_rot_err_lo"]) + np.asarray(mr["v_rot_err_hi"])) * COT_I)}
    md = Table.read(kin / "omegacat_vi_los_dispersion.ecsv"); mdr = np.asarray(md["r_median"], float)
    sl = np.asarray(md["sigma_los"], float); sle = 0.5 * (np.asarray(md["sigma_los_err_lo"]) + np.asarray(md["sigma_los_err_hi"]))

    # residuals CF - reference
    resid = {}
    for qn, cv, ce, refs in (("rot", -cfv["mean_t"], cfe["mean_t"], (("T10", T10[:, 2], *T["rot"]), ("AGIS", gr, *GA["rot"]),
                                                                       ("MUSE x cot i", mrr, *MU["rot"]))),
                             ("sigma_r", cfv["sigma_r"], cfe["sigma_r"], (("HST ours", hr, *H["sigma_r"]), ("oMEGACat VI", vir, *VI["sigma_r"]),
                                                                          ("AGIS", gr, *GA["sigma_r"]))),
                             ("sigma_t", cfv["sigma_t"], cfe["sigma_t"], (("HST ours", hr, *H["sigma_t"]), ("oMEGACat VI", vir, *VI["sigma_t"]),
                                                                          ("AGIS", gr, *GA["sigma_t"])))):
        resid[qn] = {}
        for nm, xr, v, e in refs:
            o = np.argsort(xr); xr, v, e = xr[o], v[o], e[o]
            if nm == "MUSE x cot i":   # MUSE bins are narrow: average bins inside each CF ring
                ref = []
                for oo in rr:
                    k = (xr >= oo["lo"]) & (xr < oo["hi"])
                    if k.sum() == 0:
                        ref.append((np.nan, np.nan)); continue
                    w = 1 / e[k] ** 2; ref.append((float(np.sum(w * v[k]) / w.sum()), float(1 / np.sqrt(w.sum()))))
            else:
                ref = [interp_ref(x, xr, v, e) for x in r]
            rv, re_ = np.array(ref).T
            resid[qn][nm] = {"ref": rv.tolist(), "ref_err": re_.tolist(), "diff": (cv - rv).tolist(),
                             "pull": ((cv - rv) / np.hypot(ce, re_)).tolist()}
    res["resid"] = resid

    # MUSE dispersion: kinematic distance
    dk = []
    for oo, s1, s1e in zip(rr, np.sqrt(0.5 * (cfv["sigma_r"] ** 2 + cfv["sigma_t"] ** 2)),
                           0.5 * np.hypot(cfe["sigma_r"], cfe["sigma_t"])):
        k = (mdr >= oo["lo"]) & (mdr < oo["hi"])
        if k.sum() == 0:
            continue
        w = 1 / sle[k] ** 2; los = np.sum(w * sl[k]) / w.sum(); lose = 1 / np.sqrt(w.sum())
        hs1 = np.sqrt(0.5 * (np.interp(oo["r_med"], hr, H["sigma_r"][0]) ** 2 + np.interp(oo["r_med"], hr, H["sigma_t"][0]) ** 2))
        hs1e = 0.5 * np.hypot(np.interp(oo["r_med"], hr, H["sigma_r"][1]), np.interp(oo["r_med"], hr, H["sigma_t"][1]))
        dcf = D * los / s1; dh = D * los / hs1
        dk.append({"lo": oo["lo"], "hi": oo["hi"], "r": oo["r_med"], "sigma_los": los, "sigma_los_err": lose,
                   "D_cf": dcf, "D_cf_err": dcf * np.hypot(lose / los, s1e / s1),
                   "D_hst": dh, "D_hst_err": dh * np.hypot(lose / los, hs1e / hs1)})
    res["kin_distance"] = dk
    fj.write_text(json.dumps(res, indent=1, default=float))

    # printed summary
    for qn, d in resid.items():
        for nm, x in d.items():
            p = np.array(x["pull"]); ok = np.isfinite(p)
            print(f"{qn:8s} CF - {nm:13s}: " + " ".join(f"{rr[i]['lo']:.0f}-{rr[i]['hi']:.0f}:{x['diff'][i]:+.2f}({p[i]:+.1f})"
                                                       for i in np.flatnonzero(ok)))
    for x in dk:
        print(f"D_kin {x['lo']:.0f}-{x['hi']:.0f}: CF {x['D_cf']:.2f}+-{x['D_cf_err']:.2f}  HST {x['D_hst']:.2f}+-{x['D_hst_err']:.2f} kpc")

    # ---- main figure
    fig, ax = plt.subplots(2, 4, figsize=(19, 8), gridspec_kw={"height_ratios": [2.2, 1]}, sharex=True)
    st = {"CF": dict(fmt="D", color="C3", ms=5, zorder=5), "HST ours": dict(fmt="s", color="k", ms=3, mfc="none"),
          "oMEGACat VI": dict(fmt="^", color="0.45", ms=3), "AGIS": dict(fmt="o", color="C0", ms=4, mfc="none"),
          "T10": dict(fmt="s", color="k", ms=4), "MUSE x cot i": dict(fmt="v", color="C2", ms=3)}
    a = ax[0, 0]
    a.errorbar(r, -cfv["mean_t"], cfe["mean_t"], label="CF (fixed K, jackknife errors)", **st["CF"])
    a.errorbar(T10[:, 2], *T["rot"], label="oMEGACat II Table 10 (HST)", **st["T10"])
    a.errorbar(gr, *GA["rot"], label="Gaia DR4 AGIS rings", **st["AGIS"])
    a.errorbar(mrr, *MU["rot"], label="MUSE LOS rotation x cot i", **st["MUSE x cot i"])
    a.set_ylabel("rotation, -mean_T [km/s]"); a.set_title("rotation")
    for j, qn in ((1, "sigma_r"), (2, "sigma_t")):
        a = ax[0, j]
        a.errorbar(r, cfv[qn], cfe[qn], label="CF", **st["CF"])
        a.errorbar(hr, *H[qn], label="HST (ours)", **st["HST ours"])
        a.errorbar(vir, *VI[qn], label="oMEGACat VI", **st["oMEGACat VI"])
        a.errorbar(gr, *GA[qn], label="Gaia DR4 AGIS", **st["AGIS"])
        a.set_ylabel(f"{'sigma_R' if qn == 'sigma_r' else 'sigma_T'} [km/s]"); a.set_title("radial dispersion" if qn == "sigma_r" else "tangential dispersion")
    a = ax[0, 3]
    a.errorbar(r, an, ane, label="CF", **st["CF"])
    ha = H["sigma_t"][0] / H["sigma_r"][0]; a.plot(hr, ha, "s", color="k", ms=3, mfc="none", label="HST (ours)")
    ga_ = GA["sigma_t"][0] / GA["sigma_r"][0]
    a.errorbar(gr, ga_, ga_ * np.hypot(GA["sigma_t"][1] / GA["sigma_t"][0], GA["sigma_r"][1] / GA["sigma_r"][0]),
               label="Gaia DR4 AGIS", **st["AGIS"])
    a.axhline(1, color="0.5", lw=0.6); a.set_ylabel("sigma_T / sigma_R"); a.set_title("anisotropy"); a.set_ylim(0.6, 1.25)
    for a in ax[0]:
        a.legend(fontsize=7); a.set_xlim(0, 950)
    for j, qn in ((0, "rot"), (1, "sigma_r"), (2, "sigma_t")):
        a = ax[1, j]
        for k, (nm, x) in enumerate(resid[qn].items()):
            s = dict(st[nm]); s.pop("zorder", None)
            a.plot(r + 4 * (k - 1), x["pull"], s["fmt"], color=s["color"], ms=4, label=f"CF - {nm}")
        a.axhline(0, color="k", lw=0.6); a.axhspan(-2, 2, color="0.9", zorder=0)
        a.set_ylabel("(CF - ref) / err"); a.set_xlabel("R [arcsec]"); a.legend(fontsize=7)
    a = ax[1, 3]
    a.errorbar([x["r"] for x in dk], [x["D_cf"] for x in dk], [x["D_cf_err"] for x in dk], fmt="D", color="C3", ms=4, label="CF")
    a.errorbar([x["r"] + 4 for x in dk], [x["D_hst"] for x in dk], [x["D_hst_err"] for x in dk], fmt="s", color="k", ms=3,
               mfc="none", label="HST (ours)")
    a.axhline(D, color="0.5", lw=0.6); a.set_ylabel("D_kin = sigma_LOS / (4.74 sigma_1D) [kpc]"); a.set_xlabel("R [arcsec]")
    a.set_title("MUSE dispersion check", fontsize=9); a.legend(fontsize=7)
    fig.suptitle(f"Gaia DR4 crowded field vs HST, MUSE, standard Gaia (km/s at D = {D} kpc)")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "cf_compare.png", dpi=110)

    # ---- same-star figure
    ds = json.loads((OUT / "diag_samestar.json").read_text())
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
    a = ax[0]
    ch = rot["cf_minus_hst"]; ca = rot["cf_minus_agis"]["rings"]
    a.errorbar([x["r_med"] for x in ch], [x["dR"][0] for x in ch], [x["dR"][1] for x in ch], fmt="s", color="k", ms=4,
               label="CF - HST: mean d_R")
    a.errorbar([0.5 * (x["lo"] + x["hi"]) for x in ca], [x["dT"][0] for x in ca], [x["dT"][1] for x in ca], fmt="o",
               color="C0", label="CF - AGIS: mean d_T")
    a.errorbar([0.5 * (x["lo"] + x["hi"]) + 6 for x in ca], [x["dR"][0] for x in ca], [x["dR"][1] for x in ca], fmt="o",
               mfc="none", color="C0", label="CF - AGIS: mean d_R")
    a.errorbar([x["r_med"] for x in ch], [abs(x["dT"][0]) - x["t10"][0] for x in ch],
               [np.hypot(x["dT"][1], x["t10"][1]) for x in ch], fmt="^", color="C3",
               label="CF - HST: |mean d_T| - Table 10 rotation")
    a.axhline(0, color="k", lw=0.6); a.set_xlabel("R [arcsec]"); a.set_ylabel("[mas/yr]"); a.legend(fontsize=7)
    a.set_title("same stars: mean PM differences")
    a = ax[1]
    labs, x0 = [], 0
    for key in ("225-300 G0-30", "300-380 G0-30"):
        e = ds[key]
        for j, (q, c) in enumerate((("sigma_r", "C3"), ("sigma_t", "C1"))):
            a.errorbar(x0 + j * 0.25 - 0.06, e["cf_Kfix"][q], e["cf_Kfix"][q + "_err"], fmt="D", color=c,
                       label=f"CF {q}" if x0 == 0 else None)
            a.errorbar(x0 + j * 0.25 + 0.06, e["hst"][q], e["hst"][q + "_err"], fmt="s", color=c, mfc="none",
                       label=f"HST {q}" if x0 == 0 else None)
        labs.append(key.split()[0] + '"'); x0 += 1
    a.set_xticks(np.arange(len(labs)) + 0.125, labs); a.set_ylabel("[mas/yr]"); a.legend(fontsize=7)
    a.set_title("same stars: dispersion, CF (fixed K) vs HST")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "cf_compare_samestar.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
