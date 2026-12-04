"""DR4 ring fits with a latitude-reweighted far-field template (new variant; existing products untouched).

Why: the field PM density at the cluster locus (absolute PM) depends on Galactic latitude -- template stars within the
0.091 mas/yr ceiling inside 1 mas/yr of the locus: 0.00383 at db > 0 vs 0.00133 at db < 0 -- and the tail mask leaves
the template 38 % high-b, while all-azimuth rings are ~50 % high-b (docs/PLAN_2026-12-03_dr4_inj_stage2.md v3, P1).

Method: per ring and variant, template weights w = exp(lambda db) with lambda chosen so that the weighted mean db of the
template equals the mean db of the ring's FIELD stars (selected ring stars with |dmu| > 2 mas/yr: the field density
itself rises towards the plane, so the area-mean db (~0) would over-correct). If the locus density is linear in db this
makes the template's mean locus density equal the ring's. The script first
plots the locus fraction vs db (data + linear fit + residuals) to check that assumption.

Everything else as bin/dr4/ext_rings_unblinded.py. Outputs: results/dr4/ext/rings_ext_{A,M,T}_b.ecsv, rings_ext_b.json,
plots/dr4_ext_btilt_locus.png, plots/dr4_ext_btilt_rings.png.
Usage: PYTHONPATH=src python bin/dr4/ext_rings_btilt.py
"""

from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table, vstack
from scipy.optimize import brentq

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA
from ocen_dm.kinematics.outer_gaia import _composite_tracer
from ocen_dm.kinematics.outer_gaia_dr4 import RingFitError, measure_rings
from ocen_dm.kinematics.outer_profile import load_members
from ocen_dm.kinematics.perspective import depth_dispersion
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import project_root
from ocen_dm.selection.dr4_outer import axis_distance, deredden, galactic_offsets, position_angle
from ocen_dm.selection.field_template import field_density_2d

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
import ext_e1  # noqa: E402
ext_e1.COLS.append("pmra_pmdec_corr")
import ext_e2 as E  # noqa: E402
import ext_rings_unblinded as U  # noqa: E402

OUT = project_root() / "results" / "dr4" / "ext"


def ring_mean_db(lo, hi, variant, n=200000, seed=0) -> float:
    """Area-mean db over the ring (arcsec edges) with the variant's PA mask, from uniform random points."""
    rng = np.random.default_rng(seed)
    r = np.sqrt(rng.uniform((lo / 3600) ** 2, (hi / 3600) ** 2, n)); th = rng.uniform(0, 2 * np.pi, n)
    x, y = r * np.sin(th), r * np.cos(th)                                  # deg, x east, y north
    ra = OCEN_RA + x / np.cos(np.radians(OCEN_DEC)); dec = OCEN_DEC + y
    on = axis_distance(np.degrees(th) % 360, E.TAIL_PA) <= E.TAIL_HW
    m = {"A": np.ones(n, bool), "M": ~on, "T": on}[variant]
    return float(np.mean(galactic_offsets(ra[m], dec[m])[1]))


def tilt(db: np.ndarray, target: float) -> np.ndarray:
    f = lambda lam: np.sum(db * np.exp(lam * (db - db.mean()))) / np.sum(np.exp(lam * (db - db.mean()))) - target
    lam = brentq(f, -5, 5)
    w = np.exp(lam * (db - db.mean())); return w / w.mean()


def main() -> int:
    res0 = json.loads((OUT / "rings_ext.json").read_text()); mu = tuple(res0["config"]["mu_sys"])
    e1 = json.loads((OUT / "e1.json").read_text())
    t = ext_e1.load(); r = np.asarray(t["r_deg"], float)
    on = axis_distance(position_angle(t["ra"], t["dec"]), E.TAIL_PA) <= E.TAIL_HW
    g0, c0, _ = deredden(t["ra"], t["dec"], t["phot_g_mean_mag"], t["bp_rp"])
    s23 = U._s23_without_s1(t, e1, g0, c0)
    tm = s23 & ~on & (r >= 3.0)
    tmpl = U.template_table(t[tm], mu)
    tmpl["db"] = galactic_offsets(t["ra"][tm], t["dec"][tm])[1]
    tmpl = tmpl[tmpl["pm_error"] < 0.5]

    # ---- assumption check: locus fraction vs db (template within the outer-ring ceiling), absolute PM
    absa = np.asarray(tmpl["mu_a"]) + np.asarray(tmpl["sys_a"]); absd = np.asarray(tmpl["mu_d"]) + np.asarray(tmpl["sys_d"])
    inn = np.asarray(tmpl["pm_error"]) <= 0.091
    win = np.hypot(absa - mu[0], absd - mu[1]) < 1.0       # mu = DR4 systemic PM (rings_ext.json)
    db = np.asarray(tmpl["db"]); bins = np.arange(-4.5, 4.51, 1.0); bc = 0.5 * (bins[1:] + bins[:-1])
    n_all = np.histogram(db[inn], bins)[0]; n_w = np.histogram(db[inn & win], bins)[0]
    frac = n_w / np.maximum(n_all, 1); ferr = np.sqrt(np.maximum(n_w, 1)) / np.maximum(n_all, 1)
    ok = n_all > 500
    A = np.vstack([np.ones(ok.sum()), bc[ok]]).T; W = 1 / ferr[ok] ** 2
    coef = np.linalg.solve(A.T @ (A * W[:, None]), A.T @ (W * frac[ok]))
    chi2 = float(np.sum(W * (frac[ok] - A @ coef) ** 2))
    print("locus fraction vs db:", [(float(b), int(a), int(c)) for b, a, c in zip(bc, n_all, n_w)])
    print(f"linear fit f = {coef[0]:.5f} + {coef[1]:.5f} db ; chi2 {chi2:.1f}/{ok.sum() - 2}")
    fig, ax = plt.subplots(2, 1, figsize=(6, 6), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    ax[0].errorbar(bc[ok], frac[ok], ferr[ok], fmt="ko", label="template (err <= 0.091), |mu - locus| < 1")
    xx = np.linspace(-4.5, 4.5, 50); ax[0].plot(xx, coef[0] + coef[1] * xx, "r-", label=f"linear: chi2 {chi2:.1f}/{ok.sum() - 2}")
    ax[0].set_ylabel("fraction at cluster PM locus"); ax[0].legend(fontsize=8)
    ax[0].set_title("Field density at the cluster PM vs latitude offset (3-4.5 deg, tail-masked)")
    ax[1].errorbar(bc[ok], (frac[ok] - A @ coef) / ferr[ok], 1, fmt="ko"); ax[1].axhline(0, color="r")
    ax[1].set_xlabel("db [deg]"); ax[1].set_ylabel("resid / err")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_ext_btilt_locus.png", dpi=110)

    tr = _composite_tracer(D); depth = lambda rr: depth_dispersion(tr, rr * D * 1e3 / 206264.806, float(np.hypot(*mu)), D)
    rp, sp = published_profile()
    fpath = OUT / "freeze_unblinded.json"; cfg = json.loads(fpath.read_text())["config"]
    res = {"locus_linear_fit": coef.tolist(), "locus_chi2": chi2, "locus_dof": int(ok.sum() - 2), "rings": {}}
    tabs = {}
    for name in ("A", "M", "T"):
        smp = load_members(U.TMP / f"ext_members_{name}.ecsv", exact=True, distance_kpc=D, mu_sys=mu)
        keep = 0.5 * (smp.err_r + smp.err_t) < 0.4 * np.interp(smp.r_arcsec, rp, sp)
        rows = []
        for lo, hi in zip(U.EDGES[:-1], U.EDGES[1:]):
            rr = keep & (smp.r_arcsec >= lo) & (smp.r_arcsec < hi) & (np.hypot(smp.mu_r, smp.mu_t) > 2.0)
            xs = smp.r_arcsec[rr] / 3600 * np.sin(smp.phi[rr]); ys = smp.r_arcsec[rr] / 3600 * np.cos(smp.phi[rr])
            target = float(np.mean(galactic_offsets(OCEN_RA + xs / np.cos(np.radians(OCEN_DEC)), OCEN_DEC + ys)[1])) if rr.sum() > 50 else 0.0
            tt = tmpl.copy(); tt["weight"] = tilt(db, target)
            fn = lambda **kw: field_density_2d(table=tt, r_min_arcsec=0.0, **kw)
            try:
                row = measure_rings(smp, keep, np.array([lo, hi]), fn, depth, freeze=(fpath, cfg))
                row["target_db"] = target; row["tmpl_mean_db"] = float(np.mean(db)); rows.append(row)
            except RingFitError as exc:
                print(name, lo, hi, "FAIL", exc)
        tb = vstack(rows); tb.meta.update({"variant": name + "_b", "weighting": "exp tilt to ring area-mean db"})
        tb.write(OUT / f"rings_ext_{name}_b.ecsv", format="ascii.ecsv", overwrite=True); tabs[name] = tb
        old = Table.read(OUT / f"rings_ext_{name}.ecsv")
        print(f"\n== {name}_b  (shift = new - old, in sigma_stat)")
        for i, row in enumerate(tb):
            dR = (row["sigma_pmr"] - old["sigma_pmr"][i]) / old["sigma_pmr_err"][i]
            dT = (row["sigma_pmt"] - old["sigma_pmt"][i]) / old["sigma_pmt_err"][i]
            print(f" {row['r_lower']:5.0f}-{row['r_upper']:5.0f} target db {row['target_db']:+.3f} | f_field {old['f_field'][i]:.3f}->{row['f_field']:.3f}"
                  f" Ncl {old['n_cluster'][i]:.1f}->{row['n_cluster']:.1f} | sR {old['sigma_pmr'][i]:.3f}->{row['sigma_pmr']:.3f} ({dR:+.2f})"
                  f"  sT {old['sigma_pmt'][i]:.3f}->{row['sigma_pmt']:.3f} ({dT:+.2f})", flush=True)
        res["rings"][name] = {c: np.asarray(tb[c], float).round(5).tolist()
                              for c in ("r_lower", "r_upper", "n_cluster", "f_field", "sigma_pmr", "sigma_pmr_err",
                                        "sigma_pmt", "sigma_pmt_err", "target_db")}
    (OUT / "rings_ext_b.json").write_text(json.dumps(res, indent=1))

    fig, ax = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    for j, c in enumerate(("sigma_pmr", "sigma_pmt")):
        for k, col in (("A", "C0"), ("M", "C3")):
            old = Table.read(OUT / f"rings_ext_{k}.ecsv"); new = tabs[k]
            ax[j].errorbar(old["r_median"], old[c], old[c + "_err"], fmt="o", mfc="none", color=col, label=f"{k}: template as before")
            ax[j].errorbar(np.asarray(new["r_median"]) * 1.03, new[c], new[c + "_err"], fmt="o", color=col, label=f"{k}: latitude-reweighted")
        ax[j].set_xscale("log"); ax[j].axvline(2400, color="0.5", ls=":"); ax[j].set_xlabel("R [arcsec]"); ax[j].set_title(c)
    ax[0].set_ylabel("PM dispersion [mas/yr]"); ax[0].legend(fontsize=8); ax[0].set_ylim(0, None)
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_ext_btilt_rings.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
