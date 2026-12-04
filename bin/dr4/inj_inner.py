#!/usr/bin/env python3
"""Step 2 of the DR4-refit follow-up (adversarial review 2026-12-04): injection-recovery for the DR4 rings used in the
fits (rings 4-9, 582-2400"), which no earlier injection test covered (inj2 covers 2400-5500").

Same machinery as bin/dr4/ext_injections_v2.py (field from one random half of the latitude-tilted 3-4.5 deg template,
fitted with the other half; production depth; production estimator), with two changes for the inner rings:
  * error donors: kept stars of the SAME ring (their equatorial errors, correlation and G), so the injected error
    distribution is the ring's own (the outer-ring donor pool 1500-2400" with |dmu| < 0.6 does not fit sigma ~ 0.4);
  * case N: cluster = no-DM N-body particles of the ring (own positions, residual PMs incl. depth), and the truth is the
    ring's N-body population sd (4-sigma clipped; see pool_truth), so pulls test calibration with non-Gaussian truth.
Cases: B0 (Gaussian truth = adopted ring values, rings_ext_A_b), N (N-body truth).
Pass (fixed before running, adversarial review): |bias| < 0.3 sigma_stat and pull sd 1.0 +- 0.1 for both cases.
Sharded: --case B0 --nreal 50 --shard i --nshard n -> results/dr4/ext/inj_inner/<case>_shard<i>.npz; --collect.
Usage: PYTHONPATH=src python bin/dr4/inj_inner.py --case B0 --nreal 50 --shard 0 --nshard 4
"""
from __future__ import annotations

import argparse
import glob
import json
import sys
import time

import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA, OCEN_VSYS_KMS
from ocen_dm.kinematics.outer_gaia_dr4 import INJECTION, RingFitError, measure_rings
from ocen_dm.kinematics.outer_profile import MemberSample
from ocen_dm.kinematics.perspective import systemic_pm_field, systemic_velocity_vector
from ocen_dm.paths import project_root
from ocen_dm.selection.field_template import field_density_2d

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
import ext_injections_v2 as V  # noqa: E402

OUT = project_root() / "results" / "dr4" / "ext"
INJ = OUT / "inj_inner"
_A = Table.read(OUT / "rings_ext_A_b.ecsv")
RINGS = [(float(a), float(b)) for a, b in zip(_A["r_lower"][3:9], _A["r_upper"][3:9])]   # exact adopted edges, 582-2400"
CASES = ("B0", "N")


def pool_truth(nb, inr):
    """Population sigma_R, sigma_T of the ring's N-body particles, iteratively 4-sigma clipped (unbound/fast particles,
    which the mixture assigns to the field, removed). Population, not per-draw, so pulls include sampling noise."""
    cp, sp_ = np.sin(nb["phi"][inr]), np.cos(nb["phi"][inr])
    out = []
    for v in (nb["res_a"][inr] * cp + nb["res_d"][inr] * sp_, -nb["res_a"][inr] * sp_ + nb["res_d"][inr] * cp):
        m = np.ones(len(v), bool)
        for _ in range(10):
            sd = np.std(v[m]); mm = np.abs(v - np.mean(v[m])) < 4 * sd
            if np.array_equal(mm, m):
                break
            m = mm
        out.append(float(np.std(v[m])))
    return tuple(out)


def realisation(case, ctx, row, lo, hi, rng):
    s, keep, tmpl, held, fit, depth, nb = ctx
    idx = np.flatnonzero(keep & (s.r_arcsec >= lo) & (s.r_arcsec < hi))
    N = len(idx); Nc = int(round(row["n_cluster"])); Nf = N - Nc
    err = 0.5 * (s.err_r + s.err_t)
    emax = float(np.max(err[idx])); gmin, gmax = float(s.g_mag[idx].min()), float(s.g_mag[idx].max())
    target = V.ring_field_db(s, keep, lo, hi)
    mu_hat = np.asarray(s.mu_sys) / np.hypot(*s.mu_sys)
    half = rng.random(len(tmpl)) < 0.5
    T_fit, src = tmpl[~half], tmpl[half]
    ssel = (np.asarray(src["pm_error"]) <= emax) & (np.asarray(src["g_mag"]) >= gmin - 0.5) & (np.asarray(src["g_mag"]) <= gmax + 0.5)
    src = src[ssel]
    p = V.tilt(np.asarray(src["db"]), target); p /= p.sum()
    kf = rng.choice(len(src), Nf, replace=True, p=p) if Nf > 0 else np.zeros(0, int)
    pf = idx[rng.integers(0, N, Nf)]
    fa = np.asarray(src["mu_a"])[kf] + np.asarray(src["sys_a"])[kf] - s.sys_a[pf]
    fd = np.asarray(src["mu_d"])[kf] + np.asarray(src["sys_d"])[kf] - s.sys_d[pf]
    fe = np.asarray(src["pm_error"])[kf]
    dn = idx[rng.integers(0, N, Nc)]                                   # error donors: same ring
    ea, ed, rho = s.err_a[dn], s.err_d[dn], s.err_corr[dn]
    if case == "B0":
        sR, sT = row["sigma_pmr"], row["sigma_pmt"]
        pc = idx[rng.integers(0, N, Nc)]; phi_c = s.phi[pc]; r_c = s.r_arcsec[pc]
        vr = row["mean_pmr"] + sR * rng.normal(size=Nc); vt = row["mean_pmt"] + sT * rng.normal(size=Nc)
        cp, sp_ = np.sin(phi_c), np.cos(phi_c)
        ta = cp * vr - sp_ * vt; td = sp_ * vr + cp * vt
        zd = depth(r_c) * rng.normal(size=Nc)
        ta = ta + zd * mu_hat[0]; td = td + zd * mu_hat[1]
        sa_c, sd_c = s.sys_a[pc], s.sys_d[pc]
    else:
        inr = np.flatnonzero((nb["r_arcsec"] >= lo) & (nb["r_arcsec"] < hi))
        kk = rng.choice(inr, Nc, replace=len(inr) < Nc)
        ta, td = nb["res_a"][kk], nb["res_d"][kk]; r_c, phi_c = nb["r_arcsec"][kk], nb["phi"][kk]
        xs = r_c / 3600 * np.sin(phi_c); ys = r_c / 3600 * np.cos(phi_c)
        vsys = systemic_velocity_vector(OCEN_RA, OCEN_DEC, s.mu_sys[0], s.mu_sys[1], OCEN_VSYS_KMS, D)
        sa_c, sd_c = systemic_pm_field(OCEN_RA + xs / np.cos(np.radians(OCEN_DEC)), OCEN_DEC + ys, vsys, D)
        cp, sp_ = np.sin(phi_c), np.cos(phi_c)
        sR, sT = pool_truth(nb, inr)                                   # population truth of the ring (clipped)
    na, nd = V.correlated_noise(ea, ed, rho, rng)
    a = np.concatenate([fa, ta + na]); d = np.concatenate([fd, td + nd])
    eA = np.concatenate([fe, ea]); eD = np.concatenate([fe, ed]); R_ = np.concatenate([np.zeros(Nf), rho])
    rr_ = np.concatenate([s.r_arcsec[pf], r_c]); phi = np.concatenate([s.phi[pf], phi_c])
    sa_ = np.concatenate([s.sys_a[pf], sa_c]); sd_ = np.concatenate([s.sys_d[pf], sd_c])
    gm = np.concatenate([np.asarray(src["g_mag"])[kf], s.g_mag[dn]])
    mr, mt, er, et = V.project(a, d, eA, eD, R_, phi); n = len(a)
    smp = MemberSample(rr_, mr, mt, er, et, np.full(n, np.nan), gm, np.zeros(n, int), phi,
                       mu_a=a, mu_d=d, err_a=eA, err_d=eD, err_corr=R_, sys_a=sa_, sys_d=sd_, mu_sys=s.mu_sys, exact=True)
    tf = T_fit.copy(); tf["weight"] = V.tilt(np.asarray(tf["db"]), target)
    fn = lambda **kw: field_density_2d(table=tf, r_min_arcsec=0.0, **kw)
    o = measure_rings(smp, np.ones(n, bool), np.array([lo, hi]), fn, depth, injection=INJECTION)[0]
    return o, sR, sT


def run(case, nreal, shard, nshard, rings):
    INJ.mkdir(parents=True, exist_ok=True)
    ctx = V.setup(); fit = ctx[4]
    rows = {(float(r["r_lower"]), float(r["r_upper"])): r for r in fit}
    recs = []; t0 = time.time()
    for k in range(shard, nreal, nshard):
        for j, (lo, hi) in enumerate(RINGS):
            if j not in rings:
                continue
            rng = np.random.default_rng(7_000_000 + 1_000_000 * CASES.index(case) + 100000 * j + k)
            try:
                o, tR, tT = realisation(case, ctx, rows[(lo, hi)], lo, hi, rng)
                recs.append((j, k, 1, tR, tT, o["sigma_pmr"], o["sigma_pmr_err"], o["sigma_pmt"], o["sigma_pmt_err"], o["n_cluster"]))
            except RingFitError:
                recs.append((j, k, 0) + (np.nan,) * 7)
        print(f"{case} shard {shard}: realisation {k} done ({time.time() - t0:.0f} s)", flush=True)
    np.savez(INJ / f"{case}_shard{shard}.npz", recs=np.array(recs, float))


def collect():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    summ = {}
    fig, ax = plt.subplots(2, 2, figsize=(11, 6.5), squeeze=False)
    for ci, case in enumerate(CASES):
        files = glob.glob(str(INJ / f"{case}_shard*.npz"))
        if not files:
            continue
        R = np.concatenate([np.load(f)["recs"] for f in files]); summ[case] = {}
        for comp, (ti, vi, ei) in (("R", (3, 5, 6)), ("T", (4, 7, 8))):
            a = ax[ci, 0 if comp == "R" else 1]
            for j, (lo, hi) in enumerate(RINGS):
                Q = R[R[:, 0] == j]
                if not len(Q):
                    continue
                ok = Q[:, 2] == 1; v, e, tr = Q[ok, vi], Q[ok, ei], Q[ok, ti]
                pull = (v - tr) / e
                d = {"n": int(len(Q)), "fail": float(1 - ok.mean()), "truth_mean": float(tr.mean()),
                     "bias": float(np.mean(v - tr)), "bias_err": float(np.std(v - tr) / np.sqrt(len(v))),
                     "bias_sig": float(np.mean(v - tr) / np.median(e)), "pull_mean": float(pull.mean()),
                     "pull_sd": float(pull.std()), "pull_sd_err": float(pull.std() / np.sqrt(2 * len(v))),
                     "median_err": float(np.median(e))}
                summ[case].setdefault(f"{lo:.0f}-{hi:.0f}", {})[comp] = d
                a.errorbar(np.sqrt(lo * hi), d["pull_mean"], 1 / np.sqrt(len(v)), fmt="o", color="C0", label="pull mean" if j == 0 else None)
                a.errorbar(np.sqrt(lo * hi) * 1.03, d["pull_sd"], d["pull_sd_err"], fmt="s", color="C3", label="pull sd" if j == 0 else None)
                print(f"{case:>3} {lo:4.0f}-{hi:4.0f} {comp}: n {d['n']} fail {d['fail']:.2f} truth {d['truth_mean']:.4f} "
                      f"bias {d['bias']:+.4f}+-{d['bias_err']:.4f} ({d['bias_sig']:+.2f} sig) pull sd {d['pull_sd']:.2f}+-{d['pull_sd_err']:.2f}"
                      f" med err {d['median_err']:.4f}")
            a.axhspan(-0.3, 0.3, color="0.92"); a.axhspan(0.9, 1.1, color="0.92"); a.axhline(0, color="k", lw=0.5); a.axhline(1, color="k", lw=0.5)
            a.set_xscale("log"); a.set_title(f"{case}: sigma_{comp}", fontsize=9); a.set_xlabel("R [arcsec]"); a.legend(fontsize=7)
    fig.suptitle("Injection-recovery, DR4 rings 582-2400\" (B0 Gaussian truth; N no-DM N-body truth)")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_inj_inner.png", dpi=100)
    (INJ / "summary.json").write_text(json.dumps(summ, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="B0", choices=CASES); ap.add_argument("--nreal", type=int, default=50)
    ap.add_argument("--shard", type=int, default=0); ap.add_argument("--nshard", type=int, default=1)
    ap.add_argument("--rings", type=int, nargs="*", default=list(range(len(RINGS))))
    ap.add_argument("--collect", action="store_true")
    a = ap.parse_args()
    collect() if a.collect else run(a.case, a.nreal, a.shard, a.nshard, a.rings)
