"""Injection tests v2 for the DR4 outer rings (docs/PLAN_2026-12-03_dr4_inj_stage2.md v3), PILOT-first.

Fixes relative to stage 1 (bin/dr4/ext_injections.py, superseded):
  * field stars keep their ABSOLUTE PM (template absolute PM minus the systemic PM at the new ring position), the frame
    the estimator scores the field in;
  * random disjoint template halves: field injected from one half, fit density built from the other (latitude-
    reweighted to the ring's field-star mean db, as the production variant bin/dr4/ext_rings_btilt.py);
  * cluster donors = 1500-2400" ring stars with |dmu| < 0.6 mas/yr and mean error <= 0.091 (G, equatorial error
    covariance), placed at positions drawn from the target ring; covariance is equatorial, so it is re-projected to R/T
    at the new position angle;
  * production line-of-sight depth injected (sd = depth_sd(R) along mu_sys) and fitted.
Truth: the latitude-reweighted real fit (results/dr4/ext/rings_ext_A_b.ecsv), unless a case overrides it.

Cases
  B0   baseline
  G10  truth sigma_R = sigma_T = 0.10 mas/yr      G14  0.14 mas/yr
  F    field drawn from the held-out 2.0-3.0 deg annulus (S2+S3, tail-masked; sampled with latitude weights to the ring's
       field mean db), fitted with the FULL 3-4.5 deg reweighted template
  N    no-DM N-body cluster stars (bin/dr4/nbody_to_sky.py output): Nc particles of the ring drawn WITHOUT
       replacement, their own positions and residual PMs (depth included through their true distances, so no extra
       depth noise), donor errors; truth = the observed (real-data) sigma -> posterior-predictive fraction
  B0x  B0 on 3700-4500" and 4500-5500" only (pull-s.d. scale-up), independent seeds
  C10  B0 + 10 extra stars at the cluster PM with sd 0.6 mas/yr (donor errors)   C20  + 20
Not here: asymmetric intervals (dispersion_2d returns the half-width only), N-body case (needs the 6D placement step).

Sharded without multiprocessing: ``--case B0 --nreal 50 --shard i --nshard n`` -> results/dr4/ext/inj2/<case>_shard<i>.npz;
``--collect`` prints/plots everything present (plots/dr4_ext_inj2.png, results/dr4/ext/inj2/summary.json).
"""

from __future__ import annotations

import argparse
import glob
import json
import sys
import time

import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA
from ocen_dm.kinematics.outer_gaia import _composite_tracer
from ocen_dm.kinematics.outer_gaia_dr4 import INJECTION, RingFitError, measure_rings
from ocen_dm.kinematics.outer_profile import MemberSample, load_members
from ocen_dm.kinematics.perspective import depth_dispersion
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import project_root
from ocen_dm.selection.field_template import field_density_2d

sys.path.insert(0, str(project_root() / "bin" / "dr4"))

OUT = project_root() / "results" / "dr4" / "ext"
INJ = OUT / "inj2"
RINGS = [(2400.0, 3000.0), (3000.0, 3700.0), (3700.0, 4500.0), (4500.0, 5500.0)]
CASE_RINGS = {"B0": RINGS}
CASES = ("B0", "G10", "G14", "F", "C10", "C20", "B0x", "N")   # B0x = B0 on the two outer rings only (scale-up)


def setup():
    import ext_e1
    ext_e1.COLS.append("pmra_pmdec_corr")
    import ext_e2 as E
    import ext_rings_unblinded as U
    from ocen_dm.selection.dr4_outer import axis_distance, deredden, galactic_offsets, position_angle
    mu = tuple(json.loads((OUT / "rings_ext.json").read_text())["config"]["mu_sys"])
    e1 = json.loads((OUT / "e1.json").read_text())
    t = ext_e1.load(); r = np.asarray(t["r_deg"], float)
    on = axis_distance(position_angle(t["ra"], t["dec"]), E.TAIL_PA) <= E.TAIL_HW
    g0, c0, _ = deredden(t["ra"], t["dec"], t["phot_g_mean_mag"], t["bp_rp"])
    s23 = U._s23_without_s1(t, e1, g0, c0)
    _, db = galactic_offsets(t["ra"], t["dec"])
    def tab(m):
        tt = U.template_table(t[m], mu); tt["db"] = db[m]; return tt[tt["pm_error"] < 0.5]
    tmpl = tab(s23 & ~on & (r >= 3.0))          # 3-4.5 deg template
    held = tab(s23 & ~on & (r >= 2.0) & (r < 3.0))   # held-out 2-3 deg field
    s = load_members(U.TMP / "ext_members_A.ecsv", exact=True, distance_kpc=D, mu_sys=mu)
    rp, sp = published_profile()
    keep = 0.5 * (s.err_r + s.err_t) < 0.4 * np.interp(s.r_arcsec, rp, sp)
    fit = Table.read(OUT / "rings_ext_A_b.ecsv")
    tr = _composite_tracer(D)
    depth = lambda rr: depth_dispersion(tr, rr * D * 1e3 / 206264.806, float(np.hypot(*mu)), D)
    from ocen_dm.paths import processed_dir
    nb = dict(np.load(processed_dir() / "dr4" / "nbody_A_nodm_sky.npz"))
    return s, keep, tmpl, held, fit, depth, nb


def ring_field_db(s, keep, lo, hi):
    from ocen_dm.selection.dr4_outer import galactic_offsets
    rr = keep & (s.r_arcsec >= lo) & (s.r_arcsec < hi) & (np.hypot(s.mu_r, s.mu_t) > 2.0)
    x = s.r_arcsec[rr] / 3600 * np.sin(s.phi[rr]); y = s.r_arcsec[rr] / 3600 * np.cos(s.phi[rr])
    return float(np.mean(galactic_offsets(OCEN_RA + x / np.cos(np.radians(OCEN_DEC)), OCEN_DEC + y)[1]))


def tilt(db, target):
    from scipy.optimize import brentq
    c = db - db.mean()
    f = lambda lam: np.sum(db * np.exp(lam * c)) / np.sum(np.exp(lam * c)) - target
    w = np.exp(brentq(f, -5, 5) * c); return w / w.mean()


def project(a, d, ea, ed, rho, phi):
    cp, sp_ = np.sin(phi), np.cos(phi)
    mr = a * cp + d * sp_; mt = -a * sp_ + d * cp
    cov = rho * ea * ed
    er = np.sqrt(np.maximum((ea * cp) ** 2 + (ed * sp_) ** 2 + 2 * cov * cp * sp_, 0))
    et = np.sqrt(np.maximum((ea * sp_) ** 2 + (ed * cp) ** 2 - 2 * cov * cp * sp_, 0))
    return mr, mt, er, et


def correlated_noise(ea, ed, rho, rng):
    z1, z2 = rng.normal(size=len(ea)), rng.normal(size=len(ea))
    return ea * z1, ed * (rho * z1 + np.sqrt(np.maximum(1 - rho ** 2, 0)) * z2)


def realisation(case, ctx, row, lo, hi, rng):
    s, keep, tmpl, held, fit, depth = ctx[:6]
    idx = np.flatnonzero(keep & (s.r_arcsec >= lo) & (s.r_arcsec < hi))
    N = len(idx); Nc = int(round(row["n_cluster"])); Nf = N - Nc
    err = 0.5 * (s.err_r + s.err_t)
    emax = float(np.max(err[idx])); gmin, gmax = float(s.g_mag[idx].min()), float(s.g_mag[idx].max())
    target = ring_field_db(s, keep, lo, hi)
    mu_hat = np.asarray(s.mu_sys) / np.hypot(*s.mu_sys)
    # template halves
    half = rng.random(len(tmpl)) < 0.5
    T_fit = tmpl[~half] if case != "F" else tmpl
    src = tmpl[half] if case != "F" else held
    ssel = (np.asarray(src["pm_error"]) <= emax) & (np.asarray(src["g_mag"]) >= gmin - 0.5) & (np.asarray(src["g_mag"]) <= gmax + 0.5)
    src = src[ssel]
    p = tilt(np.asarray(src["db"]), target); p /= p.sum()
    kf = rng.choice(len(src), Nf, replace=True, p=p)
    pf = idx[rng.integers(0, N, Nf)]
    abs_a = np.asarray(src["mu_a"])[kf] + np.asarray(src["sys_a"])[kf]
    abs_d = np.asarray(src["mu_d"])[kf] + np.asarray(src["sys_d"])[kf]
    fa = abs_a - s.sys_a[pf]; fd = abs_d - s.sys_d[pf]; fe = np.asarray(src["pm_error"])[kf]
    # donors (1500-2400", members, ceiling)
    dpool = np.flatnonzero(keep & (s.r_arcsec >= 1500) & (s.r_arcsec < 2400) & (np.hypot(s.mu_r, s.mu_t) < 0.6) & (err <= 0.091))
    sR, sT = row["sigma_pmr"], row["sigma_pmt"]
    if case == "G10":
        sR = sT = 0.10
    if case == "G14":
        sR = sT = 0.14
    nx = {"C10": 10, "C20": 20}.get(case, 0)
    dn = dpool[rng.integers(0, len(dpool), Nc + nx)]
    pc = idx[rng.integers(0, N, Nc + nx)]
    phi_c = s.phi[pc]; ea, ed, rho = s.err_a[dn], s.err_d[dn], s.err_corr[dn]
    vr = np.concatenate([row["mean_pmr"] + sR * rng.normal(size=Nc), 0.6 * rng.normal(size=nx)])
    vt = np.concatenate([row["mean_pmt"] + sT * rng.normal(size=Nc), 0.6 * rng.normal(size=nx)])
    cp, sp_ = np.sin(phi_c), np.cos(phi_c)
    ta = cp * vr - sp_ * vt; td = sp_ * vr + cp * vt
    zd = depth(s.r_arcsec[pc]) * rng.normal(size=len(pc))           # LOS depth along mu_sys
    ta = ta + zd * mu_hat[0]; td = td + zd * mu_hat[1]
    if case == "N":                                                    # replace the Gaussian cluster by N-body particles
        nb = ctx[6]; inr = np.flatnonzero((nb["r_arcsec"] >= lo) & (nb["r_arcsec"] < hi))
        kk = rng.choice(inr, Nc, replace=False)
        ta, td = nb["res_a"][kk], nb["res_d"][kk]
        r_p, phi_p = nb["r_arcsec"][kk], nb["phi"][kk]
        from ocen_dm.cluster import OCEN_VSYS_KMS
        from ocen_dm.kinematics.perspective import systemic_pm_field, systemic_velocity_vector
        xs = r_p / 3600 * np.sin(phi_p); ys = r_p / 3600 * np.cos(phi_p)
        vsys = systemic_velocity_vector(OCEN_RA, OCEN_DEC, s.mu_sys[0], s.mu_sys[1], OCEN_VSYS_KMS, D)
        sa_p, sd_p = systemic_pm_field(OCEN_RA + xs / np.cos(np.radians(OCEN_DEC)), OCEN_DEC + ys, vsys, D)
        ea, ed, rho = ea[:Nc], ed[:Nc], rho[:Nc]
    na, nd = correlated_noise(ea, ed, rho, rng)
    oa, od = ta + na, td + nd
    a = np.concatenate([fa, oa]); d = np.concatenate([fd, od])
    eA = np.concatenate([fe, ea]); eD = np.concatenate([fe, ed]); R_ = np.concatenate([np.zeros(Nf), rho])
    if case == "N":
        rr_ = np.concatenate([s.r_arcsec[pf], r_p]); phi = np.concatenate([s.phi[pf], phi_p])
        sa_ = np.concatenate([s.sys_a[pf], sa_p]); sd_ = np.concatenate([s.sys_d[pf], sd_p])
        gm = np.concatenate([np.asarray(src["g_mag"])[kf], s.g_mag[dn[:Nc]]])
    else:
        pos = np.concatenate([pf, pc]); rr_ = s.r_arcsec[pos]; phi = s.phi[pos]; sa_ = s.sys_a[pos]; sd_ = s.sys_d[pos]
        gm = np.concatenate([np.asarray(src["g_mag"])[kf], s.g_mag[dn]])
    mr, mt, er, et = project(a, d, eA, eD, R_, phi); n = len(a)
    smp = MemberSample(rr_, mr, mt, er, et, np.full(n, np.nan), gm, np.zeros(n, int), phi,
                       mu_a=a, mu_d=d, err_a=eA, err_d=eD, err_corr=R_, sys_a=sa_, sys_d=sd_,
                       mu_sys=s.mu_sys, exact=True)
    tf = T_fit.copy(); tf["weight"] = tilt(np.asarray(tf["db"]), target)
    fn = lambda **kw: field_density_2d(table=tf, r_min_arcsec=0.0, **kw)
    o = measure_rings(smp, np.ones(n, bool), np.array([lo, hi]), fn, depth, injection=INJECTION)[0]
    return o, sR, sT


def run(case, nreal, shard, nshard):
    INJ.mkdir(parents=True, exist_ok=True)
    ctx = setup(); fit = ctx[4]
    rows = {(r["r_lower"], r["r_upper"]): r for r in fit}
    rings = RINGS if case in ("B0", "N") else (RINGS[2:] if case == "B0x" else RINGS[:3])
    recs = []; t0 = time.time()
    for k in range(shard, nreal, nshard):
        for j, (lo, hi) in enumerate(RINGS):
            if (lo, hi) not in rings:
                continue
            rng = np.random.default_rng(1_000_000 * CASES.index(case) + 100000 * j + k)
            try:
                o, tR, tT = realisation(case, ctx, rows[(lo, hi)], lo, hi, rng)
                recs.append((j, k, 1, tR, tT, o["sigma_pmr"], o["sigma_pmr_err"], o["sigma_pmt"], o["sigma_pmt_err"], o["n_cluster"]))
            except RingFitError:
                recs.append((j, k, 0) + (np.nan,) * 7)
    np.savez(INJ / f"{case}_shard{shard}.npz", recs=np.array(recs, float))
    print(f"{case} shard {shard}: {len(recs)} fits in {time.time() - t0:.0f} s", flush=True)


def collect():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fit = Table.read(OUT / "rings_ext_A_b.ecsv"); summ = {}
    cases = [c for c in CASES if glob.glob(str(INJ / f"{c}_shard*.npz"))]
    fig, ax = plt.subplots(len(cases), 2, figsize=(11, 2.6 * len(cases)), squeeze=False)
    for ci, case in enumerate(cases):
        R = np.concatenate([np.load(f)["recs"] for f in glob.glob(str(INJ / f"{case}_shard*.npz"))])
        summ[case] = {}
        for comp, (ti, vi, ei) in (("R", (3, 5, 6)), ("T", (4, 7, 8))):
            a = ax[ci, 0 if comp == "R" else 1]
            for j, (lo, hi) in enumerate(RINGS):
                Q = R[(R[:, 0] == j)]
                if not len(Q):
                    continue
                ok = Q[:, 2] == 1; v, e, tr = Q[ok, vi], Q[ok, ei], Q[ok, ti][0]
                pull = (v - tr) / e
                d = {"n": int(len(Q)), "fail": float(1 - ok.mean()), "truth": float(tr), "mean": float(v.mean()),
                     "bias": float(v.mean() - tr), "bias_err": float(v.std() / np.sqrt(len(v))),
                     "bias_sig": float((v.mean() - tr) / np.median(e)), "pull_sd": float(pull.std()),
                     "pull_sd_err": float(pull.std() / np.sqrt(2 * len(v))), "cov68": float(np.mean(np.abs(pull) < 1)),
                     "frac_ge_truth": float(np.mean(v >= tr)), "p16_50_84": np.percentile(v, [16, 50, 84]).round(4).tolist()}
                summ[case].setdefault(f"{lo:.0f}-{hi:.0f}", {})[comp] = d
                a.errorbar(0.5 * (lo + hi), d["bias_sig"], d["bias_err"] / np.median(e), fmt="o", color=f"C{j}")
                print(f"{case:>4} {lo:.0f}-{hi:.0f} {comp}: n {d['n']} fail {d['fail']:.2f} truth {tr:.3f} mean {d['mean']:.3f}"
                      f" bias {d['bias']:+.4f}+-{d['bias_err']:.4f} ({d['bias_sig']:+.2f} sig) pull sd {d['pull_sd']:.2f}+-{d['pull_sd_err']:.2f}"
                      f" cov68 {d['cov68']:.2f}" + (f" | N-body: recovered 16/50/84 {d['p16_50_84']}, P(>= observed) {d['frac_ge_truth']:.2f}" if case == "N" else ""))
            a.axhspan(-0.3, 0.3, color="0.9"); a.axhline(0, color="k", lw=0.5)
            a.set_title(f"{case}: bias / sigma_stat, sigma_{comp}", fontsize=9); a.set_xlabel("R [arcsec]")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_ext_inj2.png", dpi=100)
    (INJ / "summary.json").write_text(json.dumps(summ, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="B0"); ap.add_argument("--nreal", type=int, default=50)
    ap.add_argument("--shard", type=int, default=0); ap.add_argument("--nshard", type=int, default=1)
    ap.add_argument("--collect", action="store_true")
    a = ap.parse_args()
    collect() if a.collect else run(a.case, a.nreal, a.shard, a.nshard)
