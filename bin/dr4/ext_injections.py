"""V2 stage 1 injections for the DR4 outer rings (plan v3; stage 1 = Gaussian velocities, error scale k = 1.0).

Question: does the production ring estimator (outer_gaia_dr4.measure_rings -> dispersion_2d) recover a known
dispersion, with honest errors, at the outer rings' field fractions (0.84-0.99)?

One realisation of ring [lo, hi) (variant A, all azimuths; the real ring's N and fitted cluster count Nc):
  field   N - Nc stars drawn (with replacement) from the far-field template (3-4.5 deg, S2+S3, tail-masked, restricted
          to the ring's error ceiling and G range) -- their residual PM vectors (relative to the systemic PM at the
          template star) are placed at positions drawn from the real ring stars (r, PA, systemic field). Errors: the
          template star's mean PM error on both axes, no correlation (enters only the cluster term).
  cluster Nc stars with positions, G, and full error covariance drawn from the real ring stars with |dmu| < 1 mas/yr
          (>= 98 % members in these rings); true velocity N(mean, sigma) in R and T with the truth = the real ring's fit;
          observed = true + error drawn from the star's own covariance.
  fit     measure_rings with a field density built from a BOOTSTRAP resample of the template (template noise
          included) and no line-of-sight depth term (none injected; this isolates the mixture).
Stage-2 cases (winged / N-body / binary velocities, k = 1.1, 1.15) are not run here.

Sharded without multiprocessing: run ``--shard i --nshard n`` in n separate processes; each writes
results/dr4/ext/inj/stage1_shard<i>.npz. ``--collect`` merges the shards, prints bias / pull s.d. / 68 % coverage per
ring and writes results/dr4/ext/inj/stage1.json and plots/dr4_ext_inj_stage1.png.
Usage:
  for i in 0 1 2 3 4 5; do VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=src python bin/dr4/ext_injections.py --shard $i --nshard 6 & done; wait
  PYTHONPATH=src python bin/dr4/ext_injections.py --collect
"""

from __future__ import annotations

import argparse
import json
import sys
import time

import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DISTANCE_KPC as D
from ocen_dm.kinematics.outer_gaia_dr4 import INJECTION, RingFitError, measure_rings
from ocen_dm.kinematics.outer_profile import MemberSample, load_members
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import project_root
from ocen_dm.selection.field_template import field_density_2d

sys.path.insert(0, str(project_root() / "bin" / "dr4"))

OUT = project_root() / "results" / "dr4" / "ext"
INJ = OUT / "inj"
N_REAL = 500
RINGS = [(2400.0, 3000.0), (3000.0, 3700.0), (3700.0, 4500.0), (4500.0, 5500.0)]
VARIANT = "A"


def setup():
    import ext_e1
    import ext_e2 as E
    import ext_rings_unblinded as U
    from ocen_dm.selection.dr4_outer import axis_distance, deredden, position_angle
    res = json.loads((OUT / "rings_ext.json").read_text()); mu = tuple(res["config"]["mu_sys"])
    e1 = json.loads((OUT / "e1.json").read_text())
    t = ext_e1.load(); r = np.asarray(t["r_deg"], float)
    on = axis_distance(position_angle(t["ra"], t["dec"]), E.TAIL_PA) <= E.TAIL_HW
    g0, c0, _ = deredden(t["ra"], t["dec"], t["phot_g_mean_mag"], t["bp_rp"])
    s23 = U._s23_without_s1(t, e1, g0, c0)
    tmpl = U.template_table(t[s23 & ~on & (r >= 3.0)], mu)
    tmpl = tmpl[tmpl["pm_error"] < 0.5]
    s = load_members(U.TMP / f"ext_members_{VARIANT}.ecsv", exact=True, distance_kpc=D, mu_sys=mu)
    rp, sp = published_profile()
    keep = 0.5 * (s.err_r + s.err_t) < 0.4 * np.interp(s.r_arcsec, rp, sp)
    fit = Table.read(OUT / f"rings_ext_{VARIANT}.ecsv")
    return s, keep, tmpl, fit


def project(a, d, ea, ed, rho, phi):
    """Equatorial residual PM + covariance -> (mu_r, mu_t, err_r, err_t) as in load_members (phi = PA, N through E)."""
    cp, sp_ = np.sin(phi), np.cos(phi)              # cos_p = x/r = sin(PA), sin_p = y/r = cos(PA)
    mr = a * cp + d * sp_; mt = -a * sp_ + d * cp
    cov = rho * ea * ed
    er = np.sqrt(np.maximum((ea * cp) ** 2 + (ed * sp_) ** 2 + 2 * cov * cp * sp_, 0))
    et = np.sqrt(np.maximum((ea * sp_) ** 2 + (ed * cp) ** 2 - 2 * cov * cp * sp_, 0))
    return mr, mt, er, et


def realisation(s: MemberSample, keep, tmpl: Table, row, lo, hi, rng):
    m = keep & (s.r_arcsec >= lo) & (s.r_arcsec < hi)
    idx = np.flatnonzero(m)
    N = len(idx); Nc = int(round(row["n_cluster"])); Nf = N - Nc
    err = 0.5 * (s.err_r + s.err_t)
    emax = float(np.max(err[idx])); g = s.g_mag[idx]
    tsel = (np.asarray(tmpl["pm_error"]) <= emax) & (np.asarray(tmpl["g_mag"]) >= g.min() - 0.5) & (np.asarray(tmpl["g_mag"]) <= g.max() + 0.5)
    tt = tmpl[tsel]
    # field
    kf = rng.integers(0, len(tt), Nf); pf = idx[rng.integers(0, N, Nf)]
    fa = np.asarray(tt["mu_a"])[kf]; fd = np.asarray(tt["mu_d"])[kf]; fe = np.asarray(tt["pm_error"])[kf]
    # cluster donors: ring stars with |dmu| < 1
    don = idx[np.hypot(s.mu_r[idx], s.mu_t[idx]) < 1.0]
    pc = don[rng.integers(0, len(don), Nc)]
    phi_c = s.phi[pc]; ea, ed, rho = s.err_a[pc], s.err_d[pc], s.err_corr[pc]
    vr = row["mean_pmr"] + row["sigma_pmr"] * rng.normal(size=Nc)
    vt = row["mean_pmt"] + row["sigma_pmt"] * rng.normal(size=Nc)
    cp, sp_ = np.sin(phi_c), np.cos(phi_c)
    ta = cp * vr - sp_ * vt; td = sp_ * vr + cp * vt
    z1, z2 = rng.normal(size=Nc), rng.normal(size=Nc)
    oa = ta + ea * z1; od = td + ed * (rho * z1 + np.sqrt(np.maximum(1 - rho ** 2, 0)) * z2)
    # assemble
    pos = np.concatenate([pf, pc])
    a = np.concatenate([fa, oa]); d = np.concatenate([fd, od])
    eA = np.concatenate([fe, ea]); eD = np.concatenate([fe, ed]); R_ = np.concatenate([np.zeros(Nf), rho])
    phi = s.phi[pos]
    mr, mt, er, et = project(a, d, eA, eD, R_, phi)
    gm = np.concatenate([np.asarray(tt["g_mag"])[kf], s.g_mag[pc]])
    n = len(pos)
    smp = MemberSample(s.r_arcsec[pos], mr, mt, er, et, np.full(n, np.nan), gm, np.zeros(n, int), phi,
                       mu_a=a, mu_d=d, err_a=eA, err_d=eD, err_corr=R_, sys_a=s.sys_a[pos], sys_d=s.sys_d[pos],
                       mu_sys=s.mu_sys, exact=True)
    boot = tmpl[rng.integers(0, len(tmpl), len(tmpl))]
    fn = lambda **kw: field_density_2d(table=boot, r_min_arcsec=0.0, **kw)
    out = measure_rings(smp, np.ones(n, bool), np.array([lo, hi]), fn, lambda r: np.zeros_like(r), injection=INJECTION)
    return out[0], Nc


def run_shard(i: int, nshard: int) -> None:
    INJ.mkdir(parents=True, exist_ok=True)
    s, keep, tmpl, fit = setup()
    rows = {(r["r_lower"], r["r_upper"]): r for r in fit}
    recs = []
    t0 = time.time()
    for k in range(i, N_REAL, nshard):
        for j, (lo, hi) in enumerate(RINGS):
            rng = np.random.default_rng(100000 * j + k)
            row = rows[(lo, hi)]
            try:
                o, Nc = realisation(s, keep, tmpl, row, lo, hi, rng)
                recs.append((j, k, 1, o["sigma_pmr"], o["sigma_pmr_err"], o["sigma_pmt"], o["sigma_pmt_err"],
                             o["n_cluster"], Nc))
            except RingFitError:
                recs.append((j, k, 0, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan))
        if (k - i) // nshard % 10 == 0:
            print(f"shard {i}: realisation {k} done, {time.time() - t0:.0f} s", flush=True)
    np.savez(INJ / f"stage1_shard{i}.npz", recs=np.array(recs, float))


def collect() -> None:
    import glob
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    recs = np.concatenate([np.load(f)["recs"] for f in sorted(glob.glob(str(INJ / "stage1_shard*.npz")))])
    fit = Table.read(OUT / f"rings_ext_{VARIANT}.ecsv")
    rows = {(r["r_lower"], r["r_upper"]): r for r in fit}
    res = {}
    fig, ax = plt.subplots(2, 4, figsize=(16, 7))
    for j, (lo, hi) in enumerate(RINGS):
        R = recs[recs[:, 0] == j]; ok = R[:, 2] == 1
        row = rows[(lo, hi)]; d = {"n": int(len(R)), "fail_frac": float(1 - ok.mean())}
        for c, (vi, ei), truth in (("R", (3, 4), row["sigma_pmr"]), ("T", (5, 6), row["sigma_pmt"])):
            v, e = R[ok, vi], R[ok, ei]; pull = (v - truth) / e
            d[c] = {"truth": float(truth), "mean": float(v.mean()), "bias": float(v.mean() - truth),
                    "bias_err": float(v.std() / np.sqrt(len(v))), "bias_over_sigstat": float((v.mean() - truth) / np.median(e)),
                    "scatter": float(v.std()), "median_err": float(np.median(e)), "pull_sd": float(pull.std()),
                    "pull_mean": float(pull.mean()), "cov68": float(np.mean(np.abs(pull) < 1))}
            a = ax[0 if c == "R" else 1, j]
            a.hist(v, 30, color="0.6"); a.axvline(truth, color="r", label=f"truth {truth:.3f}")
            a.axvline(v.mean(), color="k", ls="--", label=f"mean {v.mean():.3f}")
            a.set_title(f"{lo:.0f}-{hi:.0f}\" sigma_{c}: pull sd {pull.std():.2f}, cov68 {np.mean(np.abs(pull) < 1):.2f}", fontsize=9)
            a.legend(fontsize=7); a.set_xlabel(f"recovered sigma_{c} [mas/yr]")
        d["ncl_true"] = float(np.nanmean(R[ok, 8])); d["ncl_fit_mean"] = float(np.nanmean(R[ok, 7]))
        res[f"{lo:.0f}-{hi:.0f}"] = d
        print(f"{lo:.0f}-{hi:.0f}: n={d['n']} fail {d['fail_frac']:.3f} | Ncl true {d['ncl_true']:.0f} fit {d['ncl_fit_mean']:.1f}")
        for c in ("R", "T"):
            q = d[c]
            print(f"   sigma_{c}: truth {q['truth']:.3f} mean {q['mean']:.3f} bias {q['bias']:+.4f}+-{q['bias_err']:.4f}"
                  f" ({q['bias_over_sigstat']:+.2f} sigma_stat)  scatter {q['scatter']:.3f} vs median err {q['median_err']:.3f}"
                  f"  pull sd {q['pull_sd']:.2f}  cov68 {q['cov68']:.3f}")
    fig.suptitle("V2 stage 1: Gaussian injections (truth = real-ring fit), field from bootstrap far-field template, variant A")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_ext_inj_stage1.png", dpi=100)
    (INJ / "stage1.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, default=0); ap.add_argument("--nshard", type=int, default=1)
    ap.add_argument("--collect", action="store_true"); ap.add_argument("--nreal", type=int, default=N_REAL)
    a = ap.parse_args()
    N_REAL = a.nreal
    collect() if a.collect else run_shard(a.shard, a.nshard)
