#!/usr/bin/env python3
"""Count tracer MGE with an outer envelope (step 4 of the DR4-refit follow-up; user approved 2026-12-04).

Why: the production count tracer (bin/fit_count_tracer_mge.py -> tracer_mge_counts_c.json) is fitted to counts that
stop at 2400"; its widest populated Gaussian is 771" (1500" weight 9e-8), so beyond ~2000" it falls off a cliff that
no data require. The no-DM N-body shows this lowers the Jeans sigma_R at 2119" by 0.021 mas/yr (bin/dr4/
nbody_jeans_check.py); the data sit 0.030 above the fits there.

Same data, likelihood and fitter as production (HST F625W<19 + Gaia G<17 completeness-corrected counts with the tied
amplitude ratio; joint Poisson deviance), plus one extra term: the DR4 off-tail cluster members (mixture n_cluster of
results/dr4/ext/rings_ext_M_b.ecsv) in 2400-3000, 3000-3700, 3700-4500" -- a selection with a constant error ceiling
(0.091 mas/yr) beyond 2400", so only their SHAPE is used (free amplitude, profiled). Off-tail = PA farther than 45 deg
from the tail axis (120/300 deg): half of each annulus. Member-count errors: 1.2 sqrt(n_cluster) (Poisson plus the
field-mixture term; assumption, stated). Gaussian grid: production 1-1500" (12) plus 3000" and 6000".
Validation (not fitted): predicted off-tail members at 4500-5500 (counts-test excess 10 +- 4, W=0.6) and 5500-7000"
(M7 fit: 14.7).
Pass (adversarial review): count deviance (HST + Gaia + tie) worse by <= 2 than production.
Output: data/processed/kinematics/tracer_mge_counts_cenv.json, plots/tracer_mge_counts_cenv.png
Usage: PYTHONPATH=src python bin/fit_count_tracer_mge_env.py
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "bin"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from scipy.optimize import minimize

import fit_count_tracer_mge as P
from ocen_dm.kinematics.counts import tied_compare

SIGMAS = np.concatenate([P.SIGMAS, [3000.0, 6000.0]])
N = len(SIGMAS)
MEM_RINGS = [(2400.0, 3000.0), (3000.0, 3700.0), (3700.0, 4500.0)]
OFFTAIL_FRAC = 0.5


def sigma_at(fr, R):
    R = np.asarray(R, float)[..., None]
    return np.sum(fr / (2 * np.pi * SIGMAS ** 2) * np.exp(-0.5 * (R / SIGMAS) ** 2), axis=-1)


def ring_mass(fr, lo, hi, n=64):
    """Model counts (shape) in an annulus: integral of Sigma 2 pi R dR."""
    R = np.linspace(lo, hi, n); return np.trapezoid(sigma_at(fr, R) * 2 * np.pi * R, R)


def members():
    t = Table.read(ROOT / "results/dr4/ext/rings_ext_M_b.ecsv")
    n = np.array([float(t[np.isclose(t["r_lower"], lo)][0]["n_cluster"]) for lo, _ in MEM_RINGS])
    return n, 1.2 * np.sqrt(n)


def member_chi2(fr, n, e):
    m = np.array([OFFTAIL_FRAC * ring_mass(fr, lo, hi) for lo, hi in MEM_RINGS])
    w = 1 / e ** 2; a = np.sum(w * n * m) / np.sum(w * m * m)          # profiled amplitude
    return float(np.sum(((n - a * m) / e) ** 2)), a, m


def objective(z, num, den, tie, n, e, with_members=True):
    fr = P.fractions(z)
    try:
        tn, td, tt = tied_compare(num, den, sigma_at(fr, num.r_nodes), sigma_at(fr, den.r_nodes), tie)
    except ValueError:
        return 1e12
    c = tn["deviance"] + td["deviance"] + tt["chi2"]
    return c + (member_chi2(fr, n, e)[0] if with_members else 0.0)


def main() -> int:
    num, den, tie = P.load()
    n, e = members()
    prod = json.loads((P.KIN / "tracer_mge_counts_c.json").read_text())
    rng = np.random.default_rng(2026)
    zp = np.full(N, -25.0)
    for s, f in zip(prod["sigmas_arcsec"], prod["fractions"]):
        zp[np.argmin(np.abs(SIGMAS - s))] = np.log(max(f, 1e-11))
    starts = [zp, zp.copy(), np.zeros(N)] + [rng.normal(0, 2, N) for _ in range(7)]
    starts[1][-2:] = np.log(1e-3)                                     # production + a small envelope
    res = [minimize(objective, z, args=(num, den, tie, n, e), method="L-BFGS-B", bounds=[(-25, 5)] * N,
                    options=dict(maxiter=4000, maxfun=200000)) for z in starts]
    for r in res:
        print(f"start: objective {r.fun:.3f} ({r.nit} it)")
    best = min(res, key=lambda r: r.fun); fr = P.fractions(best.x)
    tn, td, tt = tied_compare(num, den, sigma_at(fr, num.r_nodes), sigma_at(fr, den.r_nodes), tie)
    c2m, amp, m = member_chi2(fr, n, e)
    prod_obj = prod["fit"]["objective"]
    counts_dev = tn["deviance"] + td["deviance"] + tt["chi2"]
    print(f"counts deviance: production {prod_obj:.3f} -> envelope {counts_dev:.3f} (change {counts_dev - prod_obj:+.3f}; pass <= +2)")
    pfr = np.array(prod["fractions"]); psig = np.array(prod["sigmas_arcsec"])
    prod_sigma = lambda R: np.sum(pfr / (2 * np.pi * psig ** 2) * np.exp(-0.5 * (np.asarray(R, float)[..., None] / psig) ** 2), axis=-1)
    pm = np.array([OFFTAIL_FRAC * np.trapezoid(prod_sigma(np.linspace(lo, hi, 64)) * 2 * np.pi * np.linspace(lo, hi, 64), np.linspace(lo, hi, 64)) for lo, hi in MEM_RINGS])
    print(f"members 2400-4500 (off-tail n_cluster): {n.round(1)} | envelope model {np.round(amp * m, 1)} chi2 {c2m:.2f}/2"
          f" | production model (same amplitude) {np.round(amp * pm, 1)}")
    val = [(4500.0, 5500.0, "10 +- 4 (counts test, |dmu|<0.6)"), (5500.0, 7000.0, "14.7 (M7 mixture fit)")]
    for lo, hi, obs in val:
        print(f"  validation {lo:.0f}-{hi:.0f}: envelope predicts {amp * OFFTAIL_FRAC * ring_mass(fr, lo, hi):.1f} off-tail members; observed {obs}")
    keep = fr > 1e-8
    rec = dict(sigmas_arcsec=SIGMAS[keep].tolist(), fractions=(fr[keep] / fr[keep].sum()).tolist(), rms_mag=0.0,
               max_abs_resid_mag=0.0, n_grid=64,
               fit=dict(created_utc=datetime.now(timezone.utc).isoformat(), n_gauss=N, sigma_grid_arcsec=SIGMAS.tolist(),
                        objective=float(best.fun), objectives_all_starts=[float(r.fun) for r in res],
                        counts_deviance=float(counts_dev), production_counts_deviance=float(prod_obj),
                        deviance_hst=tn["deviance"], deviance_gaia=td["deviance"], tie_chi2=tt["chi2"],
                        member_rings=MEM_RINGS, member_n_cluster=n.tolist(), member_err=e.tolist(), member_chi2=c2m,
                        member_amplitude=amp, inputs=["ocen_counts_hst_f625w19_c", "ocen_counts_gaia_g17_c",
                                                      "ocen_counts_tie_c", "results/dr4/ext/rings_ext_M_b.ecsv (n_cluster)"],
                        note="production count tracer + outer envelope from DR4 off-tail members (shape only)"))
    (P.KIN / "tracer_mge_counts_cenv.json").write_text(json.dumps(rec, indent=1) + "\n")
    print("fractions:", {f"{s:.0f}": round(float(f), 7) for s, f in zip(SIGMAS, fr)})
    # figure: surface density (production vs envelope), counts and members
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    Rg = np.geomspace(1, 8000, 500); a_h = tn["amplitude"]
    ax[0].loglog(Rg, a_h * prod_sigma(Rg) * 3600, "k--", lw=1, label="production count MGE")
    ax[0].loglog(Rg, a_h * sigma_at(fr, Rg) * 3600, "C3-", lw=1.2, label="MGE + envelope")
    for p, t, fld, scale, col, lab in ((num, tn, 0., 1., "C0", "HST F625W<19"), (den, td, td["field"], tt["ratio"], "C2", "Gaia G<17 x ratio")):
        c = np.ones(p.n) if p.completeness is None else np.asarray(p.completeness)
        d = (p.counts / p.area_arcsec2 - fld) / c * 3600.; er = np.sqrt(p.counts) / p.area_arcsec2 / c * 3600.
        ax[0].errorbar(np.sqrt(p.r_lower * p.r_upper), d * scale, er * scale, fmt="o", ms=3, color=col, label=lab)
    areas = np.array([OFFTAIL_FRAC * np.pi * (hi ** 2 - lo ** 2) for lo, hi in MEM_RINGS])
    Rm = np.array([np.sqrt(lo * hi) for lo, hi in MEM_RINGS])
    sc = a_h / amp                                                     # members on the HST count scale
    ax[0].errorbar(Rm, n / areas * sc * 3600, e / areas * sc * 3600, fmt="s", color="C1", ms=5, label="DR4 off-tail members (shape)")
    for lo, hi, ob, eo in ((4500, 5500, 10, 4), (5500, 7000, 14.7, 5)):
        ar = OFFTAIL_FRAC * np.pi * (hi ** 2 - lo ** 2)
        ax[0].errorbar(np.sqrt(lo * hi), ob / ar * sc * 3600, eo / ar * sc * 3600, fmt="s", mfc="none", color="C1", ms=5)
    ax[0].axvline(2400, color="0.6", ls=":"); ax[0].set_ylim(1e-4, None); ax[0].set_xlabel("R [arcsec]")
    ax[0].set_ylabel("Sigma [stars/arcmin^2, HST F625W<19 scale]"); ax[0].legend(fontsize=7)
    r3 = np.geomspace(100, 8000, 300)
    for f_, s_, st, lab in ((pfr, psig, "k--", "production"), (fr, SIGMAS, "C3-", "envelope")):
        nu = np.sum(f_ / ((2 * np.pi) ** 1.5 * s_ ** 3) * np.exp(-0.5 * (r3[:, None] / s_) ** 2), axis=1)
        ax[1].plot(r3, np.gradient(np.log(nu), np.log(r3)), st, label=lab)
    ax[1].set_xscale("log"); ax[1].set_ylim(-20, 0); ax[1].set_xlabel("r [arcsec]"); ax[1].set_ylabel("dln nu / dln r (3D)")
    ax[1].axvline(2119, color="0.6", ls=":"); ax[1].legend(fontsize=8)
    fig.suptitle("Count tracer with an outer envelope constrained by DR4 off-tail members (2400-4500\")")
    fig.tight_layout(); fig.savefig(ROOT / "plots/tracer_mge_counts_cenv.png", dpi=120)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
