#!/usr/bin/env python3
"""Step 1 of the DR4-refit follow-up (adversarial review 2026-12-04): is the ring-9 (2119") excess a tracer-density
effect or non-equilibrium heating at the edge?

Uses the no-DM N-body present-day snapshot (results/nbody/A_nodm/orbit/snap_today.npz; all particles, species 0 =
luminous tracer, species 1 = remnants), centred by shrinking spheres (run_nbody.cluster_centre).
  truth      projected sigma_R, sigma_T of luminous particles in the 9 Gaia rings, averaged over 3 orthogonal lines of
             sight (rings in pc at D = OCEN_DISTANCE_KPC); km/s converted to mas/yr at that D.
  Jeans-own  spherical anisotropic Jeans with the N-body's own luminous density nu(r), total enclosed mass M(r) and
             luminous anisotropy beta(r) (3D log bins), projected with the same rings.
  Jeans-cut  the same, but the tracer replaced by a Gaussian MGE fitted (NNLS, the production sigma grid
             1-1500") to the N-body's projected luminous density at R < 2400" only, as our count tracer was built.
Reading (fixed before running): Jeans-own within 0.005 mas/yr of truth at 2119" -> equilibrium Jeans works at the edge;
then Jeans-cut minus Jeans-own at 2119" measures what a Gaussian-truncated tracer does (compare with the data-model
residual +0.030). N-body truth above Jeans-own by > 0.01 -> non-equilibrium heating.
Output: printed table, results/dr4/ext/nbody_jeans_check.json, plots/dr4_nbody_jeans_check.png
Usage: PYTHONPATH=src python bin/dr4/nbody_jeans_check.py
"""
from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid as ctr
from scipy.optimize import nnls

from ocen_dm.cluster import OCEN_DISTANCE_KPC as D
from ocen_dm.paths import project_root

sys.path.insert(0, str(project_root() / "bin" / "nbody"))
from run_nbody import cluster_centre  # noqa: E402

G = 4.30091e-3                                   # pc (km/s)^2 / Msun
PC = D * 1e3 / 206264.806                        # pc per arcsec
K = 4.74047 * D                                  # km/s per mas/yr
EDGES = np.array([300, 380, 460, 582, 737, 934, 1182, 1497, 1895, 2400.])
SIG_GRID = np.geomspace(1.0, 1500.0, 12)         # production tracer sigma grid (arcsec)


def jeans_project(r, nu, M, beta, rings_lo, rings_hi):
    """Spherical Jeans sigma_r from nu, M, beta on grid r (pc); projected PM-radial / -tangential dispersions
    (km/s), averaged over each ring with weight Sigma(R) R dR."""
    lnr = np.log(r); g = G * M / r ** 2
    I = np.exp(ctr(2 * beta, lnr, initial=0))
    f = nu * g * I * r
    nsr2 = (np.trapezoid(f, lnr) - ctr(f, lnr, initial=0)) / I
    out = []
    for lo, hi in zip(rings_lo, rings_hi):
        Rg = np.linspace(lo, hi, 12); S = []; SR = []; ST = []
        for R in Rg:
            m = r > R * 1.0001; rr = r[m]; w = rr * rr / np.sqrt(rr ** 2 - R ** 2); b = beta[m]; q = nsr2[m]
            S.append(2 * np.trapezoid(nu[m] * w, np.log(rr)))
            SR.append(2 * np.trapezoid(q * (1 - b + b * R ** 2 / rr ** 2) * w, np.log(rr)))
            ST.append(2 * np.trapezoid(q * (1 - b) * w, np.log(rr)))
        S, SR, ST = map(np.asarray, (S, SR, ST))
        out.append((np.sqrt(np.trapezoid(SR * Rg, Rg) / np.trapezoid(S * Rg, Rg)),
                    np.sqrt(np.trapezoid(ST * Rg, Rg) / np.trapezoid(S * Rg, Rg))))
    return np.array(out)


def main() -> int:
    run = project_root() / "results" / "nbody" / "A_nodm"
    snap = np.load(run / "orbit" / "snap_today.npz"); ics = np.load(run / "ics.npz")
    pos, vel, mass = snap["pos"].astype(float), snap["vel"].astype(float), ics["mass"].astype(float)
    lum = ics["species"] == 0
    c, vc = cluster_centre(pos, vel, mass, lum, np.median(pos[lum], axis=0))
    x, v = pos - c, vel - vc
    r3 = np.linalg.norm(x, axis=1)
    lo_pc, hi_pc = EDGES[:-1] * PC, EDGES[1:] * PC
    rmid = np.sqrt(EDGES[:-1] * EDGES[1:])

    # truth: 3 orthogonal lines of sight
    tR, tT = [], []
    for ax in range(3):
        a, b = [k for k in range(3) if k != ax]
        X, Y = x[lum, a], x[lum, b]; VX, VY = v[lum, a], v[lum, b]
        R = np.hypot(X, Y); vR = (X * VX + Y * VY) / R; vT = (X * VY - Y * VX) / R
        tR.append([np.std(vR[(R >= l) & (R < h)]) for l, h in zip(lo_pc, hi_pc)])
        tT.append([np.std(vT[(R >= l) & (R < h)]) for l, h in zip(lo_pc, hi_pc)])
    tR, tT = np.mean(tR, 0), np.mean(tT, 0)
    nring = [int(np.sum(lum & (np.hypot(x[:, 0], x[:, 1]) >= l) & (np.hypot(x[:, 0], x[:, 1]) < h))) for l, h in zip(lo_pc, hi_pc)]

    # 3D profiles
    rb = np.geomspace(0.05, 2000, 90); rc = np.sqrt(rb[1:] * rb[:-1])
    nl, _ = np.histogram(r3[lum], rb, weights=mass[lum])
    nu = nl / (4 / 3 * np.pi * (rb[1:] ** 3 - rb[:-1] ** 3))
    M_all = np.array([mass[r3 < q].sum() for q in rc])
    xl, vl, rl = x[lum], v[lum], r3[lum]
    vr = np.sum(xl * vl, 1) / rl; vt2 = np.sum(vl ** 2, 1) - vr ** 2
    beta = np.zeros(len(rc))
    for i in range(len(rc)):
        m = (rl >= rb[i]) & (rl < rb[i + 1])
        if m.sum() > 30:
            sr2 = np.var(vr[m]); beta[i] = 1 - 0.5 * np.mean(vt2[m]) / sr2
    ok = nu > 0
    r = np.geomspace(0.1, 1500, 3000)
    nu_i = np.exp(np.interp(np.log(r), np.log(rc[ok]), np.log(nu[ok]), right=-np.inf))
    M_i = np.interp(r, rc, M_all)
    good = np.array([((rl >= rb[i]) & (rl < rb[i + 1])).sum() > 30 for i in range(len(rc))])
    beta_i = np.interp(np.log(r), np.log(rc[good]), beta[good])
    own = jeans_project(r, nu_i, M_i, beta_i, lo_pc, hi_pc)

    # Gaussian MGE fitted to the projected luminous density at R < 2400" (mean of 3 projections)
    Rb = np.geomspace(1, 2400, 60) * PC; Rc = np.sqrt(Rb[1:] * Rb[:-1])
    Sig = np.mean([np.histogram(np.hypot(*xl[:, [a, b]].T), Rb, weights=mass[lum])[0] / (np.pi * (Rb[1:] ** 2 - Rb[:-1] ** 2))
                   for a, b in ((0, 1), (0, 2), (1, 2))], axis=0)
    s_pc = SIG_GRID * PC
    A = np.exp(-Rc[:, None] ** 2 / (2 * s_pc ** 2)) / (2 * np.pi * s_pc ** 2)
    w = 1 / np.maximum(Sig, Sig[Sig > 0].min())                  # fit in relative (log-like) terms
    keepb = Sig > 0
    Lg, _ = nnls(A[keepb] * w[keepb, None], Sig[keepb] * w[keepb])
    nu_cut = np.sum(Lg / ((2 * np.pi) ** 1.5 * s_pc ** 3) * np.exp(-r[:, None] ** 2 / (2 * s_pc ** 2)), axis=1)
    cut = jeans_project(r, nu_cut, M_i, beta_i, lo_pc, hi_pc)

    res = {"rings_arcsec": rmid.round(0).tolist(), "n_lum_per_ring": nring,
           "truth_R": (tR / K).round(4).tolist(), "truth_T": (tT / K).round(4).tolist(),
           "jeans_own_R": (own[:, 0] / K).round(4).tolist(), "jeans_own_T": (own[:, 1] / K).round(4).tolist(),
           "jeans_cut_R": (cut[:, 0] / K).round(4).tolist(), "jeans_cut_T": (cut[:, 1] / K).round(4).tolist(),
           "mge_weights": (Lg / Lg.sum()).round(6).tolist()}
    print("ring    N_lum   truth R / T      Jeans-own R / T    Jeans-cut R / T   (mas/yr)   own-truth R   cut-own R")
    for i in range(len(rmid)):
        print(f"{rmid[i]:5.0f} {nring[i]:7d}   {tR[i]/K:.4f} {tT[i]/K:.4f}   {own[i,0]/K:.4f} {own[i,1]/K:.4f}    {cut[i,0]/K:.4f} {cut[i,1]/K:.4f}"
              f"      {(own[i,0]-tR[i])/K:+.4f}     {(cut[i,0]-own[i,0])/K:+.4f}")
    print("MGE weights (sigma arcsec: frac):", {f"{s:.0f}": round(float(q), 5) for s, q in zip(SIG_GRID, Lg / Lg.sum())})
    (project_root() / "results" / "dr4" / "ext" / "nbody_jeans_check.json").write_text(json.dumps(res, indent=1))
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.4))
    for j, (comp, t, o, cc) in enumerate((("sigma_R", tR, own[:, 0], cut[:, 0]), ("sigma_T", tT, own[:, 1], cut[:, 1]))):
        axs[j].plot(rmid, t / K, "ko", label="N-body truth (luminous, 3 LOS)")
        axs[j].plot(rmid, o / K, "C0-", label="Jeans, N-body's own density")
        axs[j].plot(rmid, cc / K, "C3--", label="Jeans, Gaussian MGE fitted < 2400\"")
        axs[j].set_xscale("log"); axs[j].set_xlabel("R [arcsec]"); axs[j].set_ylabel(f"{comp} [mas/yr]"); axs[j].legend(fontsize=8)
    rr = r / PC
    axs[2].loglog(rr, nu_i, "C0-", label="N-body luminous nu(r)"); axs[2].loglog(rr, nu_cut, "C3--", label="Gaussian MGE (< 2400\" fit)")
    axs[2].set_ylim(nu_i[nu_i > 0].min() * 0.1, nu_i.max() * 2); axs[2].set_xlim(1, 1e4)
    axs[2].axvline(2400, color="0.6", ls=":"); axs[2].set_xlabel("r [arcsec]"); axs[2].set_ylabel("nu [Msun/pc^3]"); axs[2].legend(fontsize=8)
    fig.suptitle("No-DM N-body: does a Gaussian-truncated tracer bias the outer Jeans dispersions?")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_nbody_jeans_check.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
