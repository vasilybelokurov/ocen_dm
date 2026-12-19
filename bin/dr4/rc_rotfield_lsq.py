"""Rotation-field ML with a checked optimiser, and the CF-offset profile (2026-12-19; Codex review
docs/reviews/codex_cf_rotfield_next_20261219.md).

The fit_rotation_field.py posterior is a fixed-variance Gaussian likelihood with flat box priors, so ML = bounded nonlinear
least squares on the standardised residuals (MUSE (v - model)/sqrt(var); PM rings (data - model)/err). Optimiser:
scipy least_squares, method 'trf' (bounded trust region), x_scale per parameter, then 'dogbox' polished from the trf optimum
as the second optimiser. Inclination lower bound 27 deg (q^2 > 0.05 for q' = 0.90 needs cos^2 i < 0.8, i > 26.6 deg).
Starts: 3 fixed (earlier solutions) + N_RAND random within plausible ranges. Acceptance: best and second-best distinct starts
agree to dlnL < 0.01, trf vs dogbox agree to dlnL < 0.01, projected gradient small (reported).
Modes:
  free <inner>               ML with d_cf free (inner cf) or none (inner t10)
  profile <d_lo> <d_hi> <step>   ML with d_cf fixed on a grid (inner cf)
Output: results/rotation/rotfield_lsq_<mode>[_<range>].json. Usage:
  PYTHONPATH=src python bin/dr4/rc_rotfield_lsq.py free cf
  PYTHONPATH=src python bin/dr4/rc_rotfield_lsq.py profile -2.5 -1.5 0.1
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import fit_rotation_field as F  # noqa: E402

N_RAND = 4
FIXED = [[1.7, 7.3, 10.3, 8.8, 3.6, 0.05, 43.6, 104.1, 232.8],
         [4.5, 6.4, 11.6, 8.5, 3.6, 0.05, 40.0, 104.4, 232.8],
         [2.7, 5.8, 10.8, 8.8, 3.6, 0.05, 47.0, 104.0, 232.8]]
SCALE = np.r_[np.ones(6), 2.0, 1.0, 0.1]


def make(inner, dfix=None):
    data = F.load_data("dr4", inner)
    n_off = 0 if inner == "t10" else 1
    pb = F.Problem(data, F.Field("cylindrical"), n_off)
    lo, hi = pb.lo.copy(), pb.hi.copy()
    lo[6] = 27.0
    free = np.ones(len(lo), bool)
    if n_off and dfix is not None:
        free[-1] = False

    def full(q):
        p = np.empty(len(lo)); p[free] = q
        if not free[-1]:
            p[-1] = dfix
        return p

    def resid(q):
        p = full(q)
        m = pb.model(p)
        if m is None:
            return np.full(len(data["v"]) + len(data["pm_v"]), 1e3)
        vl, ring, _ = m
        return np.r_[(data["v"] - vl) / np.sqrt(data["var"]), (data["pm_v"] - ring) / data["pm_e"]]

    return pb, resid, full, lo[free], hi[free], free


def fit(inner, dfix=None, seed=0):
    pb, resid, full, lo, hi, free = make(inner, dfix)
    rng = np.random.default_rng(seed)
    nd = int(free.sum())
    starts = [np.array(s + ([0.0] if nd == 10 else []), float) for s in FIXED]
    for _ in range(N_RAND):
        s = np.r_[rng.uniform(0.5, 6), rng.uniform(3, 9), rng.uniform(8, 13), rng.uniform(6, 11), rng.uniform(2, 5),
                  rng.uniform(0, 1), rng.uniform(34, 50), rng.uniform(100, 108), 232.8]
        if nd == 10:
            s = np.r_[s, rng.uniform(-2, 1.5)]
        starts.append(s)
    xs = np.r_[SCALE, 0.5][:nd]
    runs = []
    for s in starts:
        s = np.clip(s, lo + 1e-6, hi - 1e-6)
        r = least_squares(resid, s, bounds=(lo, hi), method="trf", x_scale=xs, diff_step=1e-6, xtol=1e-10, ftol=1e-12,
                          gtol=1e-10, max_nfev=3000)
        runs.append((0.5 * np.sum(r.fun ** 2), r))
    runs.sort(key=lambda t: t[0])
    best = runs[0][1]
    pol = least_squares(resid, best.x, bounds=(lo, hi), method="dogbox", x_scale=xs, diff_step=1e-6, xtol=1e-10,
                        ftol=1e-12, gtol=1e-10, max_nfev=3000)
    c_trf, c_dog = runs[0][0], 0.5 * np.sum(pol.fun ** 2)
    # agreement of distinct starts: how many starts reach within 0.01 of the best cost
    n_agree = int(sum(c - c_trf < 0.01 for c, _ in runs))
    g = best.jac.T @ best.fun
    act = (best.x - lo < 1e-4) | (hi - best.x < 1e-4)
    p = full(best.x if c_trf <= c_dog else pol.x)
    return dict(d_fix=dfix, params=p.tolist(), cost=float(min(c_trf, c_dog)), cost_trf=float(c_trf), cost_dogbox=float(c_dog),
                n_starts=len(runs), n_agree=n_agree, start_costs=[float(c) for c, _ in runs],
                grad_max_free=float(np.max(np.abs(g[~act]))) if np.any(~act) else 0.0, active_bounds=act.tolist(),
                status=int(best.status))


def main() -> int:
    mode = sys.argv[1]
    out = F.ROOT / "results" / "rotation"
    if mode == "free":
        inner = sys.argv[2]
        res = fit(inner)
        p = res["params"]
        print(f"free {inner}: cost {res['cost']:.3f} (trf {res['cost_trf']:.3f} dogbox {res['cost_dogbox']:.3f}) agree "
              f"{res['n_agree']}/{res['n_starts']} grad {res['grad_max_free']:.2e} incl {p[6]:.2f} pa {p[7]:.2f}"
              + (f" d_cf {p[9]:+.3f}" if len(p) > 9 else "") + f" nodes {np.round(p[:6], 2).tolist()}", flush=True)
        (out / f"rotfield_lsq_free_{inner}.json").write_text(json.dumps(res, indent=1))
    else:
        d_lo, d_hi, step = map(float, sys.argv[2:5])
        grid = np.round(np.arange(d_lo, d_hi + step / 2, step), 3)
        rows = []
        for k, d in enumerate(grid):
            res = fit("cf", float(d), seed=k)
            rows.append(res)
            p = res["params"]
            print(f"d_cf {d:+.2f}: cost {res['cost']:.3f} (trf-dog {res['cost_trf'] - res['cost_dogbox']:+.4f}) agree "
                  f"{res['n_agree']}/{res['n_starts']} incl {p[6]:.2f} v30 {p[0]:.2f} v90 {p[1]:.2f}", flush=True)
        (out / f"rotfield_lsq_profile_{d_lo:+.2f}_{d_hi:+.2f}.json").write_text(json.dumps(rows, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
