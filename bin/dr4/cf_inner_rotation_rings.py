"""Inner rotation rings from Gaia DR4 CF, uncorrected, for the rotation-field fit with a free CF offset (2026-12-19).

The CF-AGIS bias does not transfer from matched to unmatched CF stars (rc_boundary*.py, rc_crowding_gap.py), so no
correction is applied here: fit_rotation_field.py --inner cf adds a free additive CF offset (or two: 0-150", 150-300").
Sample: CF stars with G < 18.5 (MUSE-tested magnitude range, rc_muse_rot_mag.py), |residual PM| < 2.5 mas/yr (members),
0-300" in 30" rings. Estimator: weighted mean tangential PM about the centre after removing the systemic field incl.
perspective (rc_boundary.tang), weights 1/(sigma^2 + e^2), CF errors s(G, crowd) x K_HST(300-380"); errors from a 30"
spatial block bootstrap. Sign: omega Cen rotation gives mean_T < 0; stored as is.
Output: results/dr4/cf/cf_inner_rotation_rings.json (+ cf_inner_rotation_stars.npz: positions, weights). Usage: PYTHONPATH=src:bin/dr4 python bin/dr4/cf_inner_rotation_rings.py
"""
from __future__ import annotations

import json

import numpy as np

import rc_common as rc
from ocen_dm.kinematics import cf_dr4 as cf
from rc_boundary import CAL, OUT, tang

EDGES = np.arange(0, 301, 30.0)


def weights(v, e):
    sig2 = max(np.var(v) - np.median(e) ** 2, 0.04)
    return 1 / (sig2 + e ** 2)


def wmean_boot(x, y, v, e, nboot=300, seed=0, block=30.0):
    w = weights(v, e)
    m = np.sum(w * v) / np.sum(w)
    b = rc.block_ids(x, y, block); ub, inv = np.unique(b, return_inverse=True)
    mem = [np.flatnonzero(inv == k) for k in range(len(ub))]
    rng = np.random.default_rng(seed); bs = []
    for _ in range(nboot):
        ii = np.concatenate([mem[k] for k in rng.integers(0, len(ub), len(ub))])
        bs.append(np.sum(w[ii] * v[ii]) / np.sum(w[ii]))
    return float(m), float(np.std(bs, ddof=1))


def main() -> int:
    C = rc.load_cf()
    model = cf.ErrorModel(np.array(CAL["shape"]["s_nodes"]), CAL["shape"]["beta"], CAL["shape"]["fw"], CAL["shape"]["w"])
    eC = CAL["K_HST"]["300-380"][0] * model.scale(C["g"], C["crowd"]) * np.sqrt(0.5 * (C["ea"] ** 2 + C["ed"] ** 2))
    t, p = tang(C); r = np.hypot(C["x"], C["y"])
    sel = (C["g"] < 18.5) & (p < 2.5)
    rows = []; px, py, pw, pk = [], [], [], []
    for k, (lo, hi) in enumerate(zip(EDGES[:-1], EDGES[1:])):
        m = sel & (r >= lo) & (r < hi)
        px.append(C["x"][m]); py.append(C["y"][m]); pw.append(weights(t[m], eC[m])); pk.append(np.full(m.sum(), k))
        mt, et = wmean_boot(C["x"][m], C["y"][m], t[m], eC[m])
        rows.append(dict(r_lower=float(lo), r_upper=float(hi), r_median=float(np.median(r[m])), n=int(m.sum()),
                         mean_pmt=mt, mean_pmt_err=et, median_g=float(np.median(C["g"][m]))))
        print(f"{lo:4.0f}-{hi:4.0f}: N {m.sum():6d} r_med {np.median(r[m]):6.1f} mean_T {mt:+.4f}+-{et:.4f}", flush=True)
    out = dict(note=__doc__.split("\n")[0], selection="CF G<18.5, |res PM|<2.5, uncorrected", rings=rows)
    (OUT / "cf_inner_rotation_rings.json").write_text(json.dumps(out, indent=1))
    # star positions (x East, y North, arcsec) and the estimator's weights, so the fit can average the model the same way
    np.savez_compressed(OUT / "cf_inner_rotation_stars.npz", x=np.concatenate(px), y=np.concatenate(py),
                        w=np.concatenate(pw), ring=np.concatenate(pk))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
