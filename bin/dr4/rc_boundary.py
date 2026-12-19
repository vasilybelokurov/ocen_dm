"""Data-driven choice of the CF / standard-DR4 boundary for the inner rotation dataset (2026-12-19; reviews
docs/reviews/{codex,fable}_cf_dataset_20261219.md).

1. PA dependence of the CF - AGIS bias: in 300-460" and 460-900" (G < 18.5, loose AGIS), fit per-G offsets + vT, vR + m=2
   tangential modulation (c2T, s2T). m=1 modulation of T is degenerate with a translation and is absorbed by the offsets.
   A significant m=2 amplitude means the ring-average correction does not hold around the ring.
2. Held-out validation: CF rotation (G < 18.5, CF stars NOT matched to AGIS, members) corrected by the CF - AGIS bias
   measured at 300-460" on G < 18.5 pairs, compared with AGIS (strict, members) rotation with the same estimator, in
   300-380, 380-460 (calibration zone) and 460-600, 600-750" (held out).
Estimator: error-weighted mean of the tangential residual PM (systemic field incl. perspective removed), weights
1/(sigma^2 + e^2) with sigma from the ring; CF errors scaled by the calibrated s(G, crowd) x K_HST(300-380"); members
|residual| < 2.5 mas/yr; errors from a 60" block bootstrap.
Output: results/dr4/cf/rc_boundary.json. Usage: PYTHONPATH=src:bin/dr4 python bin/dr4/rc_boundary.py
"""

from __future__ import annotations

import json

import numpy as np

import rc_common as rc
from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.paths import project_root
from rc_tangential import GB, gbin

OUT = project_root() / "results" / "dr4" / "cf"
CAL = json.loads((OUT / "calibration.json").read_text())


def wmean_boot(x, y, v, e, nboot=300, seed=0):
    sig2 = max(np.var(v) - np.median(e) ** 2, 0.04)
    w = 1 / (sig2 + e ** 2)
    m = np.sum(w * v) / np.sum(w)
    b = rc.block_ids(x, y); ub, inv = np.unique(b, return_inverse=True)
    mem = [np.flatnonzero(inv == k) for k in range(len(ub))]
    rng = np.random.default_rng(seed); bs = []
    for _ in range(nboot):
        ii = np.concatenate([mem[k] for k in rng.integers(0, len(ub), len(ub))])
        bs.append(np.sum(w[ii] * v[ii]) / np.sum(w[ii]))
    return float(m), float(np.std(bs, ddof=1)), int(len(v))


def tang(X):
    fa, fd = rc.systemic(X["x"], X["y"])
    a, d = X["a"] - fa, X["d"] - fd
    phi = np.arctan2(X["x"], X["y"])
    return -a * np.cos(phi) + d * np.sin(phi), np.hypot(a, d)


def main() -> int:
    C = rc.load_cf(); L = rc.load_agis("loose"); A = rc.load_agis("dr4")
    res = {}
    ic, il, _, _ = rc.mutual_match(C, L, 0.15)
    D = rc.diff(C, L, ic, il); r = np.hypot(D["x"], D["y"]); g = D["g"] < 18.5
    res["pa"] = {}
    for lo, hi in ((300, 460), (460, 900)):
        m = g & (r >= lo) & (r < hi)
        o = rc.fit_boot(D, ["vT", "vR", "c2T", "s2T"], m, nboot=300, groups=gbin(D["g"]), ngroups=len(GB) - 1)
        amp = float(np.hypot(o["theta"][2], o["theta"][3]))
        res["pa"][f"{lo}-{hi}"] = dict(o, m2_amp=amp)
        print(f"PA {lo}-{hi} N {o['n']}: vT {o['theta'][0]:+.4f}+-{o['err'][0]:.4f}  c2T {o['theta'][2]:+.4f}+-{o['err'][2]:.4f}"
              f"  s2T {o['theta'][3]:+.4f}+-{o['err'][3]:.4f}", flush=True)
    m = g & (r >= 300) & (r < 460)
    cal = rc.fit_boot(D, ["vT", "vR"], m, nboot=300, groups=gbin(D["g"]), ngroups=len(GB) - 1)
    bias, bias_e = cal["theta"][0], cal["err"][0]
    res["bias_300_460_G185"] = [bias, bias_e, cal["n"]]
    print(f"bias (300-460, G<18.5): {bias:+.4f}+-{bias_e:.4f} N {cal['n']}", flush=True)

    model = cf.ErrorModel(np.array(CAL["shape"]["s_nodes"]), CAL["shape"]["beta"], CAL["shape"]["fw"], CAL["shape"]["w"])
    K = CAL["K_HST"]["300-380"][0]
    eC = K * model.scale(C["g"], C["crowd"]) * np.sqrt(0.5 * (C["ea"] ** 2 + C["ed"] ** 2))
    eA = np.sqrt(0.5 * (A["ea"] ** 2 + A["ed"] ** 2))
    tC, pC = tang(C); tA, pA = tang(A)
    rC = np.hypot(C["x"], C["y"]); rA = np.hypot(A["x"], A["y"])
    selC = (C["g"] < 18.5) & ~C["in_agis"].astype(bool) & (pC < 2.5)
    selA = pA < 2.5
    res["validation"] = []
    for lo, hi, role in ((300, 380, "calibration zone"), (380, 460, "calibration zone"), (460, 600, "held out"),
                         (600, 750, "held out")):
        mc = selC & (rC >= lo) & (rC < hi); ma = selA & (rA >= lo) & (rA < hi)
        c = wmean_boot(C["x"][mc], C["y"][mc], tC[mc], eC[mc])
        a = wmean_boot(A["x"][ma], A["y"][ma], tA[ma], eA[ma], seed=1)
        corr = c[0] - bias
        diff = corr - a[0]; de = float(np.sqrt(c[1] ** 2 + bias_e ** 2 + a[1] ** 2))
        res["validation"].append({"lo": lo, "hi": hi, "role": role, "cf_raw": c, "cf_corrected": [corr, float(np.hypot(c[1], bias_e))],
                                  "agis": a, "diff": [diff, de]})
        print(f"{lo}-{hi} ({role}): CF raw {c[0]:+.4f}+-{c[1]:.4f} (N {c[2]})  CF corr {corr:+.4f}  AGIS {a[0]:+.4f}+-{a[1]:.4f}"
              f" (N {a[2]})  diff {diff:+.4f}+-{de:.4f} ({diff / de:+.1f} sig)", flush=True)
    (OUT / "rc_boundary.json").write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
