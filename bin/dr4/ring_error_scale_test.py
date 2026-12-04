#!/usr/bin/env python3
"""Are the quoted DR4 PM errors right in the crowded inner rings? (Fable/Codex review, JOURNAL 2026-12-04.)

Model, per star i in ring j, component c (R, T):  mu_ci ~ N(m_jc, s0_jc^2 + k^2 err_ci^2)
with free mean m_jc and intrinsic dispersion s0_jc per ring and component, and ONE error scale k shared by all.
k = 1: quoted errors right. k >> 1: errors underestimated (faint stars broadened).
Rule fixed before running: k within 2 sigma of 1 (profile -2 dlnL < 4 at k = 1) -> errors fine, ring-1 excess is
chance; k above 1 by more than 2 sigma -> errors underestimated.
Test set: rings 300-380 + 380-460 jointly. Control: 460-582 alone (expected k ~ 1). Also per-component k (diagnostic).
Sample: adopted selection (data/processed/dr4/ext_members_A.ecsv, error ceiling 0.4 sigma_VB21), |mu| < 2 mas/yr
(field fraction ~0 in these rings; removes 13 far outliers), PMs relative to the adopted mu_sys, exact projection.
Output: printed table, results/dr4/ext/ring_error_scale.json, plots/dr4_ring_error_scale.png
Usage: PYTHONPATH=src python bin/dr4/ring_error_scale_test.py
"""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize

from ocen_dm.kinematics.outer_profile import load_members
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import processed_dir, project_root

MU = tuple(json.loads((project_root() / "results" / "dr4" / "bridge_rings.json").read_text())["B"]["mu_sys"])
KGRID = np.linspace(0.5, 4.0, 71)


def nll_sets(sets, k):
    """-lnL profiled over (mean, s0) of every set at fixed k. sets: list of (mu, err)."""
    tot = 0.0
    for mu, e in sets:
        def f(p):
            v = p[1] ** 2 + (k * e) ** 2
            return 0.5 * np.sum((mu - p[0]) ** 2 / v + np.log(v))
        r = minimize(f, [np.mean(mu), np.std(mu)], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-8})
        tot += r.fun
    return tot


def profile(sets):
    prof = np.array([nll_sets(sets, k) for k in KGRID])
    d = 2 * (prof - prof.min())
    i = int(np.argmin(prof))
    inside = KGRID[d < 1.0]
    return {"k_best": float(KGRID[i]), "k_lo1": float(inside.min()), "k_hi1": float(inside.max()),
            "m2dlnL_at_k1": float(np.interp(1.0, KGRID, d)), "curve": d.round(3).tolist()}


def main() -> int:
    s = load_members(processed_dir() / "dr4" / "ext_members_A.ecsv", exact=True, mu_sys=MU)
    rp, sp = published_profile()
    keep = (0.5 * (s.err_r + s.err_t) < 0.4 * np.interp(s.r_arcsec, rp, sp)) & (np.hypot(s.mu_r, s.mu_t) < 2.0)

    def sets_for(rings, comps=("R", "T")):
        out = []
        for lo, hi in rings:
            m = keep & (s.r_arcsec >= lo) & (s.r_arcsec < hi)
            for c in comps:
                out.append((s.mu_r[m], s.err_r[m]) if c == "R" else (s.mu_t[m], s.err_t[m]))
        return out

    cases = {
        "test: 300-460 R+T": sets_for([(300, 380), (380, 460)]),
        "test: 300-460 R only": sets_for([(300, 380), (380, 460)], ("R",)),
        "test: 300-460 T only": sets_for([(300, 380), (380, 460)], ("T",)),
        "ring 300-380 R+T": sets_for([(300, 380)]),
        "ring 380-460 R+T": sets_for([(380, 460)]),
        "control: 460-582 R+T": sets_for([(460, 582)]),
        "control: 460-582 R only": sets_for([(460, 582)], ("R",)),
        "control: 460-582 T only": sets_for([(460, 582)], ("T",)),
        "control: 582-737 R+T": sets_for([(582, 737)]),
        "control: 582-737 R only": sets_for([(582, 737)], ("R",)),
        "control: 582-737 T only": sets_for([(582, 737)], ("T",)),
    }
    res = {}
    print(f"{'case':24s} {'N stars':>8s}  k best  [68% range]   -2dlnL at k=1  median err")
    for name, st in cases.items():
        r = profile(st)
        r["n_stars"] = int(sum(len(a) for a, _ in st)) if "only" in name else int(sum(len(a) for a, _ in st) // 2)
        r["median_err"] = float(np.median(np.concatenate([e for _, e in st])))
        res[name] = r
        print(f"{name:24s} {r['n_stars']:8d}  {r['k_best']:.2f}  [{r['k_lo1']:.2f}, {r['k_hi1']:.2f}]   {r['m2dlnL_at_k1']:6.2f}"
              f"        {r['median_err']:.3f}")
    (project_root() / "results" / "dr4" / "ext" / "ring_error_scale.json").write_text(json.dumps(res, indent=1))
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for name, c, ls in (("test: 300-460 R+T", "C3", "-"), ("test: 300-460 T only", "C3", ":"),
                        ("test: 300-460 R only", "C3", "--"), ("control: 460-582 R+T", "k", "-")):
        ax.plot(KGRID, res[name]["curve"], color=c, ls=ls, label=name)
    ax.axhline(4, color="0.6", lw=0.8); ax.axvline(1, color="0.6", lw=0.8)
    ax.set_ylim(0, 20); ax.set_xlabel("error scale k (1 = quoted errors right)"); ax.set_ylabel("-2 delta lnL")
    ax.set_title("Are DR4 PM errors underestimated in the crowded inner rings?"); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_ring_error_scale.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
