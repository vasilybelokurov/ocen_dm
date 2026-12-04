#!/usr/bin/env python3
"""DR4 refit vs EDR3 refit (2026-12-04): Gaia rings, data / best model / pulls, for the four fits:
spherical Jeans (UltraNest ML, results/fits/recover_real_{K1,NFW}_spline_in2[_dr4]) and JAM C6
(results/rotation/jamfit_real_{K1,NFW}_lsq_qhyb600_remstars_bspline6_in2[_dr4]_nw.json).
Spherical ML predictions are recomputed from ml_x.npy with the run's own problem (report.problem_for). Pulls use the
profile errors as stored in each run's data (err_hi).
--cenv: compare the DR4 fits with the production count tracer (_dr4) against the same fits with the outer-envelope
tracer (OCEN_TRACER=cenv; spherical *_spline_in2_dr4_cenv, JAM *_in2_dr4_nw_cenv); output plots/dr4_refit_gaia_cenv.png.
Output: plots/dr4_refit_gaia.png; per-ring pulls printed.
Usage: PYTHONPATH=src python bin/dr4/plot_refit_gaia.py [--cenv]
"""
from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ocen_dm.kinematics.likelihood import load_profile
from ocen_dm.kinematics.report import load_run_metadata, problem_for
from ocen_dm.paths import project_root

R = project_root()


def spherical(fam, tag):
    d = R / "results" / "fits" / f"recover_real_{fam}_spline_in2{tag}"
    P = problem_for(load_run_metadata(d))
    pred = P.predict(np.load(d / "ml_x.npy"))
    data = {p.name: p for p in P.data.profiles}
    return data, pred


def jam(fam, tag):
    base, _, extra = tag.partition("_cenv")                                  # cenv label sits after _nw
    j = json.loads((R / "results" / "rotation" / f"jamfit_real_{fam}_lsq_qhyb600_remstars_bspline6_in2{base}_nw{'_cenv' if _ else ''}.json").read_text())
    return j["data_values"], j["pred"]


def main() -> int:
    cenv = "--cenv" in sys.argv
    runs = ((("_dr4", "dr4", "C3", 0.985, "DR4, count tracer"), ("_dr4_cenv", "dr4", "C2", 1.015, "DR4, tracer + envelope"))
            if cenv else (("", "edr3", "C0", 0.985, "EDR3"), ("_dr4", "dr4", "C3", 1.015, "DR4")))
    fig, ax = plt.subplots(4, 4, figsize=(17, 12), gridspec_kw={"height_ratios": [3, 1.3, 3, 1.3]}, sharex=True)
    for col, (eng, fam) in enumerate((("spherical", "K1"), ("spherical", "NFW"), ("JAM", "K1"), ("JAM", "NFW"))):
        for row, comp in enumerate(("radial", "tangential")):
            a, b = ax[2 * row, col], ax[2 * row + 1, col]
            for k, (tag, rel, c, off, lab) in enumerate(runs):
                key = f"gaia_{rel}_ours_{comp}"
                if eng == "spherical":
                    data, pred = spherical(fam, tag)
                    p = data[key]; v = np.asarray(p.value); e = np.asarray(p.err_hi)
                else:
                    dv, pred = jam(fam, tag)
                    p = load_profile(key); v = np.asarray(dv[key]); e = np.asarray(p.err_hi)
                m = np.asarray(pred[key]); r = np.asarray(p.r)
                pull = (v - m) / e
                mk = "o" if k == 0 else "^"
                a.errorbar(r * off, v, e, fmt=mk, color=c, ms=4, label=f"{lab} data")
                a.plot(r, m, "-", color=c, lw=1, label=f"{lab} best model (chi2 {np.sum(pull**2):.1f}/9)")
                b.plot(r * off, pull, mk, color=c, ms=4)
                print(f"{eng:9s} {fam:3s} {comp:10s} {lab:22s} pulls {np.round(pull, 1)}  chi2 {np.sum(pull**2):.1f}")
            a.set_title(f"{eng} {fam}: Gaia {comp}", fontsize=10); a.legend(fontsize=7)
            b.axhline(0, color="0.5", lw=0.8); b.axhspan(-2, 2, color="0.9")
            b.set_ylabel("(data-model)/err", fontsize=8)
            if col == 0:
                a.set_ylabel("dispersion [mas/yr]")
    for a in ax.flat:
        a.set_xscale("log")
    for a in ax[-1]:
        a.set_xlabel("R [arcsec]")
    fig.suptitle(("DR4 refits: production count tracer vs tracer with outer envelope" if cenv else
                  "DR4 vs EDR3 refits (same models and settings)") + ": Gaia rings, data, best model and pulls", fontsize=12)
    fig.tight_layout(); fig.savefig(R / "plots" / ("dr4_refit_gaia_cenv.png" if cenv else "dr4_refit_gaia.png"), dpi=105)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
