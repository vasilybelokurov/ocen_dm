"""Combined omega Cen PM-dispersion profile: Gaia DR3 (= EDR3 astrometry; our pipeline on the VB21 member catalogue,
data/processed/kinematics/ocen_pm_dispersion_edr3_ours.ecsv, 300-2400") and Gaia DR4 (adopted profile,
results/dr4/profile_dr4.ecsv, 300-5500"). Shown side by side, NOT averaged: largely the same stars, and DR4's 66 months
contain DR3's 34 months of raw observations.
Panels: sigma_R, sigma_T, 1D sigma = sqrt((sR^2 + sT^2)/2) with the VB21 published 1D profile (median, 16-84 band),
and sigma_T/sigma_R. Bottom row: (DR4 - DR3)/sqrt(e3^2 + e4^2), indicative only (correlated samples).
Output: plots/ocen_profile_dr3_dr4.png and a printed table.
Usage: PYTHONPATH=src python bin/dr4/plot_dr3_dr4_profile.py
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

from ocen_dm.paths import processed_dir, project_root


def derived(t):
    r, er = np.asarray(t["sigma_pmr"], float), np.asarray(t["sigma_pmr_err"], float)
    s, es = np.asarray(t["sigma_pmt"], float), np.asarray(t["sigma_pmt_err"], float)
    s1 = np.sqrt((r ** 2 + s ** 2) / 2); e1 = np.sqrt((r * er) ** 2 + (s * es) ** 2) / (2 * s1)
    q = s / r; eq = q * np.hypot(er / r, es / s)
    return {"sigma_pmr": (r, er), "sigma_pmt": (s, es), "sigma_1d": (s1, e1), "ratio": (q, eq)}


def main() -> int:
    root = project_root()
    d3 = Table.read(processed_dir() / "kinematics" / "ocen_pm_dispersion_edr3_ours.ecsv")
    d4 = Table.read(root / "results" / "dr4" / "profile_dr4.ecsv")
    v = Table.read(processed_dir() / "kinematics" / "vasiliev2021_ocen_pm_profiles.ecsv")
    rv = np.asarray(v["r"], float)                   # stored in arcsec (as used by published_profile)
    D3, D4 = derived(d3), derived(d4)
    r3, r4 = np.asarray(d3["r_median"], float), np.asarray(d4["r_median"], float)
    titles = {"sigma_pmr": "sigma_R (radial)", "sigma_pmt": "sigma_T (tangential)",
              "sigma_1d": "1D sigma = sqrt((sR^2+sT^2)/2)", "ratio": "sigma_T / sigma_R"}
    fig, ax = plt.subplots(2, 4, figsize=(18, 7), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    n = len(d3)
    match = np.isclose(np.asarray(d3["r_lower"]), np.asarray(d4["r_lower"][:n]))
    assert match.all(), "DR3 and DR4 ring edges differ"
    print("ring        | quantity  |  DR3            DR4            (DR4-DR3)/err")
    for j, k in enumerate(titles):
        a = ax[0, j]
        if k == "sigma_1d":
            a.fill_between(rv, v["sigma_pm_p16"], v["sigma_pm_p84"], color="0.85", label="VB21 EDR3 published (16-84)")
            a.plot(rv, v["sigma_pm"], "k:", lw=1)
        a.errorbar(r3 * 0.985, *D3[k], fmt="s", ms=5, mfc="none", color="C1", label="Gaia DR3 (our pipeline)")
        a.errorbar(r4 * 1.015, *D4[k], fmt="o", ms=4, color="C0", label="Gaia DR4 (adopted)")
        a.axvline(0.95 * 3600, color="0.6", ls="--", lw=0.8)
        a.set_xscale("log"); a.set_xlim(250, 6500); a.set_title(titles[k])
        if k == "ratio": a.axhline(1, color="k", lw=0.8)
        else: a.set_yscale("log"); a.set_ylabel("mas/yr")
        z = (D4[k][0][:n] - D3[k][0]) / np.hypot(D4[k][1][:n], D3[k][1])
        ax[1, j].axhline(0, color="k", lw=0.8); ax[1, j].axhspan(-2, 2, color="0.92")
        ax[1, j].plot(r4[:n], z, "o", color="C0"); ax[1, j].set_xlabel("R [arcsec]")
        ax[1, j].set_ylabel("(DR4-DR3)/err")
        for i in range(n):
            print(f"{d3['r_lower'][i]:5.0f}-{d3['r_upper'][i]:5.0f} | {k:9s} | {D3[k][0][i]:.3f}+-{D3[k][1][i]:.3f}  "
                  f"{D4[k][0][i]:.3f}+-{D4[k][1][i]:.3f}  {z[i]:+.1f}")
    ax[0, 2].legend(fontsize=8)
    ax[0, 0].text(0.97 * 3600 * 0.95, ax[0, 0].get_ylim()[0] * 1.05, "0.95 deg", fontsize=7, color="0.4", ha="right")
    fig.suptitle("omega Cen proper-motion dispersion: Gaia DR3 and DR4 (overlapping star samples; not independent)")
    fig.tight_layout(); fig.savefig(root / "plots" / "ocen_profile_dr3_dr4.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
