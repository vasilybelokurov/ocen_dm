"""Rotation (mean tangential PM per ring) and mean radial PM: Gaia DR4 adopted profile vs our EDR3 rings and the VB21
published rotation curve (16-84 band). Mean radial PM should be ~0 (no net expansion); mean_pmt is what the rotation
field (bin/fit_rotation_field.py --gaia) fits. Error per ring: sigma / sqrt((1 - f_field) N) (as likelihood rotation='ours').
Also prints the systemic PM used by each release.
Output: plots/dr4_rotation.png. Usage: PYTHONPATH=src python bin/dr4/plot_dr4_rotation.py
"""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

from ocen_dm.kinematics.outer_gaia import load_edr3_profile
from ocen_dm.kinematics.outer_gaia_dr4 import load_dr4_profile
from ocen_dm.paths import processed_dir, project_root


def err(t, c):
    return np.asarray(t[c], float) / np.sqrt(np.maximum((1 - np.asarray(t["f_field"], float)) * np.asarray(t["n_stars"], float), 1))


def main() -> int:
    t3, t4 = load_edr3_profile(), load_dr4_profile()
    v = Table.read(processed_dir() / "kinematics" / "vasiliev2021_ocen_pm_profiles.ecsv")
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    ax[0].fill_between(v["r"], v["vrot_pm_p16"], v["vrot_pm_p84"], color="0.85", label="VB21 EDR3 published (16-84)")
    for t, lab, mk, col, off in ((t3, "Gaia EDR3 (our rings)", "s", "C1", 0.985), (t4, "Gaia DR4 (adopted)", "o", "C0", 1.015)):
        r = np.asarray(t["r_median"], float) * off
        ax[0].errorbar(r, np.abs(t["mean_pmt"]), err(t, "sigma_pmt"), fmt=mk, color=col, mfc="none" if mk == "s" else col, label=lab)
        ax[1].errorbar(r, t["mean_pmr"], err(t, "sigma_pmr"), fmt=mk, color=col, mfc="none" if mk == "s" else col, label=lab)
    for a, yl in zip(ax, ("|mean mu_T| (rotation) [mas/yr]", "mean mu_R [mas/yr]")):
        a.set_xscale("log"); a.set_xlim(250, 6500); a.set_xlabel("R [arcsec]"); a.set_ylabel(yl)
        a.axvline(2400, color="0.6", ls=":", lw=0.8)
    ax[1].axhline(0, color="k", lw=0.8); ax[0].legend(fontsize=8)
    fig.suptitle("omega Cen mean proper motions per ring: Gaia DR4 vs EDR3")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_rotation.png", dpi=110)
    print(" ring       |  EDR3 mean_pmt     DR4 mean_pmt  (diff/err) | EDR3 mean_pmr   DR4 mean_pmr")
    for i in range(len(t3)):
        e3, e4 = err(t3, "sigma_pmt")[i], err(t4, "sigma_pmt")[i]
        print(f"{t3['r_lower'][i]:5.0f}-{t3['r_upper'][i]:5.0f} | {t3['mean_pmt'][i]:+.3f}+-{e3:.3f}  {t4['mean_pmt'][i]:+.3f}+-{e4:.3f}"
              f"  ({(t4['mean_pmt'][i] - t3['mean_pmt'][i]) / np.hypot(e3, e4):+.1f}) | {t3['mean_pmr'][i]:+.3f}  {t4['mean_pmr'][i]:+.3f}+-{err(t4, 'sigma_pmr')[i]:.3f}")
    for i in range(len(t3), len(t4)):
        print(f"{t4['r_lower'][i]:5.0f}-{t4['r_upper'][i]:5.0f} |                   {t4['mean_pmt'][i]:+.3f}+-{err(t4, 'sigma_pmt')[i]:.3f}"
              f"            |                 {t4['mean_pmr'][i]:+.3f}+-{err(t4, 'sigma_pmr')[i]:.3f}")
    b = json.loads((project_root() / "results" / "dr4" / "bridge_rings.json").read_text())
    print("systemic PM: DR4 adopted", tuple(json.loads((project_root() / "results/dr4/ext/rings_ext.json").read_text())["config"]["mu_sys"]),
          "| bridge B (DR4, EDR3 stars)", b["B"]["mu_sys"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
