#!/usr/bin/env python3
"""The kinematic data of the dynamical fits, with both Gaia releases: HST PM (oMEGACat, ours), MUSE LOS, Gaia EDR3
(ours, 9 rings) and Gaia DR4 (ours; the 9 rings to 2400" used by default, the 4 outer rings open symbols).

Read through the likelihood loaders (likelihood.load_profile), i.e. exactly the values a fit sees, before the rotation
(streaming) term is added on the model side. PMs converted to km/s at D = OCEN_DISTANCE_KPC (4.74047 * D * mas/yr).
Output: plots/fit_data_dr3_dr4.png
Usage: PYTHONPATH=src python bin/dr4/plot_fit_data_dr3_dr4.py
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ocen_dm.cluster import OCEN_DISTANCE_KPC as D
from ocen_dm.kinematics.likelihood import _dr4_ours_component, load_profile
from ocen_dm.paths import project_root

K = 4.74047 * D                                       # km/s per mas/yr
PC_PER_ARCSEC = D * 1e3 / 206264.806


def draw(ax, p, scale, **kw):
    ax.errorbar(p.r, p.value * scale, yerr=[p.err_lo * scale, p.err_hi * scale], ms=4, capsize=0, lw=0.8, **kw)


def main() -> int:
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), sharey=True)
    for j, (kind, title) in enumerate((("radial", "PM radial"), ("tangential", "PM tangential"))):
        draw(ax[j], load_profile(f"hst_pm_{kind}_ours"), K, fmt="o", color="0.35", label="HST (oMEGACat, ours)")
        draw(ax[j], load_profile(f"gaia_edr3_ours_{kind}"), K, fmt="s", color="C0", label="Gaia DR3 (EDR3), 9 rings")
        comp = "pmr" if kind == "radial" else "pmt"
        dr4_all = _dr4_ours_component(comp, r_max_arcsec=None)
        fit = dr4_all.r_upper <= 2400.0 + 1e-6
        p_in = _dr4_ours_component(comp)               # default: the 9 rings to 2400"
        draw(ax[j], p_in, K * 1.0, fmt="^", color="C3", label="Gaia DR4, 9 rings (fit default)")
        ax[j].errorbar(dr4_all.r[~fit], dr4_all.value[~fit] * K,
                       yerr=[dr4_all.err_lo[~fit] * K, dr4_all.err_hi[~fit] * K], fmt="^", mfc="none", color="C3",
                       ms=4, lw=0.8, label="Gaia DR4, rings beyond 2400\" (optional)")
        ax[j].set_title(title)
    draw(ax[2], load_profile("muse_los_dispersion"), 1.0, fmt="D", color="C2", label="MUSE LOS")
    ax[2].set_title("line of sight")
    for a in ax:
        a.set_xscale("log"); a.set_xlim(2, 7000); a.set_xlabel("R [arcsec]")
        a.axvline(2400, color="0.7", ls=":", lw=0.8)
        top = a.secondary_xaxis("top", functions=(lambda x: x * PC_PER_ARCSEC, lambda x: x / PC_PER_ARCSEC))
        top.set_xlabel("R [pc]")
        a.legend(fontsize=7.5, loc="lower left")
    ax[0].set_ylabel(f"dispersion [km/s]  (PM x {K:.2f}, D = {D} kpc)")
    fig.suptitle("Kinematic data of the dynamical fits: Gaia DR3 and DR4 side by side (DR4 replaces DR3 in a DR4 fit)",
                 fontsize=11)
    fig.tight_layout()
    out = project_root() / "plots" / "fit_data_dr3_dr4.png"
    fig.savefig(out, dpi=120)
    print("saved", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
