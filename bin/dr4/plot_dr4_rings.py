"""DR4 ring dispersions vs EDR3 production -> plots/dr4_rings.png.

Row 1: sigma_R, sigma_T for P (EDR3 production), B1 (bridge stars, DR4 astrometry + DR4 cut),
D (all DR4 stars, adopted cut), DL (loose cut). Row 2: D split by G (<18, 18-19.5, 19.5-21).
Row 3: (X - P)/sqrt(err_X^2 + err_P^2) for D and DL (errors treated as independent: an
approximation, the samples share stars). Usage: PYTHONPATH=src python bin/dr4/plot_dr4_rings.py
"""
import json
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from ocen_dm.paths import project_root

R = json.loads((project_root() / "results/dr4/dr4_rings.json").read_text())
G = json.loads((project_root() / "results/dr4/rings_D_gsplit.json").read_text())
r = np.array(R["P"]["r_median"])
fig, ax = plt.subplots(3, 2, figsize=(10.5, 9), sharex=True, gridspec_kw=dict(height_ratios=[2, 2, 1]))
sty = {"P": ("0.3", "o", 0.98, "P: EDR3 production"), "B1": ("#1f77b4", "s", 0.99, "B1: bridge stars, DR4 astrom.+cut"),
       "D": ("#d62728", "D", 1.0, "D: all DR4, adopted cut"), "DL": ("#ff7f0e", "v", 1.01, "DL: all DR4, loose cut")}
gsty = {"Glt18": ("#2ca02c", "G<18"), "G18-19.5": ("#9467bd", "18<G<19.5"), "G19.5-21": ("#8c564b", "19.5<G<21")}
for j, c in enumerate(("pmr", "pmt")):
    for k, (col, m, dx, lab) in sty.items():
        ax[0, j].errorbar(np.array(R[k]["r_median"]) * dx, R[k][f"sigma_{c}"], R[k][f"sigma_{c}_err"], fmt=m, c=col,
                          ms=4, capsize=2, label=lab, mfc="none" if k == "P" else col)
    ax[1, j].errorbar(r, R["P"][f"sigma_{c}"], R["P"][f"sigma_{c}_err"], fmt="o", c="0.3", mfc="none", ms=4, capsize=2, label="P: EDR3 production")
    for i, (k, (col, lab)) in enumerate(gsty.items()):
        ax[1, j].errorbar(np.array(G[k]["r_median"]) * (1 + 0.012 * (i + 1)), G[k][f"sigma_{c}"], G[k][f"sigma_{c}_err"],
                          fmt="D", c=col, ms=4, capsize=2, label="D, " + lab)
    for k in ("D", "DL"):
        d = (np.array(R[k][f"sigma_{c}"]) - np.array(R["P"][f"sigma_{c}"])) / np.hypot(R[k][f"sigma_{c}_err"], R["P"][f"sigma_{c}_err"])
        ax[2, j].plot(np.array(R[k]["r_median"]) * sty[k][2], d, sty[k][1], c=sty[k][0])
    ax[2, j].axhline(0, c="k", lw=0.8); ax[2, j].axhspan(-1, 1, color="0.9", zorder=0); ax[2, j].set_ylim(-3, 3)
    ax[0, j].set_title(r"$\sigma_R$" if c == "pmr" else r"$\sigma_T$")
    for a in ax[:2, j]:
        a.set_ylabel("dispersion [mas/yr]"); a.set_xscale("log")
    ax[2, j].set_ylabel(r"$(X-P)/\sigma$"); ax[2, j].set_xlabel("R [arcsec]"); ax[2, j].set_xlim(280, 2600)
ax[0, 0].legend(fontsize=7.5, frameon=False); ax[1, 0].legend(fontsize=7.5, frameon=False)
fig.suptitle("Gaia DR4 outer PM dispersions (per-ring mixture, raw errors) vs EDR3 production", fontsize=10)
fig.tight_layout()
out = project_root() / "plots/dr4_rings.png"; fig.savefig(out, dpi=140); print(out)
