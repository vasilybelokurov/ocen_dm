"""Plot the EDR3 -> DR4 bridge (results/dr4/bridge_rings.json) -> plots/dr4_bridge_rings.png.

Top: sigma_R and sigma_T per ring for production (P), matched subset with EDR3 astrometry (A),
DR4 astrometry on the same stars (B), plus DR4 field template (C). Bottom: (B-A) and (C-A) in
units of A's statistical error. Usage: PYTHONPATH=src python bin/dr4/plot_bridge_rings.py
"""
import json
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from ocen_dm.paths import project_root

R = json.loads((project_root() / "results/dr4/bridge_rings.json").read_text())
r = np.array(R["P"]["r_median"])
fig, ax = plt.subplots(2, 2, figsize=(10, 6.5), sharex=True, gridspec_kw=dict(height_ratios=[2.2, 1]))
sty = {"P": dict(c="0.3", m="o", dx=0.985, l="P: production (EDR3, VB21 stars)"),
       "A": dict(c="#1f77b4", m="s", dx=0.995, l="A: matched stars, EDR3 astrometry"),
       "B": dict(c="#d62728", m="D", dx=1.005, l="B: same stars, DR4 AGIS astrometry"),
       "C": dict(c="#2ca02c", m="^", dx=1.015, l="C: B + DR4 field template")}
for j, comp in enumerate(("pmr", "pmt")):
    for k, s in sty.items():
        ax[0, j].errorbar(r * s["dx"], R[k][f"sigma_{comp}"], R[k][f"sigma_{comp}_err"], fmt=s["m"], c=s["c"],
                          ms=4, capsize=2, label=s["l"], mfc="none" if k == "P" else s["c"])
    a, ea = np.array(R["A"][f"sigma_{comp}"]), np.array(R["A"][f"sigma_{comp}_err"])
    for k in ("B", "C"):
        ax[1, j].plot(r * sty[k]["dx"], (np.array(R[k][f"sigma_{comp}"]) - a) / ea, sty[k]["m"], c=sty[k]["c"])
    ax[1, j].axhline(0, c="k", lw=0.8); ax[1, j].axhspan(-1, 1, color="0.9", zorder=0)
    ax[0, j].set_title(r"$\sigma_R$" if comp == "pmr" else r"$\sigma_T$")
    ax[0, j].set_ylabel("dispersion [mas/yr]"); ax[1, j].set_ylabel(r"$(X-A)/\sigma_{\rm stat,A}$")
    ax[1, j].set_xlabel("R [arcsec]"); ax[0, j].set_xscale("log"); ax[1, j].set_ylim(-1.5, 1.5); ax[1, j].set_xlim(280, 2600)
ax[0, 0].legend(fontsize=7.5, frameon=False)
fig.suptitle("Gaia EDR3 -> DR4 bridge on identical stars (19,104 selected, 9 rings)", fontsize=10)
fig.tight_layout()
out = project_root() / "plots/dr4_bridge_rings.png"
fig.savefig(out, dpi=140); print(out)
