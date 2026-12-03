"""Plot P0 (bin/dr4/p0_far_template.py): ring dispersions with the production vs far-field templates, and shifts.
Usage: PYTHONPATH=src python bin/dr4/plot_p0.py  -> plots/dr4_ext_p0.png"""
import json
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from ocen_dm.paths import project_root

r = json.loads((project_root() / "results" / "dr4" / "ext" / "p0.json").read_text())
fig, ax = plt.subplots(2, 2, figsize=(11, 7), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
sty = {"E_prod": ("k", "o", "EDR3, 1.0-1.6 deg tmpl"), "E_far": ("0.5", "s", "EDR3, DR3 3-4.5 deg tmpl"),
       "D_prod": ("C0", "o", "DR4, 1.0-1.6 deg tmpl"), "D_far": ("C1", "s", "DR4, 3-4.5 deg tmpl"),
       "D_far_m": ("C3", "^", "DR4, 3-4.5 deg tail-masked"), "D_2to3": ("C2", "v", "DR4, 2-3 deg tmpl")}
for j, c in enumerate(("sigma_pmr", "sigma_pmt")):
    for i, (k, (col, m, lab)) in enumerate(sty.items()):
        x = np.array(r[k]["r_median"]) * (1 + 0.012 * (i - 2.5))
        ax[0, j].errorbar(x, r[k][c], r[k][c + "_err"], fmt=m, color=col, ms=4, capsize=2, label=lab)
        base = "E_prod" if k.startswith("E") else "D_prod"
        if k not in ("E_prod", "D_prod"):
            ax[1, j].plot(x, (np.array(r[k][c]) - np.array(r[base][c])) / np.array(r[base][c + "_err"]), m + "-", color=col)
    ax[0, j].set_xscale("log"); ax[0, j].set_ylabel(c.replace("sigma_pm", r"$\sigma_") + "$ [mas/yr]")
    ax[1, j].axhline(0, color="k", lw=0.5); ax[1, j].axhspan(-0.3, 0.3, color="0.9")
    ax[1, j].set_ylabel(r"(far $-$ prod) / $\sigma_{\rm stat}$"); ax[1, j].set_xlabel("R [arcsec]")
    ax[1, j].set_ylim(-0.5, 0.5); ax[1, j].set_xlim(250, 3000)
ax[0, 0].legend(fontsize=7)
fig.suptitle("P0: outer PM dispersions with the production (1.0-1.6 deg) vs far-field templates; same stars, same estimator")
fig.tight_layout(); out = project_root() / "plots" / "dr4_ext_p0.png"; fig.savefig(out, dpi=120); print(out)
