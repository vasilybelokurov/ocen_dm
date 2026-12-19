"""Plot the CF-offset profile of the rotation-field fit (rc_rotfield_lsq.py profile): delta chi^2 and inclination vs d_cf.
Output: plots/rotfield_dcf_profile.png. Usage: PYTHONPATH=src python bin/dr4/plot_rotfield_profile.py"""
import glob
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ocen_dm.paths import project_root

R = project_root()
rows = sum((json.loads(open(f).read()) for f in sorted(glob.glob(str(R/"results/rotation/rotfield_lsq_profile_*.json")))), [])
d = np.array([r["d_fix"] for r in rows]); c = np.array([r["cost"] for r in rows]); inc = np.array([r["params"][6] for r in rows])
o = np.argsort(d); d, c, inc = d[o], c[o], inc[o]
dchi = 2*(c-c.min())
fig, ax = plt.subplots(2, 1, figsize=(6, 6.5), sharex=True)
ax[0].plot(d, dchi, "k.-"); ax[0].axhline(1, color="0.5", ls=":"); ax[0].axhline(4, color="0.5", ls=":")
ax[0].axvline(0, color="k", lw=0.8, ls="--"); ax[0].axvline(0.95, color="firebrick", lw=1, ls="--")
ax[0].text(0.97, 22, "DR4 calibration", color="firebrick", fontsize=8)
ax[0].text(0.02, 22, "raw CF", fontsize=8)
ax[0].set_ylabel(r"$\Delta\chi^2$ (profile)"); ax[0].set_ylim(-0.5, 40)
ax[1].plot(d, inc, "k.-"); ax[1].axhline(43.6, color="darkgreen", ls="--", lw=1)
ax[1].text(-2.45, 43.9, "Table 10 baseline 43.6", color="darkgreen", fontsize=8)
ax[1].set_ylabel("inclination [deg]"); ax[1].set_xlabel(r"CF offset $d_{\rm cf}$ [km/s]  (CF |rot| = model + $d_{\rm cf}$)")
fig.suptitle("Rotation-field fit, CF 0-300\" uncorrected + DR4 >300\" + MUSE", fontsize=10)
fig.tight_layout(); fig.savefig(R/"plots/rotfield_dcf_profile.png", dpi=130)
