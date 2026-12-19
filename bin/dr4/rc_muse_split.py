"""MUSE subsample check of the CF offset / inclination tension (2026-12-19; Codex review item 4).
No pointing/epoch column in oMEGACat VI, so: (a) side of the kinematic major axis (y' > 0 vs < 0, PA 104.4; each half holds
approaching and receding stars), (b) LOS error below / above the median. Each subset: full ML rotation-field fit
(--gaia dr4 --inner cf, cylindrical, free d_cf), Powell from the previous ML.
Usage: PYTHONPATH=src python bin/dr4/rc_muse_split.py <north|south|precise|noisy>
"""
import os
import sys

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import fit_rotation_field as F  # noqa: E402

which = sys.argv[1]
d = F.load_data("dr4", "cf")
a = np.radians(104.4)
yp = -d["x"]*np.cos(a)+d["y"]*np.sin(a)
e = np.sqrt(d["var"])
m = {"north": yp > 0, "south": yp <= 0, "precise": e < np.median(e), "noisy": e >= np.median(e)}[which]
for k in ("x", "y", "v", "var", "R"):
    d[k] = d[k][m]
pb = F.Problem(d, F.Field("cylindrical"), 1)
best = None
for s in ([4.5, 6.4, 11.6, 8.5, 3.6, 0., 40, 104.4, 232.8, -0.95], [1.7, 7.3, 10.3, 8.8, 3.6, 0., 43.6, 104.1, 232.8, 0.]):
    r = minimize(lambda p: -pb.lnpost(p), np.array(s, float), method="Powell", options=dict(maxiter=20000, xtol=1e-4, ftol=1e-6))
    if best is None or r.fun < best.fun:
        best = r
x = best.x
print(f"{which:8s} N {m.sum():6d}: incl {x[6]:.2f} pa {x[7]:.2f} vsys {x[8]:.2f} d_cf {x[9]:+.3f} v90 {x[1]:.2f} v200 {x[2]:.2f}")
