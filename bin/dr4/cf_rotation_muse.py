"""CF plane-of-sky rotation vs MUSE line-of-sight rotation (oMEGACat VI, data/processed/kinematics/
omegacat_vi_los_rotation.ecsv). Ratio = PM rotation in km/s (D = OCEN_DISTANCE_KPC) / LOS amplitude per ring; for one
rotating field at fixed inclination the ratio is flat in radius (~cot i). Amplitude needs i (our i ~44 deg came from
LOS vs Table 10), so the test is the SHAPE: a ratio rising with radius flags a PM bias. Same for oMEGACat II Table 10.
Needs results/dr4/cf/rotation.json (bin/dr4/cf_rotation.py). Prints the table.
Usage: PYTHONPATH=src python bin/dr4/cf_rotation_muse.py
"""
import json

import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DISTANCE_KPC as D
from ocen_dm.paths import processed_dir, project_root

K = 4.74047 * D
m = Table.read(processed_dir() / "kinematics" / "omegacat_vi_los_rotation.ecsv")
rm = np.asarray(m["r_median"], float); v = np.asarray(m["v_rot"], float)
e = 0.5 * (np.asarray(m["v_rot_err_lo"], float) + np.asarray(m["v_rot_err_hi"], float))
d = json.loads((project_root() / "results" / "dr4" / "cf" / "rotation.json").read_text())
cfr = {(o["lo"], o["hi"]): o for o in d["rings"]}
print(" ring   MUSE v_rot   CF/MUSE      T10/MUSE")
for x in d["cf_minus_hst"]:
    lo, hi = x["lo"], x["hi"]; t, te = x["t10"]
    k = (rm >= lo) & (rm < hi)
    if not k.any():
        continue
    w = 1 / e[k] ** 2; mv = np.sum(w * v[k]) / w.sum(); me = 1 / np.sqrt(w.sum())
    o = cfr[(float(lo), float(hi))]
    cfe = o["mean_t_err"] if np.isfinite(o["mean_t_err"]) else abs(x["dT"][1])
    r1 = -o["mean_t"] * K / mv; r2 = t * K / mv
    print(f"{lo:3.0f}-{hi:3.0f} {mv:5.2f}+-{me:.2f}  {r1:.2f}+-{r1 * np.hypot(cfe / o['mean_t'], me / mv):.2f}"
          f"   {r2:.2f}+-{r2 * np.hypot(te / t, me / mv):.2f}")
