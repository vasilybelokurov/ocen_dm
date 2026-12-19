"""Companion to test A2 (docs/PLAN_2026-12-19_cf_rootcause_v3.md): the cluster's own rotation in each CF region, from
the standard-DR4 (AGIS) PMs of the CF-AGIS pairs, so that the CF - AGIS d_T can be compared with the rotation
amplitude. Members: AGIS PM within 2 mas/yr of the median PM of the pairs. mean_T per ring = error-weighted mean of
the tangential PM after subtracting the median PM (no perspective correction: sub-0.01 mas/yr at r < 900").
Output: results/dr4/cf/rc_regions_rot.json. Usage: PYTHONPATH=src:bin/dr4 python bin/dr4/rc_regions_rot.py
"""

from __future__ import annotations

import json

import numpy as np
from astropy.table import Table

from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.paths import project_root
from rc_tangential import REGION_C

OUT = project_root() / "results" / "dr4" / "cf"


def main() -> int:
    t = Table.read(project_root() / "data" / "raw" / "gaia_dr4" / "cfreg_pairs.fits")
    res = {}
    for name, (ra0, dec0) in REGION_C.items():
        s = t[np.asarray(t["cluster"]).astype(str) == name]
        if len(s) == 0:
            continue
        x, y = cf.tangent_xy(np.asarray(s["ag_ra"], float), np.asarray(s["ag_dec"], float), ra0, dec0)
        _, first = np.unique(np.asarray(s["ag_id"]), return_index=True)
        x, y, s = x[first], y[first], s[first]
        a, d = np.asarray(s["ag_pmra"], float), np.asarray(s["ag_pmdec"], float)
        e = np.sqrt(0.5 * (np.asarray(s["ag_ea"], float) ** 2 + np.asarray(s["ag_ed"], float) ** 2))
        a0, d0 = np.median(a), np.median(d)
        mem = np.hypot(a - a0, d - d0) < 2.0
        a0, d0 = np.median(a[mem]), np.median(d[mem])
        phi = np.arctan2(x, y); r = np.hypot(x, y)
        vT = -(a - a0) * np.cos(phi) + (d - d0) * np.sin(phi)
        rows = []
        for lo, hi in ((0, 150), (150, 300), (300, 460), (460, 600), (600, 750), (750, 900)):
            m = mem & (r >= lo) & (r < hi)
            if m.sum() < 30:
                continue
            sig2 = np.var(vT[m]) - np.median(e[m]) ** 2
            w = 1 / (max(sig2, 0.01) + e[m] ** 2)
            mt = np.sum(w * vT[m]) / np.sum(w); me = 1 / np.sqrt(np.sum(w))
            rows.append({"lo": lo, "hi": hi, "n": int(m.sum()), "mean_T": float(mt), "err": float(me)})
        res[name] = {"mu_med": [float(a0), float(d0)], "rings": rows}
        print(name, [(r_["lo"], round(r_["mean_T"], 3), round(r_["err"], 3), r_["n"]) for r_ in rows])
    (OUT / "rc_regions_rot.json").write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
