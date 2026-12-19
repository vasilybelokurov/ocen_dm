"""CF bias inside 300" anchored on standard DR4 (user request 2026-12-19): CF - AGIS d_T per ring with the LOOSE AGIS
cut (dr4_rings.quality 'loose': RUWE < 1.2, multi-peak <= 10) and, for reference, the strict Q_DR4 cut and DR3.
Same estimator as rc_tangential (per-G offsets, 60" block bootstrap). Also loose vs strict at 300-900" to check that
loosening the cut does not change the outer d_T.
Output: results/dr4/cf/rc_inner_loose.json. Usage: PYTHONPATH=src:bin/dr4 python bin/dr4/rc_inner_loose.py
"""

from __future__ import annotations

import json

import numpy as np

import rc_common as rc
from ocen_dm.paths import project_root
from rc_tangential import GB, TERMS, gbin

RINGS = [(0, 150), (150, 300), (0, 300), (300, 460), (460, 900)]


def main() -> int:
    C = rc.load_cf()
    refs = {"AGIS_loose": rc.load_agis("loose"), "AGIS_strict": rc.load_agis("dr4"), "DR3": rc.load_dr3()}
    res = {}
    for name, R in refs.items():
        ic, ir, _, _ = rc.mutual_match(C, R, 0.15)
        D = rc.diff(C, R, ic, ir); r = np.hypot(D["x"], D["y"])
        res[name] = []
        for lo, hi in RINGS:
            m = (r >= lo) & (r < hi)
            if m.sum() < 30:
                continue
            o = rc.fit_boot(D, TERMS, m, nboot=300, groups=gbin(D["g"]), ngroups=len(GB) - 1)
            res[name].append({"lo": lo, "hi": hi, "n": o["n"], "vT": o["theta"][0], "vT_err": o["err"][0],
                              "vR": o["theta"][1], "vR_err": o["err"][1], "G_median": float(np.median(D["g"][m]))})
            print(f"CF-{name:11s} {lo:3d}-{hi:3d} N {o['n']:6d}  d_T {o['theta'][0]:+.4f}+-{o['err'][0]:.4f}"
                  f"  d_R {o['theta'][1]:+.4f}+-{o['err'][1]:.4f}  G_med {np.median(D['g'][m]):.1f}", flush=True)
    (project_root() / "results" / "dr4" / "cf" / "rc_inner_loose.json").write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
