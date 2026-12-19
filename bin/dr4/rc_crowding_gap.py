"""Does the corrected-CF vs AGIS rotation gap (rc_boundary_sectors) depend on crowding? (2026-12-19)
Per crowding class of the unmatched CF science stars (crowd < 0.01, 0.01-0.2, > 0.2; calibrators all have crowd ~ 0):
sector-matched (8 x 45 deg) mean of (CF corrected by the 300-460" G<18.5 bias -0.0402) - (AGIS strict members).
Output: results/dr4/cf/rc_crowding_gap.json. Usage: PYTHONPATH=src:bin/dr4 python bin/dr4/rc_crowding_gap.py
"""
import json

import numpy as np

import rc_common as rc
from ocen_dm.kinematics import cf_dr4 as cf
from rc_boundary import CAL, tang, wmean_boot

B0 = -0.0402


def main() -> int:
    C = rc.load_cf(); A = rc.load_agis("dr4")
    model = cf.ErrorModel(np.array(CAL["shape"]["s_nodes"]), CAL["shape"]["beta"], CAL["shape"]["fw"], CAL["shape"]["w"])
    eC = CAL["K_HST"]["300-380"][0] * model.scale(C["g"], C["crowd"]) * np.sqrt(0.5 * (C["ea"] ** 2 + C["ed"] ** 2))
    eA = np.sqrt(0.5 * (A["ea"] ** 2 + A["ed"] ** 2))
    tC, pC = tang(C); tA, pA = tang(A)
    rC = np.hypot(C["x"], C["y"]); rA = np.hypot(A["x"], A["y"])
    phC = np.arctan2(C["x"], C["y"]); phA = np.arctan2(A["x"], A["y"])
    base = (C["g"] < 18.5) & ~C["in_agis"].astype(bool) & (pC < 2.5)
    out = {}
    for lab, cm in (("crowd<0.01", C["crowd"] < 0.01), ("crowd 0.01-0.2", (C["crowd"] >= 0.01) & (C["crowd"] < 0.2)),
                    ("crowd>0.2", C["crowd"] >= 0.2)):
        for lo, hi in ((300, 460), (460, 600), (600, 750)):
            d, e = [], []
            for k in range(8):
                p0 = -np.pi + k * np.pi / 4
                mc = base & cm & (rC >= lo) & (rC < hi) & (phC >= p0) & (phC < p0 + np.pi / 4)
                ma = (pA < 2.5) & (rA >= lo) & (rA < hi) & (phA >= p0) & (phA < p0 + np.pi / 4)
                if mc.sum() < 20:
                    continue
                c = wmean_boot(C["x"][mc], C["y"][mc], tC[mc] - B0, eC[mc], nboot=100)
                a = wmean_boot(A["x"][ma], A["y"][ma], tA[ma], eA[ma], nboot=100, seed=1)
                d.append(c[0] - a[0]); e.append(np.hypot(c[1], a[1]))
            dm, de = float(np.mean(d)), float(np.sqrt(np.sum(np.array(e) ** 2)) / len(d))
            out[f"{lab} {lo}-{hi}"] = [dm, de, int((base & cm & (rC >= lo) & (rC < hi)).sum())]
            print(f"{lab:15s} {lo}-{hi}: diff {dm:+.4f}+-{de:.4f}", flush=True)
    (rc.project_root() / "results" / "dr4" / "cf" / "rc_crowding_gap.json").write_text(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
