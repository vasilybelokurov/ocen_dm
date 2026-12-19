"""Held-out validation redone at matched sky positions (2026-12-19): rc_boundary.py compared ring means of different stars,
which mixes in the real PA modulation of the rotation field if the two samples cover PA differently. Here, per ring and per
45-deg PA sector: (CF unmatched, corrected) - (AGIS strict) mean tangential PM; sectors combined with equal weight
(average of sector differences, error from the sector errors). Corrections: (a) ring-mean bias from G<18.5 CF-AGIS pairs at
300-460"; (b) the same plus the measured m=2 bias terms (c2T, s2T) evaluated at each star's PA.
Also reports the PA coverage of each sample (fraction per sector) and median G.
Output: results/dr4/cf/rc_boundary_sectors.json. Usage: PYTHONPATH=src:bin/dr4 python bin/dr4/rc_boundary_sectors.py
"""

from __future__ import annotations

import json

import numpy as np

import rc_common as rc
from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.paths import project_root
from rc_boundary import CAL, OUT, tang, wmean_boot
from rc_tangential import GB, gbin


def main() -> int:
    C = rc.load_cf(); L = rc.load_agis("loose"); A = rc.load_agis("dr4")
    ic, il, _, _ = rc.mutual_match(C, L, 0.15)
    D = rc.diff(C, L, ic, il); r = np.hypot(D["x"], D["y"])
    m = (D["g"] < 18.5) & (r >= 300) & (r < 460)
    o = rc.fit_boot(D, ["vT", "vR", "c2T", "s2T"], m, nboot=200, groups=gbin(D["g"]), ngroups=len(GB) - 1)
    b0, c2, s2 = o["theta"][0], o["theta"][2], o["theta"][3]
    m2 = (D["g"] < 18.5) & (r >= 460) & (r < 900)
    o2 = rc.fit_boot(D, ["vT", "vR", "c2T", "s2T"], m2, nboot=200, groups=gbin(D["g"]), ngroups=len(GB) - 1)
    print(f"bias model 300-460: vT {b0:+.4f} c2T {c2:+.4f} s2T {s2:+.4f}; 460-900: vT {o2['theta'][0]:+.4f}"
          f" c2T {o2['theta'][2]:+.4f} s2T {o2['theta'][3]:+.4f}", flush=True)

    model = cf.ErrorModel(np.array(CAL["shape"]["s_nodes"]), CAL["shape"]["beta"], CAL["shape"]["fw"], CAL["shape"]["w"])
    K = CAL["K_HST"]["300-380"][0]
    eC = K * model.scale(C["g"], C["crowd"]) * np.sqrt(0.5 * (C["ea"] ** 2 + C["ed"] ** 2))
    eA = np.sqrt(0.5 * (A["ea"] ** 2 + A["ed"] ** 2))
    tC, pC = tang(C); tA, pA = tang(A)
    rC = np.hypot(C["x"], C["y"]); rA = np.hypot(A["x"], A["y"])
    phC = np.arctan2(C["x"], C["y"]); phA = np.arctan2(A["x"], A["y"])
    selC = (C["g"] < 18.5) & ~C["in_agis"].astype(bool) & (pC < 2.5)
    selA = pA < 2.5
    res = {"bias_300_460": o, "bias_460_900": o2, "rings": []}
    for lo, hi in ((300, 380), (380, 460), (460, 600), (600, 750)):
        bo = o if hi <= 460 else o  # calibration always from 300-460" (held-out beyond 460")
        corr_a = tC - b0
        corr_b = tC - (b0 + c2 * np.cos(2 * phC) + s2 * np.sin(2 * phC))
        row = {"lo": lo, "hi": hi, "sectors": []}
        for k in range(8):
            p0 = -np.pi + k * np.pi / 4
            mc = selC & (rC >= lo) & (rC < hi) & (phC >= p0) & (phC < p0 + np.pi / 4)
            ma = selA & (rA >= lo) & (rA < hi) & (phA >= p0) & (phA < p0 + np.pi / 4)
            if mc.sum() < 30 or ma.sum() < 30:
                continue
            ca = wmean_boot(C["x"][mc], C["y"][mc], corr_a[mc], eC[mc], nboot=150)
            cb = wmean_boot(C["x"][mc], C["y"][mc], corr_b[mc], eC[mc], nboot=150)
            aa = wmean_boot(A["x"][ma], A["y"][ma], tA[ma], eA[ma], nboot=150, seed=1)
            row["sectors"].append({"pa_lo_deg": float(np.degrees(p0)), "nC": ca[2], "nA": aa[2], "cf_a": ca[:2], "cf_b": cb[:2],
                                   "agis": aa[:2], "gC": float(np.median(C["g"][mc])), "gA": float(np.median(A["g"][ma]))})
        S = row["sectors"]
        for key in ("cf_a", "cf_b"):
            d = np.array([s[key][0] - s["agis"][0] for s in S]); e = np.array([np.hypot(s[key][1], s["agis"][1]) for s in S])
            row[f"diff_{key}"] = [float(d.mean()), float(np.sqrt(np.sum(e ** 2)) / len(d))]
        nC = np.array([s["nC"] for s in S], float); nA = np.array([s["nA"] for s in S], float)
        row["pa_frac_cf"] = (nC / nC.sum()).round(3).tolist(); row["pa_frac_agis"] = (nA / nA.sum()).round(3).tolist()
        res["rings"].append(row)
        print(f"{lo}-{hi}: sectors {len(S)}  diff (ring-mean corr) {row['diff_cf_a'][0]:+.4f}+-{row['diff_cf_a'][1]:.4f}"
              f"  diff (+m=2 corr) {row['diff_cf_b'][0]:+.4f}+-{row['diff_cf_b'][1]:.4f}"
              f"  PA frac CF {row['pa_frac_cf']} AGIS {row['pa_frac_agis']}", flush=True)
    (OUT / "rc_boundary_sectors.json").write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
