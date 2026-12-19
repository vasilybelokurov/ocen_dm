"""Is omega Cen's rotation the same for bright and faint stars? (user request 2026-12-19, follow-up to rc_inner_loose)
MUSE LOS rotation amplitude per F625W bin (hq_los stars; MUSE hq reaches F625W 18.5 only), and the CF - HST tangential
mean per the same F625W bins on CF-matched stars. If rotation is the same at all magnitudes, the CF - HST magnitude trend
is the CF bias trend, which, anchored on the bright stars calibrated by standard DR4 (-0.037 mas/yr, rc_inner_loose),
gives the bias for faint stars inside 300".
LOS model per (ring, bin): v = v0 + A sin(phi - phi0), phi = PA (north through east), phi0 fitted on all stars of the
ring then fixed; weighted LSQ with weights 1/(sig^2 + err^2), sig the ring dispersion. Errors: star bootstrap (200).
Output: results/dr4/cf/rc_muse_rot_mag.json. Usage: PYTHONPATH=src:bin/dr4 python bin/dr4/rc_muse_rot_mag.py
"""

from __future__ import annotations

import json

import numpy as np
from astropy.table import Table
from scipy.optimize import least_squares

import rc_common as rc
from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.paths import project_root, raw_dir

BINS = [10.0, 16.5, 17.5, 18.5, 19.5, 20.5]
RINGS = [(0, 100), (100, 200), (200, 300), (150, 300)]


def los_fit(phi, v, e, phi0=None):
    sig2 = max(np.var(v) - np.median(e) ** 2, 1.0)
    w = 1 / np.sqrt(sig2 + e ** 2)
    if phi0 is None:
        f = lambda p: (p[0] + p[1] * np.sin(phi - p[2]) - v) * w
        r = least_squares(f, [np.median(v), 5.0, np.radians(14.0)])
        A, ph = r.x[1], r.x[2]
        return (ph + np.pi) % (2 * np.pi) if A < 0 else ph % (2 * np.pi)
    X = np.vstack([np.ones_like(phi), np.sin(phi - phi0)]).T
    return np.linalg.lstsq(X * w[:, None], v * w, rcond=None)[0][1]


def main() -> int:
    h = Table.read(raw_dir() / "omegacat_vi_kinematics" / "catalog_and_selections.fits")
    m = (np.asarray(h["selection_hq_los"], float) > 0) & np.isfinite(np.asarray(h["vlos"], float))
    x, y = cf.tangent_xy(np.asarray(h["RA"], float)[m], np.asarray(h["DEC"], float)[m])
    r = np.hypot(x, y); phi = np.arctan2(x, y); f = np.asarray(h["f625w"], float)[m]
    v = np.asarray(h["vlos"], float)[m]; e = np.asarray(h["vlos_err"], float)[m]
    ok = np.abs(v - np.median(v)) < 60
    rng = np.random.default_rng(0)
    res = {"muse": [], "cf_hst": []}
    for lo, hi in RINGS:
        s0 = ok & (r >= lo) & (r < hi)
        phi0 = los_fit(phi[s0], v[s0], e[s0])
        for b in range(len(BINS) - 1):
            s = s0 & (f >= BINS[b]) & (f < BINS[b + 1])
            if s.sum() < 200:
                continue
            idx = np.flatnonzero(s)
            A = los_fit(phi[idx], v[idx], e[idx], phi0)
            bs = [los_fit(phi[j], v[j], e[j], phi0) for j in (rng.choice(idx, len(idx)) for _ in range(200))]
            res["muse"].append({"lo": lo, "hi": hi, "bin": BINS[b:b + 2], "n": int(s.sum()), "A": float(A),
                                "A_err": float(np.std(bs)), "phi0_deg": float(np.degrees(phi0))})
            print(f"MUSE {lo}-{hi} F625W {BINS[b]}-{BINS[b + 1]} N {s.sum():5d} A {A:.2f}+-{np.std(bs):.2f} km/s"
                  f" (PA0 {np.degrees(phi0):.0f})", flush=True)
    C = rc.load_cf(); H = rc.load_hst()
    ic, ih, _, _ = rc.mutual_match(C, H, 0.04)
    D = rc.diff(C, H, ic, ih, sub_sys_A=True); D["f"] = H["g"][ih]
    rr = np.hypot(D["x"], D["y"])
    for lo, hi in RINGS:
        for b in range(len(BINS) - 1):
            s = (rr >= lo) & (rr < hi) & (D["f"] >= BINS[b]) & (D["f"] < BINS[b + 1])
            if s.sum() < 100:
                continue
            o = rc.fit_boot(D, ["off_a", "off_d", "vT", "vR"], s, nboot=200)
            res["cf_hst"].append({"lo": lo, "hi": hi, "bin": BINS[b:b + 2], "n": o["n"], "dT": o["theta"][2],
                                  "dT_err": o["err"][2], "G_median": float(np.median(D["g"][s]))})
            print(f"CF-HST {lo}-{hi} F625W {BINS[b]}-{BINS[b + 1]} N {o['n']:6d} d_T {o['theta'][2]:+.4f}+-{o['err'][2]:.4f}"
                  f" (G_med {np.median(D['g'][s]):.1f})", flush=True)
    (project_root() / "results" / "dr4" / "cf" / "rc_muse_rot_mag.json").write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
