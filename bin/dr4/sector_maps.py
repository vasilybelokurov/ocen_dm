#!/usr/bin/env python3
"""Step 3 of the DR4-refit follow-up (adversarial review 2026-12-04): sigma_R, sigma_T and mean motions in 8 position-
angle sectors (45 deg, PA from North through East) for the DR4 rings 582-2400" (rings 4-9).

Question: is the ring 4-7 wiggle in sigma_R (pulls +2.8 at 669", -2.1 at 1041", -4.3 at 1307") present in all directions
(cluster structure / shared systematic) or carried by one or two sectors (localised sky systematic)?
Same sample, error ceiling, estimator and latitude-tilted 3-4.5 deg template as the adopted profile
(data/processed/dr4/ext_members_A.ecsv, rings_ext_A_b); the template tilt is set per ring from the whole ring.
Statistic per ring and component: chi2 of the 8 sector values about their weighted mean (7 dof). Rule fixed before
running: chi2/7 <~ 1.5 for sigma_R in rings 4-7 -> no localised systematic; a single sector with |z| > 3 -> localised.
Output: printed table, results/dr4/ext/sector_maps.json, plots/dr4_sector_maps.png
Usage: PYTHONPATH=src python bin/dr4/sector_maps.py
"""
from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA
from ocen_dm.kinematics.outer_gaia import _composite_tracer
from ocen_dm.kinematics.outer_gaia_dr4 import RingFitError, measure_rings
from ocen_dm.kinematics.outer_profile import load_members
from ocen_dm.kinematics.perspective import depth_dispersion
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import processed_dir, project_root
from ocen_dm.selection.dr4_outer import axis_distance, deredden, galactic_offsets, position_angle
from ocen_dm.selection.field_template import field_density_2d

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
import ext_e1  # noqa: E402
ext_e1.COLS.append("pmra_pmdec_corr")
import ext_e2 as E  # noqa: E402
import ext_rings_unblinded as U  # noqa: E402
from ext_rings_btilt import tilt  # noqa: E402

_A = Table.read(project_root() / "results" / "dr4" / "ext" / "rings_ext_A_b.ecsv")
EDGES = np.append(np.asarray(_A["r_lower"][3:9], float), float(_A["r_upper"][8]))   # 582.4 ... 2400" (exact adopted edges)
NSEC = 8


def main() -> int:
    OUT = U.OUT
    mu = tuple(json.loads((OUT / "rings_ext.json").read_text())["config"]["mu_sys"])
    e1 = json.loads((OUT / "e1.json").read_text())
    t = ext_e1.load(); r = np.asarray(t["r_deg"], float)
    on = axis_distance(position_angle(t["ra"], t["dec"]), E.TAIL_PA) <= E.TAIL_HW
    g0, c0, _ = deredden(t["ra"], t["dec"], t["phot_g_mean_mag"], t["bp_rp"])
    s23 = U._s23_without_s1(t, e1, g0, c0)
    tm = s23 & ~on & (r >= 3.0)
    tmpl = U.template_table(t[tm], mu); tmpl["db"] = galactic_offsets(t["ra"][tm], t["dec"][tm])[1]
    tmpl = tmpl[tmpl["pm_error"] < 0.5]; db = np.asarray(tmpl["db"])
    tr = _composite_tracer(D); depth = lambda rr: depth_dispersion(tr, rr * D * 1e3 / 206264.806, float(np.hypot(*mu)), D)
    smp = load_members(processed_dir() / "dr4" / "ext_members_A.ecsv", exact=True, distance_kpc=D, mu_sys=mu)
    rp, sp = published_profile()
    keep = 0.5 * (smp.err_r + smp.err_t) < 0.4 * np.interp(smp.r_arcsec, rp, sp)
    pa = np.degrees(smp.phi) % 360.0
    sec = (pa // (360.0 / NSEC)).astype(int)
    adopted = Table.read(OUT / "rings_ext_A_b.ecsv")
    res = {}
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        rr = keep & (smp.r_arcsec >= lo) & (smp.r_arcsec < hi) & (np.hypot(smp.mu_r, smp.mu_t) > 2.0)
        xs = smp.r_arcsec[rr] / 3600 * np.sin(smp.phi[rr]); ys = smp.r_arcsec[rr] / 3600 * np.cos(smp.phi[rr])
        target = float(np.mean(galactic_offsets(OCEN_RA + xs / np.cos(np.radians(OCEN_DEC)), OCEN_DEC + ys)[1]))
        tt = tmpl.copy(); tt["weight"] = tilt(db, target)
        fn = lambda **kw: field_density_2d(table=tt, r_min_arcsec=0.0, **kw)
        a = adopted[np.isclose(adopted["r_lower"], lo)][0]
        rows = []
        for k in range(NSEC):
            try:
                o = measure_rings(smp, keep & (sec == k), np.array([lo, hi]), fn, depth)[0]
                rows.append({c: float(o[c]) for c in ("sigma_pmr", "sigma_pmr_err", "sigma_pmt", "sigma_pmt_err",
                                                      "mean_pmr", "mean_pmt", "n_cluster")})
            except RingFitError as exc:
                print(f"  {lo:.0f}-{hi:.0f} sector {k}: FAIL {exc}"); rows.append(None)
        d = {"adopted": {c: float(a[c]) for c in ("sigma_pmr", "sigma_pmr_err", "sigma_pmt", "sigma_pmt_err")}, "sectors": rows}
        line = f"{lo:4.0f}-{hi:4.0f}"
        for c in ("sigma_pmr", "sigma_pmt"):
            v = np.array([x[c] for x in rows if x]); e = np.array([x[c + "_err"] for x in rows if x])
            w = 1 / e ** 2; m = np.sum(w * v) / np.sum(w); z = (v - m) / e
            d[c] = {"wmean": float(m), "chi2": float(np.sum(z ** 2)), "dof": int(len(v) - 1), "z": z.round(2).tolist(),
                    "wmean_minus_adopted": float(m - a[c])}
            line += f" | {c[-1].upper()}: chi2 {np.sum(z**2):5.1f}/{len(v)-1}  max|z| {np.max(np.abs(z)):.1f}  z {np.round(z,1)}"
        res[f"{lo:.0f}-{hi:.0f}"] = d
        print(line, flush=True)
    (OUT / "sector_maps.json").write_text(json.dumps(res, indent=1))
    fig, ax = plt.subplots(2, 6, figsize=(20, 6.5), sharex=True)
    cen = (np.arange(NSEC) + 0.5) * 360 / NSEC
    for j, (key, d) in enumerate(res.items()):
        for i, c in enumerate(("sigma_pmr", "sigma_pmt")):
            v = [x[c] if x else np.nan for x in d["sectors"]]; e = [x[c + "_err"] if x else np.nan for x in d["sectors"]]
            ax[i, j].errorbar(cen, v, e, fmt="o", color="C0" if i == 0 else "C3", ms=4)
            ax[i, j].axhline(d["adopted"][c], color="k", lw=0.8)
            ax[i, j].axhspan(d["adopted"][c] - d["adopted"][c + "_err"], d["adopted"][c] + d["adopted"][c + "_err"], color="0.85")
            ax[i, j].set_title(f"{key}\": {c} chi2 {d[c]['chi2']:.1f}/{d[c]['dof']}", fontsize=9)
            ax[1, j].set_xlabel("PA [deg, N through E]")
        ax[0, 0].set_ylabel("sigma_R [mas/yr]"); ax[1, 0].set_ylabel("sigma_T [mas/yr]")
    fig.suptitle("DR4 rings 4-9 in 8 position-angle sectors (line = adopted ring value; band = its error)")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_sector_maps.png", dpi=100)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
