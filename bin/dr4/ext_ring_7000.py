"""Dispersion fits in 5500-7000" (beyond the adopted profile), off-tail (M7) and tail sectors (T7) separately.

Motivation: bin/dr4/ext_beyond.py finds an off-tail cluster excess of 16 +- 5 stars at 5500-7000" (4.9 sigma) and
37 +- 7 in the tail sectors. Same selection, error ceiling (0.091 mas/yr beyond 2400"), estimator and latitude-tilted
far template as rings_ext_{M,T}_b (bin/dr4/ext_rings_btilt.py). The 4500-5500" ring is refitted too as a
reproduction check against rings_ext_{M,T}_b. Freeze file results/dr4/ext/freeze_beyond.json (edges 4500-5500-7000).
Outputs: results/dr4/ext/rings_ext_{M7,T7}.ecsv, data/processed/dr4/ext_members_{M7,T7}.ecsv (stars to 7000");
projection plots with: PYTHONPATH=src python bin/dr4/plot_ext_projections.py M7 (T7).
Usage: PYTHONPATH=src python bin/dr4/ext_ring_7000.py
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone

import numpy as np
from astropy.table import Table, vstack

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA
from ocen_dm.kinematics.outer_gaia import _composite_tracer
from ocen_dm.kinematics.outer_gaia_dr4 import RingFitError, measure_rings
from ocen_dm.kinematics.outer_profile import load_members
from ocen_dm.kinematics.perspective import depth_dispersion
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import project_root
from ocen_dm.selection.dr4_outer import axis_distance, config_hash, deredden, galactic_offsets, position_angle
from ocen_dm.selection.field_template import field_density_2d

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
import ext_e1  # noqa: E402
ext_e1.COLS.append("pmra_pmdec_corr")
import ext_e2 as E  # noqa: E402
import ext_rings_unblinded as U  # noqa: E402
from ext_rings_btilt import tilt  # noqa: E402

EDGES = np.array([4500.0, 5500.0, 7000.0])


def main() -> int:
    OUT = U.OUT
    mu = tuple(json.loads((OUT / "rings_ext.json").read_text())["config"]["mu_sys"])
    e1 = json.loads((OUT / "e1.json").read_text())
    t = ext_e1.load(); r = np.asarray(t["r_deg"], float)
    on = axis_distance(position_angle(t["ra"], t["dec"]), E.TAIL_PA) <= E.TAIL_HW
    g0, c0, _ = deredden(t["ra"], t["dec"], t["phot_g_mean_mag"], t["bp_rp"])
    s23 = U._s23_without_s1(t, e1, g0, c0)
    config = {"selection": "Q_DR4, G<20.5, err<0.4 sigma_VB21(R), S2 3k, S3 3 sqrt(w^2+s^2)", "tail_pa": E.TAIL_PA,
              "tail_hw": E.TAIL_HW, "template": "3.0-4.5 deg, same selection, tail-masked, latitude-tilted",
              "edges": EDGES.tolist(), "mu_sys": list(mu), "e1_cmd_nodes": e1["cmd"]["nodes_ridge"]}
    fpath = OUT / "freeze_beyond.json"
    fpath.write_text(json.dumps({"config_hash": config_hash(config), "config": config,
                                 "note": "rings beyond 5500\" after the counts test (user OK 2026-12-04)",
                                 "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}, indent=1))
    tm = s23 & ~on & (r >= 3.0)
    tmpl = U.template_table(t[tm], mu); tmpl["db"] = galactic_offsets(t["ra"][tm], t["dec"][tm])[1]
    tmpl = tmpl[tmpl["pm_error"] < 0.5]; db = np.asarray(tmpl["db"])
    tr = _composite_tracer(D); depth = lambda rr: depth_dispersion(tr, rr * D * 1e3 / 206264.806, float(np.hypot(*mu)), D)
    rp, sp = published_profile()
    ring_stars = (r * 3600 >= EDGES[0]) & (r * 3600 < EDGES[-1]) & s23
    for name, m, ref in (("M7", ring_stars & ~on, "M"), ("T7", ring_stars & on, "T")):
        path = U.TMP / f"ext_members_{name}.ecsv"
        U.member_table(t[m]).write(path, format="ascii.ecsv", overwrite=True)
        smp = load_members(path, exact=True, distance_kpc=D, mu_sys=mu)
        keep = 0.5 * (smp.err_r + smp.err_t) < 0.4 * np.interp(smp.r_arcsec, rp, sp)
        rows = []
        for lo, hi in zip(EDGES[:-1], EDGES[1:]):
            rr = keep & (smp.r_arcsec >= lo) & (smp.r_arcsec < hi) & (np.hypot(smp.mu_r, smp.mu_t) > 2.0)
            xs = smp.r_arcsec[rr] / 3600 * np.sin(smp.phi[rr]); ys = smp.r_arcsec[rr] / 3600 * np.cos(smp.phi[rr])
            target = float(np.mean(galactic_offsets(OCEN_RA + xs / np.cos(np.radians(OCEN_DEC)), OCEN_DEC + ys)[1]))
            tt = tmpl.copy(); tt["weight"] = tilt(db, target)
            fn = lambda **kw: field_density_2d(table=tt, r_min_arcsec=0.0, **kw)
            try:
                row = measure_rings(smp, keep, np.array([lo, hi]), fn, depth, freeze=(fpath, config))
            except RingFitError as exc:                 # too few cluster stars to resolve a dispersion: report, skip
                print(f"  {name} {lo:.0f}-{hi:.0f} FAIL: {exc}"); continue
            row["target_db"] = target; rows.append(row)
        if not rows:
            continue
        tb = vstack(rows); tb.meta.update({"variant": name, "mu_sys": list(mu)})
        tb.write(OUT / f"rings_ext_{name}.ecsv", format="ascii.ecsv", overwrite=True)
        old = Table.read(OUT / f"rings_ext_{ref}_b.ecsv"); o = old[np.isclose(old["r_lower"], 4500)]
        print(f"== {name}" + (f"  (reproduction of {ref}_b 4500-5500: sR {o[0]['sigma_pmr']:.3f} sT {o[0]['sigma_pmt']:.3f}"
                              f" Ncl {o[0]['n_cluster']:.1f})" if len(o) else f"  ({ref}_b has no 4500-5500 ring: fit failed there)"))
        for x in tb:
            print(f"  {x['r_lower']:5.0f}-{x['r_upper']:5.0f}  N {x['n_stars']:5d}  Ncl {x['n_cluster']:5.1f}  f_field {x['f_field']:.3f}"
                  f"  sR {x['sigma_pmr']:.3f}+-{x['sigma_pmr_err']:.3f}  sT {x['sigma_pmt']:.3f}+-{x['sigma_pmt_err']:.3f}"
                  f"  mean R {x['mean_pmr']:+.3f} T {x['mean_pmt']:+.3f}  r_med {x['r_median']:.0f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
