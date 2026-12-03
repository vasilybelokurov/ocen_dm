"""Step 1a (error check): adopted DR4 profile refitted in G bins. If the PM errors are right, bright and faint stars in a
ring give the same dispersion (masses too similar for segregation at these G); a faint-bin excess means underestimated
faint-star errors (or residual crowding), a deficit means overestimated errors.

Same sample, ceiling, latitude-tilted far template and estimator as rings_ext_A_b (bin/dr4/ext_rings_btilt.py), variant A,
with an extra G mask. Bins: G < 18, 18-19.5, 19.5-20.5. Rings with < 100 stars in a bin are skipped.
Outputs: results/dr4/ext/adopted_gsplit.json, plots/dr4_adopted_gsplit.png.
Usage: PYTHONPATH=src python bin/dr4/adopted_gsplit.py
"""

from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA
from ocen_dm.kinematics.outer_gaia import _composite_tracer
from ocen_dm.kinematics.outer_gaia_dr4 import RingFitError, measure_rings
from ocen_dm.kinematics.outer_profile import load_members
from ocen_dm.kinematics.perspective import depth_dispersion
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import project_root
from ocen_dm.selection.dr4_outer import axis_distance, deredden, galactic_offsets, position_angle
from ocen_dm.selection.field_template import field_density_2d

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
import ext_e1  # noqa: E402
ext_e1.COLS.append("pmra_pmdec_corr")
import ext_e2 as E  # noqa: E402
import ext_rings_unblinded as U  # noqa: E402
from ext_rings_btilt import tilt  # noqa: E402

OUT = project_root() / "results" / "dr4" / "ext"
GBINS = ((0.0, 18.0), (18.0, 19.5), (19.5, 20.5))
NMIN = 100


def main() -> int:
    mu = tuple(json.loads((OUT / "rings_ext.json").read_text())["config"]["mu_sys"])
    e1 = json.loads((OUT / "e1.json").read_text())
    t = ext_e1.load(); r = np.asarray(t["r_deg"], float)
    on = axis_distance(position_angle(t["ra"], t["dec"]), E.TAIL_PA) <= E.TAIL_HW
    g0, c0, _ = deredden(t["ra"], t["dec"], t["phot_g_mean_mag"], t["bp_rp"])
    tm = U._s23_without_s1(t, e1, g0, c0) & ~on & (r >= 3.0)
    tmpl = U.template_table(t[tm], mu)
    tmpl["db"] = galactic_offsets(t["ra"][tm], t["dec"][tm])[1]
    tmpl = tmpl[tmpl["pm_error"] < 0.5]; db = np.asarray(tmpl["db"])
    tr = _composite_tracer(D); depth = lambda rr: depth_dispersion(tr, rr * D * 1e3 / 206264.806, float(np.hypot(*mu)), D)
    rp, sp = published_profile()
    fpath = OUT / "freeze_unblinded.json"; cfg = json.loads(fpath.read_text())["config"]
    smp = load_members(U.TMP / "ext_members_A.ecsv", exact=True, distance_kpc=D, mu_sys=mu)
    keep = 0.5 * (smp.err_r + smp.err_t) < 0.4 * np.interp(smp.r_arcsec, rp, sp)
    res = {}
    for glo, ghi in GBINS:
        key = f"G{glo:g}-{ghi:g}"; res[key] = []
        kg = keep & (smp.g_mag >= glo) & (smp.g_mag < ghi)
        for lo, hi in zip(U.EDGES[:-1], U.EDGES[1:]):
            inr = (smp.r_arcsec >= lo) & (smp.r_arcsec < hi)
            if (kg & inr).sum() < NMIN:
                continue
            rr = kg & inr & (np.hypot(smp.mu_r, smp.mu_t) > 2.0)
            xs = smp.r_arcsec[rr] / 3600 * np.sin(smp.phi[rr]); ys = smp.r_arcsec[rr] / 3600 * np.cos(smp.phi[rr])
            target = float(np.mean(galactic_offsets(OCEN_RA + xs / np.cos(np.radians(OCEN_DEC)), OCEN_DEC + ys)[1])) if rr.sum() > 50 else 0.0
            tt = tmpl.copy(); tt["weight"] = tilt(db, target)
            fn = lambda **kw: field_density_2d(table=tt, r_min_arcsec=0.0, **kw)
            try:
                row = measure_rings(smp, kg, np.array([lo, hi]), fn, depth, freeze=(fpath, cfg))[0]
            except RingFitError as exc:
                print(key, lo, hi, "FAIL", exc); continue
            d = {c: float(row[c]) for c in ("r_lower", "r_upper", "r_median", "n_stars", "f_field", "sigma_pmr",
                                             "sigma_pmr_err", "sigma_pmt", "sigma_pmt_err", "median_g", "median_err")}
            res[key].append(d)
            print(f"{key:9s} {lo:5.0f}-{hi:5.0f} N {d['n_stars']:6.0f} ff {d['f_field']:.2f} med err {d['median_err']:.3f}"
                  f" | sR {d['sigma_pmr']:.3f}+-{d['sigma_pmr_err']:.3f} sT {d['sigma_pmt']:.3f}+-{d['sigma_pmt_err']:.3f}", flush=True)
    (OUT / "adopted_gsplit.json").write_text(json.dumps(res, indent=1))
    fig, ax = plt.subplots(2, 2, figsize=(12, 7), sharex=True, gridspec_kw={"height_ratios": [3, 1.3]})
    ref = res["G18-19.5"]; rl = np.array([x["r_lower"] for x in ref])
    for j, c in enumerate(("sigma_pmr", "sigma_pmt")):
        for (key, rows), col, off in zip(res.items(), ("C0", "C2", "C3"), (0.98, 1.0, 1.02)):
            if not rows: continue
            rm = np.array([x["r_median"] for x in rows]) * off
            ax[0, j].errorbar(rm, [x[c] for x in rows], [x[c + "_err"] for x in rows], fmt="o", ms=4, color=col, label=key)
            if key == "G18-19.5": continue
            z = []
            for x in rows:
                k = np.flatnonzero(np.isclose(rl, x["r_lower"]))
                z.append((x[c] - ref[k[0]][c]) / np.hypot(x[c + "_err"], ref[k[0]][c + "_err"]) if k.size else np.nan)
            ax[1, j].plot(rm, z, "o", color=col)
        ax[0, j].set_xscale("log"); ax[0, j].set_yscale("log"); ax[0, j].set_xlim(250, 6500); ax[0, j].set_title(c); ax[0, j].set_ylabel("dispersion [mas/yr]")
        ax[1, j].axhline(0, color="k", lw=0.8); ax[1, j].axhspan(-2, 2, color="0.9")
        ax[1, j].set_ylabel("(bin - G18-19.5) / err"); ax[1, j].set_xlabel("R [arcsec]")
    ax[0, 0].legend(fontsize=8)
    fig.suptitle("Adopted DR4 profile split by G (error check)")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_adopted_gsplit.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
