"""DR4 outer extension: ring fits 300-5500" with the E2 selection (unblinded by user decision, 2026-12-03).

The plan's blinding (docs/PLAN_2026-12-03_dr4_outer_members.md v3) is dropped at the user's request; a freeze record
noting that decision is written to results/dr4/ext/freeze_unblinded.json and satisfies the guard in
outer_gaia_dr4.measure_rings. Nothing else in the estimator changes: production per-ring 2D mixture (cluster Gaussian
in R/T + fixed-shape empirical field template in absolute PM, selection-matched by err_max and G range).

Stars: Q_DR4, G < 20.5, AGIS astrometry (cone < 2 deg, far field 2-4.5 deg), mu_sys from the bridge (variant B).
Selection: production error ceiling 0.4 x sigma_VB21(R) (clamps to 0.091 mas/yr beyond 2400") + S2 parallax + S3 CMD
window (bin/dr4/ext_e2.selections, E1 definitions). Field template: same selection, 3.0-4.5 deg, tail-masked
(PA 120 +- 45). Variants of the RING stars:
  M  off-tail (tail mask also on the rings; plan v3 baseline)
  A  all azimuths
  T  tail sectors only
Outputs: results/dr4/ext/rings_ext_{M,A,T}.ecsv, rings_ext.json, plots/dr4_ext_rings.png.
Usage: PYTHONPATH=src python bin/dr4/ext_rings_unblinded.py
"""

from __future__ import annotations

import json
import subprocess
import sys
from datetime import datetime, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA, OCEN_VSYS_KMS
from ocen_dm.kinematics.outer_gaia import DEFAULT_EDGES, _composite_tracer
from ocen_dm.kinematics.outer_gaia_dr4 import RingFitError, measure_rings
from ocen_dm.kinematics.outer_profile import load_members
from ocen_dm.kinematics.perspective import depth_dispersion, systemic_pm_field, systemic_velocity_vector
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import processed_dir, project_root
from ocen_dm.selection.dr4_outer import axis_distance, config_hash, deredden, position_angle
from ocen_dm.selection.field_template import field_density_2d

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
import ext_e1  # noqa: E402
ext_e1.COLS.append("pmra_pmdec_corr")
import ext_e2 as E  # noqa: E402

OUT = project_root() / "results" / "dr4" / "ext"
TMP = processed_dir() / "dr4"
EDGES = np.concatenate([DEFAULT_EDGES, E.OUTER_EDGES[1:]])
ERR_FRAC = 0.4


def template_table(t: Table, mu_sys) -> Table:
    ra, dec = np.asarray(t["ra"], float), np.asarray(t["dec"], float)
    ea, ed = systemic_pm_field(ra, dec, systemic_velocity_vector(OCEN_RA, OCEN_DEC, mu_sys[0], mu_sys[1], OCEN_VSYS_KMS, D), D)
    x = (ra - OCEN_RA) * np.cos(np.radians(OCEN_DEC)) * 3600.0; y = (dec - OCEN_DEC) * 3600.0
    return Table({"r_arcsec": np.hypot(x, y), "sys_a": ea, "sys_d": ed,
                  "mu_a": np.asarray(t["pmra"], float) - ea, "mu_d": np.asarray(t["pmdec"], float) - ed,
                  "pm_error": 0.5 * (np.asarray(t["pmra_error"], float) + np.asarray(t["pmdec_error"], float)),
                  "g_mag": np.asarray(t["phot_g_mean_mag"], float)})


def member_table(t: Table) -> Table:
    return Table({"source_id": t["source_id"], "ra": t["ra"], "dec": t["dec"], "pmra": t["pmra"], "pmdec": t["pmdec"],
                  "pmra_error": t["pmra_error"], "pmdec_error": t["pmdec_error"],
                  "pmra_pmdec_corr": t["pmra_pmdec_corr"], "g_mag": t["phot_g_mean_mag"],
                  "quality_flag": np.zeros(len(t), int), "membership_prob": np.full(len(t), np.nan)})


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True); TMP.mkdir(parents=True, exist_ok=True)
    e1 = json.loads((OUT / "e1.json").read_text())
    mu = tuple(json.loads((project_root() / "results" / "dr4" / "bridge_rings.json").read_text())["B"]["mu_sys"])
    t = ext_e1.load()
    ra, dec = np.asarray(t["ra"], float), np.asarray(t["dec"], float)
    r = np.asarray(t["r_deg"], float)
    on = axis_distance(position_angle(ra, dec), E.TAIL_PA) <= E.TAIL_HW
    g0, c0, _ = deredden(ra, dec, t["phot_g_mean_mag"], t["bp_rp"])
    s23 = _s23_without_s1(t, e1, g0, c0)          # S2 & S3; the production error ceiling is applied after projection

    config = {"selection": "Q_DR4, G<20.5, err<0.4 sigma_VB21(R), S2 3k, S3 3 sqrt(w^2+s^2)", "tail_pa": E.TAIL_PA,
              "tail_hw": E.TAIL_HW, "template": "3.0-4.5 deg, same selection, tail-masked", "edges": EDGES.tolist(),
              "mu_sys": list(mu), "e1_cmd_nodes": e1["cmd"]["nodes_ridge"]}
    fpath = OUT / "freeze_unblinded.json"
    fpath.write_text(json.dumps({"config_hash": config_hash(config), "config": config,
                                 "note": "blinding dropped by user decision 2026-12-03 ('lets skip blinding')",
                                 "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}, indent=1))

    tmpl = template_table(t[s23 & ~on & (r >= 3.0)], mu)
    tmpl = tmpl[tmpl["pm_error"] < 0.5]                      # template error range wider than any ring ceiling
    tmpl_fn = lambda **kw: field_density_2d(table=tmpl, r_min_arcsec=0.0, **kw)
    tr = _composite_tracer(D)
    depth = lambda rr: depth_dispersion(tr, rr * D * 1e3 / 206264.806, float(np.hypot(*mu)), D)
    rp, sp = published_profile()

    tabs, res = {}, {"config": config, "n_template": len(tmpl)}
    ring_stars = (r * 3600 < EDGES[-1]) & s23
    for name, m in (("M", ring_stars & ~on), ("A", ring_stars), ("T", ring_stars & on)):
        path = TMP / f"ext_members_{name}.ecsv"
        member_table(t[m]).write(path, format="ascii.ecsv", overwrite=True)
        smp = load_members(path, exact=True, distance_kpc=D, mu_sys=mu)
        keep = 0.5 * (smp.err_r + smp.err_t) < ERR_FRAC * np.interp(smp.r_arcsec, rp, sp)
        rows, fails = [], {}
        for lo, hi in zip(EDGES[:-1], EDGES[1:]):
            try:
                rows.append(measure_rings(smp, keep, np.array([lo, hi]), tmpl_fn, depth, freeze=(fpath, config)))
            except RingFitError as exc:
                fails[f"{lo:.0f}-{hi:.0f}"] = str(exc)
        from astropy.table import vstack
        tb = vstack(rows); tb.meta.update({"variant": name, "fails": fails, "mu_sys": list(mu)})
        tb.write(OUT / f"rings_ext_{name}.ecsv", format="ascii.ecsv", overwrite=True)
        tabs[name] = tb; res[f"{name}_fails"] = fails
        print(f"\n== {name}  fails: {fails}")
        for row in tb:
            print(f" {row['r_lower']:5.0f}-{row['r_upper']:5.0f} N {row['n_stars']:5d} Ncl {row['n_cluster']:7.1f} f_field {row['f_field']:.3f}"
                  f"  sR {row['sigma_pmr']:.3f}+-{row['sigma_pmr_err']:.3f}  sT {row['sigma_pmt']:.3f}+-{row['sigma_pmt_err']:.3f}"
                  f"  <T> {row['mean_pmt']:+.3f}", flush=True)
    cols = ("r_lower", "r_upper", "r_median", "n_stars", "n_cluster", "f_field", "sigma_pmr", "sigma_pmr_err",
            "sigma_pmt", "sigma_pmt_err", "mean_pmr", "mean_pmt")
    for k, tb in tabs.items():
        res[k] = {c: np.asarray(tb[c], float).round(5).tolist() for c in cols}
    res["meta"] = {"created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                   "git": subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                                         cwd=project_root()).stdout.strip()}
    (OUT / "rings_ext.json").write_text(json.dumps(res, indent=1))

    # ---- plot: sigma_R, sigma_T vs R for M/A/T with the existing EDR3 and DR4-D products
    from ocen_dm.kinematics.outer_gaia import load_edr3_profile
    P = load_edr3_profile(); Dp = Table.read(project_root() / "results" / "dr4" / "rings_D.ecsv")
    fig, ax = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    for j, c in enumerate(("sigma_pmr", "sigma_pmt")):
        a = ax[j]
        a.errorbar(P["r_median"], P[c], P[c + "_err"], fmt="s", color="0.6", ms=4, label="EDR3 production")
        a.errorbar(Dp["r_median"] * 1.01, Dp[c], Dp[c + "_err"], fmt="D", color="k", ms=4, mfc="none", label="DR4 D (1.0-1.6 deg template)")
        for k, col, off in (("M", "C3", 1.02), ("A", "C0", 1.03), ("T", "C1", 1.04)):
            tb = tabs[k]
            a.errorbar(np.asarray(tb["r_median"]) * off, tb[c], tb[c + "_err"], fmt="o", color=col, ms=4,
                       label={"M": "ext: off-tail", "A": "ext: all azimuths", "T": "ext: tail sectors"}[k])
        a.axvline(2400, color="0.5", ls=":"); a.axvline(0.95 * 3600, color="0.5", ls="--", lw=0.7)
        a.set_xscale("log"); a.set_xlabel("R [arcsec]"); a.set_title(c.replace("sigma_pm", "sigma_").upper().replace("SIGMA_", "sigma_"))
        a.text(0.95 * 3600 * 1.02, 0.02, "r_J(peri)", fontsize=7, color="0.4")
    ax[0].set_ylabel("PM dispersion [mas/yr]"); ax[0].legend(fontsize=7); ax[0].set_ylim(0, None)
    fig.suptitle("DR4 rings to 5500\": S2+S3 selection, far-field (3-4.5 deg) tail-masked template; unblinded")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_ext_rings.png", dpi=110)
    return 0


def _s23_without_s1(t, e1, g0, c0) -> np.ndarray:
    """S2 & S3 of ext_e2.selections, without its S1 (the production ceiling replaces it here)."""
    saved = E.S1_MAX
    try:
        E.S1_MAX = np.inf
        return E.selections(t, e1, g0, c0)["S1S2S3"]
    finally:
        E.S1_MAX = saved


if __name__ == "__main__":
    raise SystemExit(main())
