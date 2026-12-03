"""DR4 outer PM dispersions, one change at a time after the bridge (plan v2 step 3-4).

Quality cut, frozen 2026-12-03 BEFORE any DR4 kinematic fit, from parallax pulls of near-cluster-PM
stars in rings 2-5 (JOURNAL 2026-12-03): a slice is kept if its robust pull width is <= 1.2x the
cleanest slice and its |pull| > 4 fraction <= 0.5%.

  Q_BASE  = astro_pipeline 3, 6p, quality_flag 0, unreliable_astrometry false   (Lindegren+2026 eq. 21)
  Q_DR4   = Q_BASE & ruwe < 1.075 & ipd_frac_multi_peak <= 2                     (adopted)
  Q_LOOSE = Q_BASE & ruwe < 1.2 & ipd_frac_multi_peak <= 10                      (sensitivity variant)

Variants (same estimator, outer_gaia_dr4.measure_rings; production edges and error ceiling
err < 0.4 x VB21 published sigma(R), frozen):
  B   bridge stars, DR4 astrometry, DR3 template (= results/dr4/bridge_B.ecsv)
  B1  B restricted to stars passing Q_DR4                    -> effect of the DR4 cut on the same stars
  D   all DR4 AGIS stars passing Q_DR4 + error ceiling, DR4 template built with the same cut
  DL  as D with Q_LOOSE (stars and template)                 -> cut sensitivity

Systemic PM fixed to the DR4 value of the bridge (same secure VB21 stars, DR4 astrometry).
Outputs: results/dr4/rings_{B1,D,DL}.ecsv, results/dr4/dr4_rings.json, plots/dr4_rings.png.
Usage: PYTHONPATH=src python bin/dr4/dr4_rings.py
"""

from __future__ import annotations

import json
import subprocess
from datetime import datetime, timezone

import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA
from ocen_dm.kinematics.outer_gaia import DEFAULT_EDGES, _composite_tracer, load_edr3_profile
from ocen_dm.kinematics.outer_gaia_dr4 import measure_rings
from ocen_dm.kinematics.outer_profile import load_members
from ocen_dm.kinematics.perspective import depth_dispersion
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import data_dir, processed_dir, project_root
from ocen_dm.selection.field_template import R_INNER_DEG, R_OUTER_DEG, field_density_2d

import sys
sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from bridge_rings import dr4_template_table  # noqa: E402

RAW = data_dir() / "raw" / "gaia_dr4"
OUT = project_root() / "results" / "dr4"
TMP = processed_dir() / "dr4"
ERR_FRAC = 0.4


def quality(t: Table, kind: str) -> np.ndarray:
    base = ((np.asarray(t["astro_pipeline"]) == 3) & (np.asarray(t["astrometric_params"]) == 95)
            & (np.asarray(t["quality_flag"]) == 0) & ~np.asarray(t["unreliable_astrometry"], bool))
    ruwe = np.asarray(t["ruwe"], float); mp = np.asarray(t["ipd_frac_multi_peak"], float)
    if kind == "dr4":
        return base & (ruwe < 1.075) & (mp <= 2)
    if kind == "loose":
        return base & (ruwe < 1.2) & (mp <= 10)
    raise ValueError(kind)


def g_mag(t: Table) -> np.ndarray:
    g = np.asarray(t["phot_g_mean_mag"], float)
    return np.where(np.isfinite(g), g, np.asarray(t["raw_g_mean_mag"], float))


def member_table(t: Table) -> Table:
    """The columns load_members reads; membership_prob unused (mu_sys is passed explicitly)."""
    return Table({"source_id": t["source_id"], "ra": t["ra"], "dec": t["dec"], "pmra": t["pmra"], "pmdec": t["pmdec"],
                  "pmra_error": t["pmra_error"], "pmdec_error": t["pmdec_error"],
                  "pmra_pmdec_corr": t["pmra_pmdec_corr"], "g_mag": g_mag(t),
                  "quality_flag": np.zeros(len(t), int), "membership_prob": np.full(len(t), np.nan)})


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True); TMP.mkdir(parents=True, exist_ok=True)
    agis = Table.read(RAW / "ocen_dr4_agis.fits")
    bridge = json.loads((OUT / "bridge_rings.json").read_text())
    mu_sys = tuple(bridge["B"]["mu_sys"])
    tr = _composite_tracer(D)
    depth = lambda r: depth_dispersion(tr, r * D * 1e3 / 206264.806, float(np.hypot(*mu_sys)), D)
    rp, sp = published_profile()
    res, tabs = {"mu_sys": list(mu_sys)}, {}

    # --- B1: bridge stars passing the DR4 cut
    tB = Table.read(TMP / "bridge_members_B.ecsv")
    sB = load_members(TMP / "bridge_members_B.ecsv", exact=True, distance_kpc=D, mu_sys=mu_sys)
    tA = Table.read(TMP / "bridge_members_A.ecsv")
    sA = load_members(TMP / "bridge_members_A.ecsv", exact=True, distance_kpc=D)
    nb = Table.read(RAW / "ocen_vb21_dr4_nb.fits")
    from bridge_rings import unique_matches
    mp_ = unique_matches(nb)
    a_ix = {s: i for i, s in enumerate(np.asarray(agis["source_id"], np.int64).tolist())}
    jj = np.array([a_ix[mp_[int(s)]] for s in np.asarray(tB["source_id"], np.int64)])
    qB = quality(agis, "dr4")[jj]
    keepB = np.asarray(tB["sel"], bool)
    errA = 0.5 * (sA.err_r + sA.err_t)
    tabs["B1"] = measure_rings(sB, keepB & qB, DEFAULT_EDGES, field_density_2d, depth, match_err=errA)
    res["B1_frac_kept"] = float((keepB & qB).sum() / keepB.sum())

    # --- D / DL: all DR4 stars
    r_deg = np.asarray(agis["r_deg"], float)
    inner = r_deg < DEFAULT_EDGES[-1] / 3600.0 + 1e-9
    for name, kind in (("D", "dr4"), ("DL", "loose")):
        q = quality(agis, kind)
        sub = agis[inner & q & np.isfinite(g_mag(agis))]
        path = TMP / f"members_{name}.ecsv"
        member_table(sub).write(path, format="ascii.ecsv", overwrite=True)
        s = load_members(path, exact=True, distance_kpc=D, mu_sys=mu_sys)
        err = 0.5 * (s.err_r + s.err_t)
        keep = err < ERR_FRAC * np.interp(s.r_arcsec, rp, sp)
        tmpl_src = agis[q & (r_deg > R_INNER_DEG) & (r_deg < R_OUTER_DEG)]
        tmpl = dr4_template_table(tmpl_src, mu_sys)
        tabs[name] = measure_rings(s, keep, DEFAULT_EDGES, lambda **kw: field_density_2d(table=tmpl, **kw), depth)
        res[f"{name}_n_template"] = len(tmpl)
        print(name, "stars in rings:", int(keep.sum()), "template:", len(tmpl), flush=True)

    P = load_edr3_profile()
    Bt = Table.read(OUT / "bridge_B.ecsv")
    tabs_all = {"P": P, "B": Bt, **tabs}
    cols = ("r_median", "n_stars", "sigma_pmr", "sigma_pmr_err", "sigma_pmt", "sigma_pmt_err", "mean_pmt", "f_field")
    for k, t in tabs_all.items():
        res[k] = {c: np.asarray(t[c], float).round(5).tolist() for c in cols}
        if k in tabs:
            res[k]["n_cluster"] = np.asarray(t["n_cluster"], float).round(1).tolist()
            res[k]["median_err"] = np.asarray(t["median_err"], float).round(4).tolist()
            t.meta.update({"variant": k, "mu_sys": list(mu_sys)})
            t.write(OUT / f"rings_{k}.ecsv", format="ascii.ecsv", overwrite=True)
    res["meta"] = {"created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                   "git": subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                                         cwd=project_root()).stdout.strip(),
                   "quality_dr4": "Q_BASE & ruwe<1.075 & ipd_frac_multi_peak<=2", "err_frac": ERR_FRAC}
    (OUT / "dr4_rings.json").write_text(json.dumps(res, indent=1))
    print("B1 kept fraction of bridge stars:", round(res["B1_frac_kept"], 3))
    print(f"{'ring':>10} " + " ".join(f"{k+'R':>13}" for k in tabs_all) + " " + " ".join(f"{k+'T':>13}" for k in tabs_all))
    for i in range(len(P)):
        rr = f"{P['r_lower'][i]:.0f}-{P['r_upper'][i]:.0f}"
        row = [f"{res[k]['sigma_pmr'][i]:.3f}+-{res[k]['sigma_pmr_err'][i]:.3f}" for k in tabs_all]
        row += [f"{res[k]['sigma_pmt'][i]:.3f}+-{res[k]['sigma_pmt_err'][i]:.3f}" for k in tabs_all]
        print(f"{rr:>10} " + " ".join(f"{x:>13}" for x in row))
    print("N stars:", {k: [int(x) for x in res[k]["n_stars"]] for k in tabs_all})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
