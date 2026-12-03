"""EDR3 -> DR4 bridge on identical stars (plan v2 step 2, docs/PLAN_2026-12-03_dr4_members.md).

One change at a time, the same ring estimator (``outer_gaia_dr4.measure_rings``) throughout:

  P  production product ``ocen_pm_dispersion_edr3_ours`` (all VB21 stars passing the EDR3 selection)
  A  EDR3 astrometry, only the selected stars that have a unique DR4 probable match with a DR4 AGIS
     6p solution                                         -> effect of losing unmatched stars
  B  the same stars, PMs and their covariance swapped to DR4 AGIS (all_source_astrometry);
     same DR3 field template, same template error ceiling as A  -> effect of the astrometry alone
  C  as B with a DR4 field template built from DR4 AGIS stars in the same 1-1.6 deg annulus with
     the production template cuts, matched to the DR4 errors  -> effect of the template

Selection is frozen from EDR3 (VB21 quality bit 2, err < 0.4 x published pilot); positions stay at
the EDR3 values (the 1.5 yr epoch offset moves stars by ~11 mas, irrelevant to ring membership).
Systemic PM is recomputed from each variant's own PMs of the same secure stars.

Outputs: results/dr4/bridge_rings.json, results/dr4/bridge_{A,B,C}.ecsv, plots/dr4_bridge_rings.png.
Usage: PYTHONPATH=src python bin/dr4/bridge_rings.py
"""

from __future__ import annotations

import json
import subprocess
from datetime import datetime, timezone

import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA, OCEN_VSYS_KMS
from ocen_dm.kinematics.outer_gaia import DEFAULT_EDGES, QUALITY_BIT, _composite_tracer, load_edr3_profile
from ocen_dm.kinematics.outer_gaia_dr4 import measure_rings
from ocen_dm.kinematics.outer_profile import load_members
from ocen_dm.kinematics.perspective import depth_dispersion, systemic_pm_field, systemic_velocity_vector
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import data_dir, processed_dir, project_root
from ocen_dm.selection.field_template import R_INNER_DEG, R_OUTER_DEG, field_density_2d

RAW = data_dir() / "raw" / "gaia_dr4"
OUT = project_root() / "results" / "dr4"
TMP = processed_dir() / "dr4"


def unique_matches(nb: Table) -> dict[int, int]:
    """dr3_source_id -> DR4 source_id for unique probable matches in both directions."""
    m = np.asarray(nb["probable_match"], bool)
    d3 = np.asarray(nb["dr3_source_id"], np.int64)[m]; d4 = np.asarray(nb["source_id"], np.int64)[m]
    u3, c3 = np.unique(d3, return_counts=True); u4, c4 = np.unique(d4, return_counts=True)
    ok = np.isin(d3, u3[c3 == 1]) & np.isin(d4, u4[c4 == 1])
    return dict(zip(d3[ok].tolist(), d4[ok].tolist()))


def dr4_template_table(agis: Table, mu_sys: tuple[float, float],
                       r_range: tuple[float, float] = (R_INNER_DEG, R_OUTER_DEG)) -> Table:
    """DR4 AGIS field in an annulus (default: the production template annulus) with the production cuts."""
    r_deg = np.asarray(agis["r_deg"], float)
    g = np.asarray(agis["phot_g_mean_mag"], float)
    pme = 0.5 * (np.asarray(agis["pmra_error"], float) + np.asarray(agis["pmdec_error"], float))
    keep = ((r_deg > r_range[0]) & (r_deg < r_range[1]) & np.isfinite(g) & (g < 20.5)
            & (np.asarray(agis["ruwe"], float) < 1.4) & (np.asarray(agis["astrometric_excess_noise"], float) < 1.0)
            & (pme < 1.5))
    t = agis[keep]
    ra, dec = np.asarray(t["ra"], float), np.asarray(t["dec"], float)
    v_sys = systemic_velocity_vector(OCEN_RA, OCEN_DEC, mu_sys[0], mu_sys[1], OCEN_VSYS_KMS, D)
    ea, ed = systemic_pm_field(ra, dec, v_sys, D)
    x = (ra - OCEN_RA) * np.cos(np.radians(OCEN_DEC)) * 3600.0; y = (dec - OCEN_DEC) * 3600.0
    return Table({"r_arcsec": np.hypot(x, y), "sys_a": ea, "sys_d": ed,
                  "mu_a": np.asarray(t["pmra"], float) - ea, "mu_d": np.asarray(t["pmdec"], float) - ed,
                  "pm_error": pme[keep], "g_mag": g[keep]})


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True); TMP.mkdir(parents=True, exist_ok=True)
    cat = Table.read(processed_dir() / "tails" / "vasiliev2021_ocen_members.ecsv")
    nb = Table.read(RAW / "ocen_vb21_dr4_nb.fits")
    agis = Table.read(RAW / "ocen_dr4_agis.fits")

    # EDR3 selection, frozen (identical to outer_gaia.build_edr3_profile)
    base = load_members(exact=True, distance_kpc=D)
    rp, sp = published_profile()
    err3 = 0.5 * (base.err_r + base.err_t)
    keep3 = ((np.asarray(cat["quality_flag"], int) & QUALITY_BIT) > 0) & (err3 < 0.4 * np.interp(base.r_arcsec, rp, sp))

    # unique DR4 match with a DR4 AGIS 6p solution
    mp = unique_matches(nb)
    a_id = np.asarray(agis["source_id"], np.int64)
    a_ix = {s: i for i, s in enumerate(a_id.tolist())}
    d3 = np.asarray(cat["source_id"], np.int64)
    j = np.array([a_ix.get(mp.get(int(s), -1), -1) for s in d3])
    matched = j >= 0
    sel = keep3 & matched
    stats = {"n_vb21": len(cat), "n_selected_edr3": int(keep3.sum()), "n_unique_probable": len(mp),
             "n_selected_matched": int(sel.sum()),
             "dr4_quality_flag0_frac": float(np.mean(np.asarray(agis["quality_flag"])[j[sel]] == 0)),
             "dr4_unreliable_frac": float(np.mean(np.asarray(agis["unreliable_astrometry"], bool)[j[sel]]))}

    # variant tables (rows = matched VB21 stars; selection carried as a column)
    tA = cat[matched]; tA["sel"] = sel[matched]
    tB = tA.copy()
    jj = j[matched]
    for c in ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "parallax", "parallax_error"):
        tB[c] = np.asarray(agis[c], float)[jj].astype(tB[c].dtype)
    for name, t in (("A", tA), ("B", tB)):
        t.write(TMP / f"bridge_members_{name}.ecsv", format="ascii.ecsv", overwrite=True)

    tr = _composite_tracer(D)
    res, tables = {}, {}
    sA = load_members(TMP / "bridge_members_A.ecsv", exact=True, distance_kpc=D)
    sB = load_members(TMP / "bridge_members_B.ecsv", exact=True, distance_kpc=D)
    errA = 0.5 * (sA.err_r + sA.err_t)
    tmpl4 = dr4_template_table(agis, sB.mu_sys)
    variants = {
        "A": (sA, field_density_2d, None),
        "B": (sB, field_density_2d, errA),
        "C": (sB, lambda **kw: field_density_2d(table=tmpl4, **kw), None),
    }
    for k, (s, tmpl, me) in variants.items():
        depth = lambda r, s=s: depth_dispersion(tr, r * D * 1e3 / 206264.806, float(np.hypot(*s.mu_sys)), D)
        t = measure_rings(s, np.asarray(tA["sel"], bool), DEFAULT_EDGES, tmpl, depth, match_err=me)
        t.meta.update({"variant": k, "mu_sys": list(s.mu_sys)})
        t.write(OUT / f"bridge_{k}.ecsv", format="ascii.ecsv", overwrite=True)
        tables[k] = t
        res[k] = {"mu_sys": list(s.mu_sys), **{c: np.asarray(t[c], float).round(5).tolist()
                  for c in ("r_median", "n_stars", "sigma_pmr", "sigma_pmr_err", "sigma_pmt", "sigma_pmt_err",
                            "mean_pmt", "f_field", "n_cluster", "median_err")}}
        print(k, "mu_sys", np.round(s.mu_sys, 4), flush=True)
    P = load_edr3_profile()
    res["P"] = {c: np.asarray(P[c], float).round(5).tolist() for c in
                ("r_median", "n_stars", "sigma_pmr", "sigma_pmr_err", "sigma_pmt", "sigma_pmt_err", "mean_pmt", "f_field")}
    res["stats"] = stats
    res["n_template_dr4"] = len(tmpl4)
    res["meta"] = {"created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                   "git": subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                                         cwd=project_root()).stdout.strip()}
    (OUT / "bridge_rings.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(stats, indent=1))
    hdr = f"{'ring':>10} " + " ".join(f"{k+c:>14}" for k in "PABC" for c in ("R",)) + " " + \
          " ".join(f"{k+c:>14}" for k in "PABC" for c in ("T",))
    print(hdr)
    for i in range(len(P)):
        rr = f"{P['r_lower'][i]:.0f}-{P['r_upper'][i]:.0f}"
        row = [f"{res[k]['sigma_pmr'][i]:.3f}+-{res[k]['sigma_pmr_err'][i]:.3f}" for k in "PABC"]
        row += [f"{res[k]['sigma_pmt'][i]:.3f}+-{res[k]['sigma_pmt_err'][i]:.3f}" for k in "PABC"]
        print(f"{rr:>10} " + " ".join(f"{x:>14}" for x in row))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
