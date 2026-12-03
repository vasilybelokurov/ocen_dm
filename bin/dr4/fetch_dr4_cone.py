"""Fetch the Gaia DR4 data around omega Cen (plan v2, step 1: docs/PLAN_2026-12-03_dr4_members.md).

Server-side tables (WSDB, schema ``vasily``), all built from 2 deg q3c cones on the adopted centre:

* ``ocen_dr4_cone``      -- gaia_dr4.gaia_source, 1,461,380 rows: curated best-of solution per source
                            (astrometry_origin says which pipeline won), photometry, RVs, APs.
* ``ocen_dr4_asa_cone``  -- gaia_dr4.all_source_astrometry, 1,386,765 rows: the AGIS solution of every
                            source, including those whose gaia_source astrometry was superseded by the
                            crowded-field (SIF-CF) pipeline -- inside 0.67 deg 475k gaia_source rows carry
                            CF astrometry, so an AGIS-only sample must come from here.
* ``ocen_vb21_dr4_nb``   -- gaia_dr4.dr3_neighbourhood rows of the 228,055 VB21 EDR3 ids
                            (``vb21_ocen_ids``), for the EDR3 -> DR4 bridge.

Downloaded products (data/raw/gaia_dr4/, each with a .meta.json sidecar):

* ``ocen_dr4_agis.fits``  -- ASA rows with a 6p solution (PMs present), all quality flags kept, joined to
                             gaia_source photometry/RV/origin columns by source_id (LEFT JOIN: ASA sources
                             not in gaia_source keep NULL photometry; raw_g_mean_mag is always present).
* ``ocen_dr4_cf.fits``    -- gaia_source rows whose astrometry comes from SIF-CF or SEAPipe (diagnostics only).
* ``ocen_dr4_g17.fits``   -- every gaia_source row with G < 17, all origins (counts, step 8).
* ``ocen_vb21_dr4_nb.fits`` -- the neighbourhood table.

Usage (WSDB access needed; ~5 min at 0.9 MB/s):
    PYTHONPATH=src python bin/dr4/fetch_dr4_cone.py [--overwrite]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import datetime, timezone

import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DEC, OCEN_RA
from ocen_dm.paths import data_dir

RADIUS_DEG = 2.0
OUT = data_dir() / "raw" / "gaia_dr4"

# The SQL that built the server tables on 2026-12-03 (kept verbatim for provenance; re-run only with --rebuild).
CREATE_SQL = {
    "ocen_dr4_cone": f"""
CREATE TABLE vasily.ocen_dr4_cone AS
SELECT source_id, winning_source_id_astro, winning_source_id_phot, astrometry_origin,
       unreliable_astrometry, unreliable_g_photometry, ref_epoch,
       ra, ra_error, dec, dec_error, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error,
       ra_dec_corr, ra_parallax_corr, ra_pmra_corr, ra_pmdec_corr, dec_parallax_corr, dec_pmra_corr,
       dec_pmdec_corr, parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr,
       astrometric_params, tentative_parallax_bias, blended, astrometric_n_good_obs_al, astrometric_gof_al,
       astrometric_excess_noise, astrometric_matched_transits, visibility_periods_used, astrometric_sigma5d_max,
       ipd_gof_harmonic_amplitude, ipd_frac_multi_peak, ipd_frac_odd_win, ipd_frac_high_gof, ruwe,
       nu_eff_used_in_astrometry, pseudocolour,
       g_photometry_origin, colour_origin, phot_g_n_obs, phot_bp_n_obs, phot_rp_n_obs,
       phot_g_mean_flux, phot_bp_mean_flux, phot_rp_mean_flux, phot_g_mean_flux_over_error,
       phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, phot_proc_flag,
       radial_velocity_origin, radial_velocity, radial_velocity_error, rv_nb_transits, rv_invalid_reason,
       rv_renormalised_gof, rv_single_outlier_probability, rv_expected_sig_to_noise, grvs_mag,
       phot_variable_flag, phot_variable_best_class, ap_origin, teff, logg, mh, ebv,
       q3c_dist(ra, dec, {OCEN_RA}, {OCEN_DEC}) AS r_deg
FROM gaia_dr4.gaia_source
WHERE q3c_radial_query(ra, dec, {OCEN_RA}, {OCEN_DEC}, {RADIUS_DEG})""",
    "ocen_dr4_asa_cone": f"""
CREATE TABLE vasily.ocen_dr4_asa_cone AS
SELECT source_id, quality_flag, spurious_class, unreliable_astrometry, in_gaia_source, astro_pipeline, ref_epoch,
       ra, ra_error, dec, dec_error, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error,
       ra_dec_corr, ra_parallax_corr, ra_pmra_corr, ra_pmdec_corr, dec_parallax_corr, dec_pmra_corr,
       dec_pmdec_corr, parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr,
       astrometric_params, tentative_parallax_bias, blended, astrometric_n_good_obs_al, astrometric_gof_al,
       astrometric_excess_noise, astrometric_matched_transits, visibility_periods_used, astrometric_sigma5d_max,
       matched_transits, matched_multi_peak_transits, blended_transits,
       ipd_gof_harmonic_amplitude, ipd_frac_multi_peak, ipd_frac_odd_win, ipd_frac_high_gof, ruwe,
       nu_eff_used_in_astrometry, pseudocolour, duplicated_source, astrometric_duplicate_source_id,
       sea_env_flag, sea_num_components, num_components, raw_g_mean_mag,
       q3c_dist(ra, dec, {OCEN_RA}, {OCEN_DEC}) AS r_deg
FROM gaia_dr4.all_source_astrometry
WHERE q3c_radial_query(ra, dec, {OCEN_RA}, {OCEN_DEC}, {RADIUS_DEG})""",
    "ocen_vb21_dr4_nb": """
CREATE TABLE vasily.ocen_vb21_dr4_nb AS
SELECT v.dr3_source_id, n.source_id, n.angular_distance, n.magnitude_difference, n.proper_motion_propagation,
       n.probable_match
FROM vasily.vb21_ocen_ids v JOIN gaia_dr4.dr3_neighbourhood n ON n.dr3_source_id = v.dr3_source_id""",
}

GS_COLS = ("astrometry_origin", "winning_source_id_astro", "unreliable_g_photometry", "g_photometry_origin",
           "colour_origin", "phot_g_n_obs", "phot_bp_n_obs", "phot_rp_n_obs", "phot_g_mean_flux",
           "phot_bp_mean_flux", "phot_rp_mean_flux", "phot_g_mean_flux_over_error", "phot_g_mean_mag",
           "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp", "phot_proc_flag", "radial_velocity_origin",
           "radial_velocity", "radial_velocity_error", "rv_nb_transits", "rv_invalid_reason",
           "rv_renormalised_gof", "rv_single_outlier_probability", "grvs_mag", "phot_variable_flag",
           "phot_variable_best_class", "ap_origin", "teff", "logg", "mh", "ebv")

QUERIES = {
    "ocen_dr4_agis": "SELECT a.*, " + ", ".join(f"g.{c} AS gs_{c}" if c == "astrometry_origin" else f"g.{c}"
                                                for c in GS_COLS)
    + "\nFROM vasily.ocen_dr4_asa_cone a LEFT JOIN vasily.ocen_dr4_cone g USING (source_id)"
      "\nWHERE a.astrometric_params = 95 AND a.pmra IS NOT NULL",
    "ocen_dr4_cf": "SELECT * FROM vasily.ocen_dr4_cone"
                   " WHERE astrometry_origin IN ('crowded_field_source', 'gaia_source_environment')",
    "ocen_dr4_g17": "SELECT source_id, ra, dec, r_deg, astrometry_origin, phot_g_mean_mag, bp_rp, pmra, pmdec,"
                    " pmra_error, pmdec_error, unreliable_astrometry, winning_source_id_astro"
                    " FROM vasily.ocen_dr4_cone WHERE phot_g_mean_mag < 17",
    "ocen_vb21_dr4_nb": "SELECT * FROM vasily.ocen_vb21_dr4_nb",
}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--only", nargs="*", default=None, help="subset of products to fetch")
    a = ap.parse_args(argv)
    import sqlutilpy as sqlutil

    OUT.mkdir(parents=True, exist_ok=True)
    for name, q in QUERIES.items():
        if a.only and name not in a.only:
            continue
        path = OUT / f"{name}.fits"
        if path.exists() and not a.overwrite:
            print(f"{path.name}: exists, skipped (--overwrite to refetch)")
            continue
        t0 = time.time()
        r = sqlutil.get(q, asDict=True, strLength=40, intNullVal=-9999, preamb="SET statement_timeout='900s'")
        dt = time.time() - t0
        t = Table(r)
        # NULL integers arrive as -9999 (sqlutilpy): record which columns can carry the sentinel
        t.meta["INTNULL"] = -9999
        t.write(path, overwrite=True)
        meta = {"product": name, "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                "query": q, "server_tables_sql": {k: v for k, v in CREATE_SQL.items() if k in q},
                "source": "WSDB gaia_dr4 (q3c; Koposov & Bartunov 2006)", "n_rows": len(t),
                "seconds": round(dt, 1), "int_null_sentinel": -9999, "string_null": "'None'",
                "centre_deg": [OCEN_RA, OCEN_DEC], "radius_deg": RADIUS_DEG,
                "command": " ".join(sys.argv)}
        (OUT / f"{name}.meta.json").write_text(json.dumps(meta, indent=1))
        print(f"{name}: {len(t)} rows, {dt:.0f} s, {path.stat().st_size / 1e6:.0f} MB", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
