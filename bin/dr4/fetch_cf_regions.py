"""Fetch CF - standard DR4 (AGIS) matched pairs in five Gaia DR4 crowded-field cluster regions (47 Tuc, NGC 4372,
M4, M22, omega Cen as control): test M1 of docs/PLAN_2026-12-19_cf_rootcause_v3.md.

Server tables (WSDB, built 2026-12-19; cone CREATEs EXPLAINed: Bitmap Index Scans only; the pair join EXPLAINed:
Nested Loop with q3c index probes into vasily.cfreg_ag):
  vasily.cfreg_cf    CF sources within 0.25 deg of each cluster centre, frozen CF quality cut (cf_dr4.quality_mask)
                     except visibility_periods_used >= 10 for M4 and M22 (median 13 there: low ecliptic latitude)
  vasily.cfreg_ag    all_source_astrometry within 0.26 deg, AGIS 6p, quality_flag 0, reliable, RUWE<1.2, multi-peak<=10
  vasily.cfreg_pairs all pairs within 0.15"; mutual-nearest selection is done locally.
Centres: gc_catalog_full (Vasiliev & Baumgardt 2021). The SQL is stored in the .meta.json sidecar.

Output: data/raw/gaia_dr4/cfreg_pairs.fits (+ .meta.json).
Usage: PYTHONPATH=src python bin/dr4/fetch_cf_regions.py [--overwrite]
"""

from __future__ import annotations

import argparse
import json
import time
from datetime import datetime, timezone

import numpy as np
from astropy.table import Table

from ocen_dm.paths import data_dir

OUT = data_dir() / "raw" / "gaia_dr4"
CREATE_SQL = "SET statement_timeout='900s';\nCREATE TABLE vasily.cfreg_cf AS\nSELECT 'NGC 104'::text AS cluster, region_name, source_id, ra, dec, phot_g_mean_mag AS g, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr,\n  n_scans, scan_direction_strength_k2, scan_direction_mean_k2, astrometric_excess_noise\nFROM gaia_dr4.crowded_field_source WHERE q3c_radial_query(ra, dec, 6.02379, -72.08131, 0.25)\n  AND NOT is_spurious AND (astrometric_duplicate_source_id IS NULL OR astrometric_duplicate_source_id = 0)\n  AND astrometric_params = 95 AND visibility_periods_used >= 20\n  AND astrometric_n_good_obs_al >= 0.8 * astrometric_n_obs_al AND phot_g_mean_mag <= 19.5\n  AND sqrt(0.5 * (pmra_error ^ 2 + pmdec_error ^ 2)) <= 1.0\nUNION ALL\nSELECT 'NGC 4372'::text AS cluster, region_name, source_id, ra, dec, phot_g_mean_mag AS g, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr,\n  n_scans, scan_direction_strength_k2, scan_direction_mean_k2, astrometric_excess_noise\nFROM gaia_dr4.crowded_field_source WHERE q3c_radial_query(ra, dec, 186.4391, -72.65908, 0.25)\n  AND NOT is_spurious AND (astrometric_duplicate_source_id IS NULL OR astrometric_duplicate_source_id = 0)\n  AND astrometric_params = 95 AND visibility_periods_used >= 20\n  AND astrometric_n_good_obs_al >= 0.8 * astrometric_n_obs_al AND phot_g_mean_mag <= 19.5\n  AND sqrt(0.5 * (pmra_error ^ 2 + pmdec_error ^ 2)) <= 1.0\nUNION ALL\nSELECT 'NGC 6121'::text AS cluster, region_name, source_id, ra, dec, phot_g_mean_mag AS g, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr,\n  n_scans, scan_direction_strength_k2, scan_direction_mean_k2, astrometric_excess_noise\nFROM gaia_dr4.crowded_field_source WHERE q3c_radial_query(ra, dec, 245.89674, -26.52575, 0.25)\n  AND NOT is_spurious AND (astrometric_duplicate_source_id IS NULL OR astrometric_duplicate_source_id = 0)\n  AND astrometric_params = 95 AND visibility_periods_used >= 10\n  AND astrometric_n_good_obs_al >= 0.8 * astrometric_n_obs_al AND phot_g_mean_mag <= 19.5\n  AND sqrt(0.5 * (pmra_error ^ 2 + pmdec_error ^ 2)) <= 1.0\nUNION ALL\nSELECT 'NGC 6656'::text AS cluster, region_name, source_id, ra, dec, phot_g_mean_mag AS g, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr,\n  n_scans, scan_direction_strength_k2, scan_direction_mean_k2, astrometric_excess_noise\nFROM gaia_dr4.crowded_field_source WHERE q3c_radial_query(ra, dec, 279.09976, -23.90475, 0.25)\n  AND NOT is_spurious AND (astrometric_duplicate_source_id IS NULL OR astrometric_duplicate_source_id = 0)\n  AND astrometric_params = 95 AND visibility_periods_used >= 10\n  AND astrometric_n_good_obs_al >= 0.8 * astrometric_n_obs_al AND phot_g_mean_mag <= 19.5\n  AND sqrt(0.5 * (pmra_error ^ 2 + pmdec_error ^ 2)) <= 1.0\nUNION ALL\nSELECT 'NGC 5139'::text AS cluster, region_name, source_id, ra, dec, phot_g_mean_mag AS g, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr,\n  n_scans, scan_direction_strength_k2, scan_direction_mean_k2, astrometric_excess_noise\nFROM gaia_dr4.crowded_field_source WHERE q3c_radial_query(ra, dec, 201.69683333, -47.47956944, 0.25)\n  AND NOT is_spurious AND (astrometric_duplicate_source_id IS NULL OR astrometric_duplicate_source_id = 0)\n  AND astrometric_params = 95 AND visibility_periods_used >= 20\n  AND astrometric_n_good_obs_al >= 0.8 * astrometric_n_obs_al AND phot_g_mean_mag <= 19.5\n  AND sqrt(0.5 * (pmra_error ^ 2 + pmdec_error ^ 2)) <= 1.0;\nCREATE TABLE vasily.cfreg_ag AS\nSELECT 'NGC 104'::text AS cluster, source_id, ra, dec, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, ruwe, ipd_frac_multi_peak, raw_g_mean_mag\nFROM gaia_dr4.all_source_astrometry WHERE q3c_radial_query(ra, dec, 6.02379, -72.08131, 0.26)\n  AND astro_pipeline = 3 AND astrometric_params = 95 AND quality_flag = 0 AND NOT unreliable_astrometry\n  AND ruwe < 1.2 AND ipd_frac_multi_peak <= 10\nUNION ALL\nSELECT 'NGC 4372'::text AS cluster, source_id, ra, dec, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, ruwe, ipd_frac_multi_peak, raw_g_mean_mag\nFROM gaia_dr4.all_source_astrometry WHERE q3c_radial_query(ra, dec, 186.4391, -72.65908, 0.26)\n  AND astro_pipeline = 3 AND astrometric_params = 95 AND quality_flag = 0 AND NOT unreliable_astrometry\n  AND ruwe < 1.2 AND ipd_frac_multi_peak <= 10\nUNION ALL\nSELECT 'NGC 6121'::text AS cluster, source_id, ra, dec, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, ruwe, ipd_frac_multi_peak, raw_g_mean_mag\nFROM gaia_dr4.all_source_astrometry WHERE q3c_radial_query(ra, dec, 245.89674, -26.52575, 0.26)\n  AND astro_pipeline = 3 AND astrometric_params = 95 AND quality_flag = 0 AND NOT unreliable_astrometry\n  AND ruwe < 1.2 AND ipd_frac_multi_peak <= 10\nUNION ALL\nSELECT 'NGC 6656'::text AS cluster, source_id, ra, dec, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, ruwe, ipd_frac_multi_peak, raw_g_mean_mag\nFROM gaia_dr4.all_source_astrometry WHERE q3c_radial_query(ra, dec, 279.09976, -23.90475, 0.26)\n  AND astro_pipeline = 3 AND astrometric_params = 95 AND quality_flag = 0 AND NOT unreliable_astrometry\n  AND ruwe < 1.2 AND ipd_frac_multi_peak <= 10\nUNION ALL\nSELECT 'NGC 5139'::text AS cluster, source_id, ra, dec, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, ruwe, ipd_frac_multi_peak, raw_g_mean_mag\nFROM gaia_dr4.all_source_astrometry WHERE q3c_radial_query(ra, dec, 201.69683333, -47.47956944, 0.26)\n  AND astro_pipeline = 3 AND astrometric_params = 95 AND quality_flag = 0 AND NOT unreliable_astrometry\n  AND ruwe < 1.2 AND ipd_frac_multi_peak <= 10;\nCREATE INDEX ON vasily.cfreg_ag (q3c_ang2ipix(ra, dec));\nANALYZE vasily.cfreg_ag;\nANALYZE vasily.cfreg_cf;\n"
PAIR_SQL = "SET statement_timeout='600s';\nCREATE TABLE vasily.cfreg_pairs AS\nSELECT c.cluster, c.region_name, c.source_id AS cf_id, c.ra, c.dec, c.g, c.pmra AS cf_pmra, c.pmdec AS cf_pmdec,\n  c.pmra_error AS cf_ea, c.pmdec_error AS cf_ed, c.pmra_pmdec_corr AS cf_rho, c.n_scans, c.scan_direction_strength_k2,\n  c.scan_direction_mean_k2, c.astrometric_excess_noise,\n  a.source_id AS ag_id, a.ra AS ag_ra, a.dec AS ag_dec, a.pmra AS ag_pmra, a.pmdec AS ag_pmdec, a.pmra_error AS ag_ea,\n  a.pmdec_error AS ag_ed, a.pmra_pmdec_corr AS ag_rho, a.ruwe, a.ipd_frac_multi_peak, a.raw_g_mean_mag AS ag_g\nFROM vasily.cfreg_cf c JOIN vasily.cfreg_ag a ON q3c_join(c.ra, c.dec, a.ra, a.dec, 0.15 / 3600.);\n"
QUERY = "SELECT * FROM vasily.cfreg_pairs"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--explain", action="store_true")
    a = ap.parse_args(argv)
    import sqlutilpy as sqlutil
    if a.explain:
        for row in sqlutil.get("EXPLAIN " + QUERY, batched=False, preamb="SET statement_timeout='60s'")[0]:
            print(row)
        return 0
    path = OUT / "cfreg_pairs.fits"
    if path.exists() and not a.overwrite:
        print(f"{path} exists; --overwrite to refetch")
        return 0
    t0 = time.time()
    d = sqlutil.get(QUERY, asDict=True, intNullVal=-9999, preamb="SET statement_timeout='600s'")
    tab = Table({k: (np.asarray(v).astype(str) if np.asarray(v).dtype == object else v) for k, v in d.items()})
    tab.write(path, overwrite=True)
    meta = {"product": "cfreg_pairs", "created_utc": datetime.now(timezone.utc).isoformat(), "query": QUERY,
            "server_tables_sql": CREATE_SQL, "pair_sql": PAIR_SQL, "n_rows": len(tab),
            "seconds": round(time.time() - t0, 1), "int_null_sentinel": -9999,
            "source": "WSDB gaia_dr4 (q3c; Koposov & Bartunov 2006)", "command": "bin/dr4/fetch_cf_regions.py"}
    path.with_suffix(".meta.json").write_text(json.dumps(meta, indent=1))
    print(f"{len(tab)} rows -> {path} in {meta['seconds']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
