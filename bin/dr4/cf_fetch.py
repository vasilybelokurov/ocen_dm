"""Fetch Gaia DR4 crowded-field (SIF-CF) sources around omega Cen (docs/PLAN_2026-12-16_sif_cf_kinematics.md, A1).

Server table (WSDB, built 2026-12-16 from an EXPLAINed q3c cone, Bitmap Index Scans only, 2.8 s):
    vasily.ocen_cf_src = gaia_dr4.crowded_field_source within 0.25 deg (900") of the adopted centre, 677,515 rows,
    astrometry + correlations + fit statistics + scan-direction summaries + G photometry (no colours exist).
The CREATE statement is stored in the .meta.json sidecar.

Output: data/raw/gaia_dr4/ocen_cf_src.fits (+ .meta.json).
Usage: PYTHONPATH=src python bin/dr4/cf_fetch.py [--overwrite]
"""

from __future__ import annotations

import argparse
import json
import time
from datetime import datetime, timezone

import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DEC, OCEN_RA
from ocen_dm.paths import data_dir

OUT = data_dir() / "raw" / "gaia_dr4"
COLS = ("source_id, region_name, ref_epoch, astro_pipeline, is_spurious, matched, ra, ra_error, dec, dec_error, "
        "parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, ra_dec_corr, ra_parallax_corr, ra_pmra_corr, "
        "ra_pmdec_corr, dec_parallax_corr, dec_pmra_corr, dec_pmdec_corr, parallax_pmra_corr, parallax_pmdec_corr, "
        "pmra_pmdec_corr, n_scans, astrometric_n_obs_al, astrometric_n_good_obs_al, astrometric_gof_al, "
        "astrometric_chi2_al, astrometric_excess_noise, astrometric_params, pseudocolour, pseudocolour_error, "
        "astrometric_matched_transits, visibility_periods_used, astrometric_sigma5d_max, matched_transits, "
        "ipd_gof_harmonic_amplitude, scan_direction_strength_k1, scan_direction_strength_k2, "
        "scan_direction_strength_k3, scan_direction_strength_k4, scan_direction_mean_k1, scan_direction_mean_k2, "
        "scan_direction_mean_k3, scan_direction_mean_k4, astrometric_duplicate_source_id, astrometric_primary_flag, "
        "phot_g_n_obs, phot_g_mean_flux_over_error, phot_g_mean_mag")
CREATE_SQL = (f"CREATE TABLE vasily.ocen_cf_src AS SELECT {COLS}, q3c_dist(ra, dec, {OCEN_RA}, {OCEN_DEC}) AS r_deg "
              f"FROM gaia_dr4.crowded_field_source WHERE q3c_radial_query(ra, dec, {OCEN_RA}, {OCEN_DEC}, 0.25)")
QUERY = "SELECT * FROM vasily.ocen_cf_src"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--explain", action="store_true", help="print the query plan and exit")
    a = ap.parse_args(argv)
    import sqlutilpy as sqlutil
    if a.explain:
        for row in sqlutil.get("EXPLAIN " + QUERY, batched=False, preamb="SET statement_timeout='60s'")[0]:
            print(row)
        return 0
    path = OUT / "ocen_cf_src.fits"
    if path.exists() and not a.overwrite:
        print(f"{path} exists; --overwrite to refetch")
        return 0
    t0 = time.time()
    d = sqlutil.get(QUERY, asDict=True, intNullVal=-9999, preamb="SET statement_timeout='900s'")
    tab = Table({k: (np.asarray(v).astype(str) if np.asarray(v).dtype == object else v) for k, v in d.items()})
    tab.write(path, overwrite=True)
    meta = {"product": "ocen_cf_src", "created_utc": datetime.now(timezone.utc).isoformat(), "query": QUERY,
            "server_table_sql": CREATE_SQL, "n_rows": len(tab), "seconds": round(time.time() - t0, 1),
            "int_null_sentinel": -9999, "source": "WSDB gaia_dr4 (q3c; Koposov & Bartunov 2006)",
            "command": "bin/dr4/cf_fetch.py"}
    path.with_suffix(".meta.json").write_text(json.dumps(meta, indent=1))
    print(f"{len(tab)} rows -> {path} in {meta['seconds']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
