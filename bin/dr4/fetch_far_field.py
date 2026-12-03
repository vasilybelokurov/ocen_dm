"""Fetch the far-field samples for the DR4 outer-member plan (docs/PLAN_2026-12-03_dr4_outer_members.md, v3 F1/P0).

Server tables (WSDB, schema ``vasily``), built 2026-12-03 with the SQL below (EXPLAINed: q3c bitmap scans + one hash
join; DR4 64 s, DR3 16 s):

* ``ocen_dr4_far`` -- 2,500,041 rows. gaia_dr4.all_source_astrometry (AGIS) in the 2.0-4.5 deg annulus with the
  Q_LOOSE superset applied on the server (astro_pipeline 3, 6p, quality_flag 0, not unreliable, ruwe < 1.2,
  ipd_frac_multi_peak <= 10, raw G < 21, PMs present), joined by source_id to gaia_source photometry
  (both sides materialised q3c cones, so a hash join, not per-row lookups). 36 rows have no gaia_source photometry.
  3.0-4.5 deg is the template; 2.0-3.0 deg is a test set only (tails densest there).
* ``ocen_dr3_far`` -- 1,386,945 rows. gaia_dr3.gaia_source in 3.0-4.5 deg with the production EDR3 template cuts
  (G < 20.5, ruwe < 1.4, astrometric_excess_noise < 1, mean PM error < 1.5; no parallax cut, as
  selection/field_template.py), for the like-for-like EDR3 part of P0.

Downloads (data/raw/gaia_dr4/, each with a .meta.json sidecar): ``ocen_dr4_far.fits`` (G < 20.5 using phot_g_mean_mag,
else raw_g_mean_mag), ``ocen_dr3_far.fits``.
Usage (WSDB access; ~10-20 min at 0.5 MB/s): PYTHONPATH=src python bin/dr4/fetch_far_field.py [--overwrite]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import datetime, timezone

from astropy.table import Table

from ocen_dm.cluster import OCEN_DEC as DEC, OCEN_RA as RA
from ocen_dm.paths import data_dir

OUT = data_dir() / "raw" / "gaia_dr4"

CREATE_SQL = {
    "ocen_dr4_far": f"""
CREATE TABLE vasily.ocen_dr4_far AS
WITH a AS MATERIALIZED (
  SELECT source_id, ra, dec, q3c_dist(ra, dec, {RA}, {DEC}) AS r_deg, ref_epoch,
         parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error,
         parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr, tentative_parallax_bias,
         astro_pipeline, astrometric_params, quality_flag, unreliable_astrometry,
         ruwe, ipd_frac_multi_peak, astrometric_excess_noise, raw_g_mean_mag
  FROM gaia_dr4.all_source_astrometry
  WHERE q3c_radial_query(ra, dec, {RA}, {DEC}, 4.5) AND q3c_dist(ra, dec, {RA}, {DEC}) > 2.0
    AND astro_pipeline = 3 AND astrometric_params = 95 AND quality_flag = 0 AND NOT unreliable_astrometry
    AND ruwe < 1.2 AND ipd_frac_multi_peak <= 10 AND raw_g_mean_mag < 21.0 AND pmra IS NOT NULL),
g AS MATERIALIZED (
  SELECT source_id, astrometry_origin, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp
  FROM gaia_dr4.gaia_source
  WHERE q3c_radial_query(ra, dec, {RA}, {DEC}, 4.5) AND q3c_dist(ra, dec, {RA}, {DEC}) > 1.99)
SELECT a.*, g.astrometry_origin AS gs_astrometry_origin, g.phot_g_mean_mag, g.phot_bp_mean_mag,
       g.phot_rp_mean_mag, g.bp_rp
FROM a LEFT JOIN g USING (source_id)""",
    "ocen_dr3_far": f"""
CREATE TABLE vasily.ocen_dr3_far AS
SELECT source_id, ra, dec, q3c_dist(ra, dec, {RA}, {DEC}) AS r_deg, pmra, pmdec, pmra_error, pmdec_error,
       pmra_pmdec_corr, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise,
       astrometric_params_solved
FROM gaia_dr3.gaia_source
WHERE q3c_radial_query(ra, dec, {RA}, {DEC}, 4.5) AND q3c_dist(ra, dec, {RA}, {DEC}) > 3.0
  AND pmra IS NOT NULL AND pmra <> 'NaN'::float8 AND phot_g_mean_mag < 20.5
  AND ruwe < 1.4 AND astrometric_excess_noise < 1.0 AND 0.5 * (pmra_error + pmdec_error) < 1.5""",
}

QUERIES = {
    "ocen_dr4_far": "SELECT * FROM vasily.ocen_dr4_far WHERE COALESCE(phot_g_mean_mag, raw_g_mean_mag) < 20.5",
    "ocen_dr3_far": "SELECT * FROM vasily.ocen_dr3_far",
}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--only", nargs="*", default=None)
    a = ap.parse_args(argv)
    import sqlutilpy as sqlutil

    OUT.mkdir(parents=True, exist_ok=True)
    for name, q in QUERIES.items():
        if a.only and name not in a.only:
            continue
        path = OUT / f"{name}.fits"
        if path.exists() and not a.overwrite:
            print(f"{path.name}: exists, skipped")
            continue
        t0 = time.time()
        r = sqlutil.get(q, asDict=True, strLength=40, intNullVal=-9999, preamb="SET statement_timeout='1800s'")
        dt = time.time() - t0
        t = Table(r)
        t.meta["INTNULL"] = -9999
        t.write(path, overwrite=True)
        meta = {"product": name, "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                "query": q, "server_table_sql": CREATE_SQL[name], "n_rows": len(t), "seconds": round(dt, 1),
                "source": "WSDB (q3c; Koposov & Bartunov 2006)", "int_null_sentinel": -9999,
                "string_null": "'None'", "centre_deg": [RA, DEC], "command": " ".join(sys.argv)}
        (OUT / f"{name}.meta.json").write_text(json.dumps(meta, indent=1))
        print(f"{name}: {len(t)} rows, {dt:.0f} s, {path.stat().st_size / 1e6:.0f} MB", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
