"""Fetch Gaia DR3 gaia_source within 900" of omega Cen: third catalogue for the CF root-cause tests
(docs/PLAN_2026-12-19_cf_rootcause_v2.md, T2).

Server table (WSDB, built 2026-12-19 from an EXPLAINed q3c cone, Bitmap Index Scans only):
    vasily.ocen_dr3_inner = gaia_dr3.gaia_source within 0.25 deg of the adopted centre, 179,141 rows.

Output: data/raw/gaia_dr4/ocen_dr3_inner.fits (+ .meta.json).
Usage: PYTHONPATH=src python bin/dr4/fetch_dr3_inner.py [--overwrite]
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
COLS = ("source_id, ra, dec, ref_epoch, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, parallax, "
        "parallax_error, phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak, astrometric_excess_noise, "
        "astrometric_params_solved, visibility_periods_used")
CREATE_SQL = (f"CREATE TABLE vasily.ocen_dr3_inner AS SELECT {COLS}, q3c_dist(ra, dec, {OCEN_RA}, {OCEN_DEC}) AS r_deg "
              f"FROM gaia_dr3.gaia_source WHERE q3c_radial_query(ra, dec, {OCEN_RA}, {OCEN_DEC}, 0.25)")
QUERY = "SELECT * FROM vasily.ocen_dr3_inner"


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
    path = OUT / "ocen_dr3_inner.fits"
    if path.exists() and not a.overwrite:
        print(f"{path} exists; --overwrite to refetch")
        return 0
    t0 = time.time()
    d = sqlutil.get(QUERY, asDict=True, intNullVal=-9999, preamb="SET statement_timeout='900s'")
    tab = Table({k: (np.asarray(v).astype(str) if np.asarray(v).dtype == object else v) for k, v in d.items()})
    tab.write(path, overwrite=True)
    meta = {"product": "ocen_dr3_inner", "created_utc": datetime.now(timezone.utc).isoformat(), "query": QUERY,
            "server_table_sql": CREATE_SQL, "n_rows": len(tab), "seconds": round(time.time() - t0, 1),
            "int_null_sentinel": -9999, "source": "WSDB gaia_dr3 (q3c; Koposov & Bartunov 2006)",
            "command": "bin/dr4/fetch_dr3_inner.py"}
    path.with_suffix(".meta.json").write_text(json.dumps(meta, indent=1))
    print(f"{len(tab)} rows -> {path} in {meta['seconds']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
