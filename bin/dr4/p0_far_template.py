"""P0 of docs/PLAN_2026-12-03_dr4_outer_members.md (v3): do the existing outer PM dispersions move when the field
template comes from beyond the Jacobi radius?

Rounds 1-2 of the adversarial review found that the 1.0-1.6 deg template annulus carries cluster/tail stars at the
cluster's PM (Q_DR4, G < 20.5, within 1 mas/yr of the star-by-star systemic PM: 248, 162, 156, 138 per deg^2 at
1.0-1.3, 1.3-1.6, 1.6-1.8, 1.8-2.0 deg, against a flat 63-80 in an offset control window). This script changes ONLY
the template and reruns the same estimator (outer_gaia_dr4.measure_rings) on the same stars:

  EDR3 (production stars, selection, mu_sys, raw errors; template = gaia_dr3 with the production cuts)
    E_prod  1.0-1.6 deg template (= the stored product, reproduced exactly)
    E_far   3.0-4.5 deg template (vasily.ocen_dr3_far)
  DR4 (variant D of bin/dr4/dr4_rings.py: Q_DR4 stars, error ceiling, mu_sys from the bridge)
    D_prod  1.0-1.6 deg DR4 template (= results/dr4/rings_D.ecsv)
    D_far   3.0-4.5 deg DR4 template (vasily.ocen_dr4_far), Q_DR4 + the production template cuts
    D_far_m D_far with a bipolar tail mask (axis and half-width below), applied to the template only
    D_2to3  2.0-3.0 deg DR4 template (the plan's test set; tails densest) -- an indicator, not a candidate

Nothing stored is overwritten; outputs go to results/dr4/ext/ and plots/dr4_ext_p0.png.
Usage: PYTHONPATH=src python bin/dr4/p0_far_template.py
"""

from __future__ import annotations

import json
import subprocess
import sys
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
from ocen_dm.selection.field_template import field_density_2d

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from bridge_rings import dr4_template_table  # noqa: E402
from dr4_rings import ERR_FRAC, quality  # noqa: E402

RAW = data_dir() / "raw" / "gaia_dr4"
OUT = project_root() / "results" / "dr4" / "ext"
TMP = processed_dir() / "dr4"
#: tail axis (position angle, deg E of N) and mask half-width; axis from the round-1 excess sectors (PA 90-135 and
#: 270-315 deg at 1-2 deg), to be re-measured at 3-4.5 deg before the freeze (plan v3)
TAIL_PA, TAIL_HW = 112.5, 45.0


def position_angle(ra: np.ndarray, dec: np.ndarray) -> np.ndarray:
    x = (np.asarray(ra) - OCEN_RA) * np.cos(np.radians(OCEN_DEC)); y = np.asarray(dec) - OCEN_DEC
    return np.degrees(np.arctan2(x, y)) % 360.0


def tail_mask(t: Table) -> np.ndarray:
    """True where the star is OUTSIDE both tail sectors."""
    pa = position_angle(t["ra"], t["dec"])
    d = np.abs(((pa - TAIL_PA + 90.0) % 180.0) - 90.0)        # distance to the axis, either direction
    return d > TAIL_HW


def dr3_template_table(t: Table, mu_sys: tuple[float, float]) -> Table:
    """The production template columns (field_template.build_product) from the DR3 far annulus."""
    ra, dec = np.asarray(t["ra"], float), np.asarray(t["dec"], float)
    v_sys = systemic_velocity_vector(OCEN_RA, OCEN_DEC, mu_sys[0], mu_sys[1], OCEN_VSYS_KMS, D)
    ea, ed = systemic_pm_field(ra, dec, v_sys, D)
    x = (ra - OCEN_RA) * np.cos(np.radians(OCEN_DEC)) * 3600.0; y = (dec - OCEN_DEC) * 3600.0
    pme = 0.5 * (np.asarray(t["pmra_error"], float) + np.asarray(t["pmdec_error"], float))
    return Table({"r_arcsec": np.hypot(x, y), "sys_a": ea, "sys_d": ed, "mu_a": np.asarray(t["pmra"], float) - ea,
                  "mu_d": np.asarray(t["pmdec"], float) - ed, "pm_error": pme,
                  "g_mag": np.asarray(t["phot_g_mean_mag"], float)})


def tmpl_fn(table: Table, r_min_arcsec: float):
    return lambda **kw: field_density_2d(table=table, r_min_arcsec=r_min_arcsec, **kw)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    tr = _composite_tracer(D)
    rp, sp = published_profile()
    tabs, info = {}, {}

    # ---------------- EDR3
    cat = Table.read(processed_dir() / "tails" / "vasiliev2021_ocen_members.ecsv")
    base = load_members(exact=True, distance_kpc=D)
    err3 = 0.5 * (base.err_r + base.err_t)
    keep3 = ((np.asarray(cat["quality_flag"], int) & QUALITY_BIT) > 0) & (err3 < ERR_FRAC * np.interp(base.r_arcsec, rp, sp))
    depth3 = lambda r: depth_dispersion(tr, r * D * 1e3 / 206264.806, float(np.hypot(*base.mu_sys)), D)
    tabs["E_prod"] = measure_rings(base, keep3, DEFAULT_EDGES, field_density_2d, depth3)
    far3 = Table.read(RAW / "ocen_dr3_far.fits")
    t3 = dr3_template_table(far3, base.mu_sys)
    tabs["E_far"] = measure_rings(base, keep3, DEFAULT_EDGES, tmpl_fn(t3, 3.0 * 3600), depth3)
    info["E_far_n_template"] = len(t3)
    print("EDR3 done", flush=True)

    # ---------------- DR4 (variant D)
    bridge = json.loads((project_root() / "results" / "dr4" / "bridge_rings.json").read_text())
    mu4 = tuple(bridge["B"]["mu_sys"])
    depth4 = lambda r: depth_dispersion(tr, r * D * 1e3 / 206264.806, float(np.hypot(*mu4)), D)
    s4 = load_members(TMP / "members_D.ecsv", exact=True, distance_kpc=D, mu_sys=mu4)
    keep4 = 0.5 * (s4.err_r + s4.err_t) < ERR_FRAC * np.interp(s4.r_arcsec, rp, sp)
    tabs["D_prod"] = Table.read(project_root() / "results" / "dr4" / "rings_D.ecsv")
    far4 = Table.read(RAW / "ocen_dr4_far.fits")
    q = quality(far4, "dr4")
    r4 = np.asarray(far4["r_deg"], float)
    variants = {"D_far": q & (r4 >= 3.0), "D_far_m": q & (r4 >= 3.0) & tail_mask(far4), "D_2to3": q & (r4 < 3.0)}
    for k, m in variants.items():
        tt = dr4_template_table(far4[m], mu4, r_range=(2.0, 4.5))
        tabs[k] = measure_rings(s4, keep4, DEFAULT_EDGES, tmpl_fn(tt, 0.0), depth4)
        info[f"{k}_n_template"] = len(tt)
        print(k, "template", len(tt), flush=True)

    # check: D_prod recomputation identity is guaranteed by dr4_rings.py; E_prod must equal the stored product
    P = load_edr3_profile()
    info["E_prod_equals_stored"] = bool(np.array_equal(np.asarray(tabs["E_prod"]["sigma_pmr"]), np.asarray(P["sigma_pmr"])))

    res = {"info": info, "tail_pa": TAIL_PA, "tail_halfwidth": TAIL_HW}
    cols = ("r_median", "n_stars", "sigma_pmr", "sigma_pmr_err", "sigma_pmt", "sigma_pmt_err", "mean_pmt", "f_field",
            "n_cluster", "n_template")
    for k, t in tabs.items():
        res[k] = {c: np.asarray(t[c], float).round(5).tolist() for c in cols if c in t.colnames}
        if k != "D_prod":
            t.meta.update({"variant": k})
            t.write(OUT / f"p0_{k}.ecsv", format="ascii.ecsv", overwrite=True)
    res["meta"] = {"created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                   "git": subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                                         cwd=project_root()).stdout.strip()}
    (OUT / "p0.json").write_text(json.dumps(res, indent=1))

    def shift(a, b, c):
        return (np.asarray(tabs[b][c]) - np.asarray(tabs[a][c])) / np.asarray(tabs[a][c + "_err"])
    print("E_prod == stored:", info["E_prod_equals_stored"])
    print(f"{'ring':>10} " + " ".join(f"{k:>16}" for k in tabs))
    for i in range(len(DEFAULT_EDGES) - 1):
        rr = f"{DEFAULT_EDGES[i]:.0f}-{DEFAULT_EDGES[i+1]:.0f}"
        for c in ("sigma_pmr", "sigma_pmt"):
            row = [f"{tabs[k][c][i]:.3f}+-{tabs[k][c + '_err'][i]:.3f}" for k in tabs]
            print(f"{rr:>10} {c[-1].upper()} " + " ".join(f"{x:>16}" for x in row))
    print("shift / sigma_stat (far - prod):")
    for c in ("sigma_pmr", "sigma_pmt"):
        print(" E", c[-1].upper(), np.round(shift("E_prod", "E_far", c), 2))
        for k in ("D_far", "D_far_m", "D_2to3"):
            print(" ", k, c[-1].upper(), np.round(shift("D_prod", k, c), 2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
