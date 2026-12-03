"""The DR4 ring module must reproduce the EDR3 product on EDR3 inputs, and fail loudly where
production falls back silently (plan v2 step 0, docs/PLAN_2026-12-03_dr4_members.md)."""

from __future__ import annotations

import numpy as np
import pytest
from astropy.table import Table

from ocen_dm.paths import processed_dir

PRODUCT = processed_dir() / "kinematics" / "ocen_pm_dispersion_edr3_ours.ecsv"
MEMBERS = processed_dir() / "tails" / "vasiliev2021_ocen_members.ecsv"
needs_data = pytest.mark.skipif(not (PRODUCT.exists() and MEMBERS.exists()), reason="EDR3 products missing")


def _edr3_inputs():
    from ocen_dm.cluster import OCEN_DISTANCE_KPC as D
    from ocen_dm.kinematics.outer_gaia import QUALITY_BIT, _composite_tracer
    from ocen_dm.kinematics.outer_profile import load_members
    from ocen_dm.kinematics.perspective import depth_dispersion
    from ocen_dm.kinematics.vb2021_replication import published_profile

    cat = Table.read(MEMBERS)
    base = load_members(exact=True, distance_kpc=D)
    rp, sp = published_profile()
    err = 0.5 * (base.err_r + base.err_t)
    keep = ((np.asarray(cat["quality_flag"], int) & QUALITY_BIT) > 0) & (err < 0.4 * np.interp(base.r_arcsec, rp, sp))
    tr = _composite_tracer(D)
    depth = lambda r: depth_dispersion(tr, r * D * 1e3 / 206264.806, float(np.hypot(*base.mu_sys)), D)
    return base, keep, depth


@needs_data
def test_reproduces_edr3_product_exactly():
    from ocen_dm.kinematics.outer_gaia import DEFAULT_EDGES
    from ocen_dm.kinematics.outer_gaia_dr4 import measure_rings
    from ocen_dm.selection.field_template import field_density_2d

    base, keep, depth = _edr3_inputs()
    t = measure_rings(base, keep, DEFAULT_EDGES, field_density_2d, depth)
    p = Table.read(PRODUCT)
    for c in ("n_stars", "sigma_pmr", "sigma_pmr_err", "sigma_pmt", "sigma_pmt_err",
              *[f"r_node{i}" for i in range(8)]):
        assert np.array_equal(np.asarray(t[c], float), np.asarray(p[c], float)), c


@needs_data
def test_unmatched_template_raises():
    from ocen_dm.kinematics.outer_gaia_dr4 import RingFitError, measure_rings
    from ocen_dm.selection.field_template import field_density_2d

    base, keep, depth = _edr3_inputs()
    # an impossible matching requirement forces the silent production fallback
    tmpl = lambda **kw: field_density_2d(min_template=10 ** 9, **kw)
    with pytest.raises(RingFitError, match="not selection-matched"):
        measure_rings(base, keep, np.array([1460.0, 1900.0]), tmpl, depth)


@needs_data
def test_too_few_stars_raises():
    from ocen_dm.kinematics.outer_gaia_dr4 import RingFitError, measure_rings
    from ocen_dm.selection.field_template import field_density_2d

    base, keep, depth = _edr3_inputs()
    with pytest.raises(RingFitError, match="only"):
        measure_rings(base, keep, np.array([0.0, 10.0]), field_density_2d, depth)


@needs_data
def test_outer_rings_blinded_without_freeze(tmp_path):
    from ocen_dm.kinematics.outer_gaia_dr4 import measure_rings
    from ocen_dm.selection.dr4_outer import FreezeError, config_hash
    from ocen_dm.selection.field_template import field_density_2d
    import json

    base, keep, depth = _edr3_inputs()
    edges = np.array([1900.0, 2400.0, 3000.0])
    with pytest.raises(FreezeError):
        measure_rings(base, keep, edges, field_density_2d, depth)
    cfg = {"a": 1}
    (tmp_path / "freeze.json").write_text(json.dumps({"config_hash": config_hash({"a": 2})}))
    with pytest.raises(FreezeError, match="hash"):
        measure_rings(base, keep, edges, field_density_2d, depth, freeze=(tmp_path / "freeze.json", cfg))
