"""field_density_2d optional weights: unit weights reproduce the unweighted density; weights shift it as expected."""

import numpy as np
from astropy.table import Table

from ocen_dm.selection.field_template import field_density_2d


def _table(n=20000, seed=1):
    rng = np.random.default_rng(seed)
    return Table({"r_arcsec": np.full(n, 4e4), "sys_a": np.zeros(n), "sys_d": np.zeros(n),
                  "mu_a": rng.normal(0, 2, n), "mu_d": rng.normal(0, 2, n),
                  "pm_error": np.full(n, 0.05), "g_mag": np.full(n, 18.0)})


def test_unit_weights_identical():
    t = _table(); f0 = field_density_2d(table=t, r_min_arcsec=0, min_template=10)
    t["weight"] = 1.0; f1 = field_density_2d(table=t, r_min_arcsec=0, min_template=10)
    x = np.linspace(-5, 5, 41)
    assert np.allclose(f0(x, x), f1(x, x), rtol=1e-12)


def test_weights_shift_density():
    t = _table()
    t["weight"] = np.where(t["mu_a"] > 0, 3.0, 1.0)   # up-weight positive mu_a
    f = field_density_2d(table=t, r_min_arcsec=0, min_template=10)
    assert f(np.array([2.0]), np.array([0.0]))[0] > 2.5 * f(np.array([-2.0]), np.array([0.0]))[0]
