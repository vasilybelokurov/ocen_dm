"""Recovery tests for the CF root-cause field-model fit (bin/dr4/rc_common.py)."""

import sys

import numpy as np

from ocen_dm.paths import project_root

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
import rc_common as rc  # noqa: E402


def _mock(n=20000, seed=1, truth=None, rmin=300, rmax=900):
    rng = np.random.default_rng(seed)
    r = np.sqrt(rng.uniform(rmin ** 2, rmax ** 2, n)); ph = rng.uniform(0, 2 * np.pi, n)
    x, y = r * np.sin(ph), r * np.cos(ph)
    ea = rng.uniform(0.05, 0.4, n); ed = rng.uniform(0.05, 0.4, n); rho = rng.uniform(-0.5, 0.5, n)
    terms = list(truth)
    A = rc.design(x, y, terms)
    v = np.einsum("nip,p->ni", A, np.array([truth[t] for t in terms]))
    L = np.zeros((n, 2, 2)); L[:, 0, 0] = ea; L[:, 1, 0] = rho * ed; L[:, 1, 1] = ed * np.sqrt(1 - rho ** 2)
    v = v + np.einsum("nij,nj->ni", L, rng.standard_normal((n, 2)))
    bad = rng.random(n) < 0.01
    v[bad] += rng.normal(0, 3, (bad.sum(), 2))
    return {"x": x, "y": y, "g": np.full(n, 18.0), "a": v[:, 0], "d": v[:, 1], "caa": ea ** 2, "cdd": ed ** 2,
            "cad": rho * ea * ed}


def test_recovers_vortex_and_affine():
    truth = {"off_a": -0.02, "off_d": 0.01, "vT": -0.04, "vR": 0.0, "rot": -0.02, "exp": 0.01, "sh1": 0.0,
             "sh2": -0.005}
    D = _mock(truth=truth)
    out = rc.fit_boot(D, list(truth), nboot=60)
    th, er = np.array(out["theta"]), np.array(out["err"])
    pull = (th - np.array(list(truth.values()))) / er
    assert np.all(np.abs(pull) < 4), dict(zip(truth, pull))
    assert er[2] < 0.02


def test_ring_vortex_ols_and_null():
    truth = {"off_a": 0.0, "off_d": 0.0, "vT": 0.0, "vR": 0.0}
    D = _mock(truth=truth, seed=3, rmin=460, rmax=600)
    for w in ("gls", "ols"):
        out = rc.fit_boot(D, list(truth), weight=w, nboot=60)
        assert abs(out["theta"][2]) < 4 * out["err"][2]


def test_mutual_match_unique():
    A = {"x": np.array([0.0, 0.05, 10.0]), "y": np.zeros(3)}
    B = {"x": np.array([0.01, 10.02]), "y": np.zeros(2)}
    ia, ib, sep, _ = rc.mutual_match(A, B, 0.15)
    assert list(ia) == [0, 2] and list(ib) == [0, 1]


def test_group_offsets_absorb_g_translation():
    """A G-dependent translation with a G-dependent footprint must not leak into vT when offsets are per G bin."""
    rng = np.random.default_rng(5)
    D = _mock(truth={"vT": 0.0}, seed=7, rmin=460, rmax=900)
    n = len(D["x"]); g = rng.uniform(15, 19.5, n)
    phi = np.arctan2(D["x"], D["y"])
    g = np.where((phi > 0) & (rng.random(n) < 0.5), g + 1.0, g)      # fainter stars on one side
    D["a"] = D["a"] + 0.05 * (g - 17); D["g"] = g
    grp = np.digitize(g, [16, 17, 18, 19])
    out = rc.fit_boot(D, ["vT", "vR"], groups=grp, ngroups=5, nboot=60)
    assert abs(out["theta"][0]) < 4 * out["err"][0]
