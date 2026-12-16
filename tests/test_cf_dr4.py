"""Unit tests for ocen_dm.kinematics.cf_dr4 (plan docs/PLAN_2026-12-16_sif_cf_kinematics.md)."""

import numpy as np
from scipy.optimize import minimize

from ocen_dm.kinematics import cf_dr4 as cf


def test_app_c_sign():
    # V_nominal = V_CF + a G + b: at G = 18 pmra correction = -0.097*18 + 1.093 = -0.653
    assert np.isclose(cf.app_c(18.0, 0.0, "pmra"), -0.653)
    assert np.isclose(cf.app_c(18.0, -2.6, "pmdec"), -2.6 - 0.038 * 18 + 0.453)


def test_whitening_correlated_errors():
    rng = np.random.default_rng(1)
    n = 200_000
    ea, ed, rho = rng.uniform(0.2, 1.0, n), rng.uniform(0.2, 1.0, n), rng.uniform(-0.6, 0.6, n)
    s = 1.2
    za, zb = rng.standard_normal((2, n))
    da = s * ea * za
    dd = s * ed * (rho * za + np.sqrt(1 - rho ** 2) * zb)
    z1, z2 = cf.whitened(da, dd, ea, ed, rho, 0.0, 0.0, s=s)
    assert abs(np.std(z1) - 1) < 0.01 and abs(np.std(z2) - 1) < 0.01 and abs(np.corrcoef(z1, z2)[0, 1]) < 0.01


def test_error_model_recovery():
    """Synthetic CF - HST differences with s(G) known, crowding slope and a wing: recovered to ~1 %."""
    rng = np.random.default_rng(2)
    n = 100_000
    g = rng.uniform(16, 19.5, n); crowd = 10 ** rng.uniform(-3, 0.5, n)
    ea, ed, rho = rng.uniform(0.1, 1.0, n), rng.uniform(0.1, 1.0, n), rng.uniform(-0.4, 0.4, n)
    truth = cf.ErrorModel(np.array([1.30, 1.25, 1.20, 1.15, 1.10]), beta=0.03, fw=0.03, w=3.0)
    s = truth.scale(g, crowd)
    wing = rng.random(n) < truth.fw
    s = np.where(wing, s * truth.w, s)
    za, zb = rng.standard_normal((2, n))
    ha = hd = np.full(n, 0.05)
    da = s * ea * za + ha * rng.standard_normal(n)
    dd = s * ed * (rho * za + np.sqrt(1 - rho ** 2) * zb) + hd * rng.standard_normal(n)

    def nll(p):
        return -np.sum(cf.diff_loglike(cf.ErrorModel.from_vector(p, True, True), da, dd, ea, ed, rho, ha, hd, g, crowd))
    p0 = np.r_[np.log(np.full(5, 1.2)), 0.0, -3.0, np.log(2.0)]
    res = minimize(nll, p0, method="Nelder-Mead", options={"maxiter": 20000, "maxfev": 20000, "xatol": 1e-5, "fatol": 1e-4})
    res = minimize(nll, res.x, method="trust-constr", options={"gtol": 1e-6})
    m = cf.ErrorModel.from_vector(res.x, True, True)
    assert np.all(np.abs(m.s_nodes / truth.s_nodes - 1) < 0.02), m.s_nodes
    assert abs(m.beta - truth.beta) < 0.01 and abs(m.fw - truth.fw) < 0.01


def test_ring_loglike_recovers_dispersion_and_K():
    """One ring: sigma_R, sigma_T and the error amplitude K recovered with correlated, heteroscedastic errors."""
    rng = np.random.default_rng(3)
    n = 20_000
    phi = rng.uniform(0, 2 * np.pi, n); c, s = np.sin(phi), np.cos(phi)
    sr, st, K = 0.50, 0.45, 1.10
    ea, ed, rho = rng.uniform(0.1, 1.2, n), rng.uniform(0.1, 1.2, n), rng.uniform(-0.4, 0.4, n)
    vr, vt = sr * rng.standard_normal(n), st * rng.standard_normal(n)
    a = vr * c - vt * s; d = vr * s + vt * c
    za, zb = rng.standard_normal((2, n))
    a += K * ea * za; d += K * ed * (rho * za + np.sqrt(1 - rho ** 2) * zb)
    field = rng.random(n) < 0.03
    a[field] = rng.normal(3.0, 3.0, field.sum()); d[field] = rng.normal(6.0, 2.5, field.sum())
    rd = cf.RingData(a, d, c, s, ea ** 2, ed ** 2, rho * ea * ed, np.zeros(n), np.array([-0.43, -0.9]), a - 3.25, d - 6.7)
    rd.abs_a = a + (-3.25); rd.abs_d = d + (-6.7)
    p0 = np.array([0.45, 0.45, 0.0, 0.0, 0.0, 0.05, 0.0, 0.0, 1.0, 1.0, 0.0])
    f = lambda p: -cf.ring_loglike(p, rd, 0.0, 3.0)
    res = minimize(f, p0, method="Nelder-Mead", options={"maxiter": 40000, "maxfev": 40000, "xatol": 1e-6, "fatol": 1e-6})
    sr_f, st_f, K_f = res.x[0], res.x[1], np.exp(res.x[4])
    assert abs(sr_f - sr) < 0.02 and abs(st_f - st) < 0.02 and abs(K_f - K) < 0.02, (sr_f, st_f, K_f)
