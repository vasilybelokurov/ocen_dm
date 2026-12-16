"""Gaia DR4 SIF crowded-field (CF) proper motions for omega Cen: loading, bias correction, HST matching,
an error model calibrated star by star against HST, and a per-ring dispersion likelihood.

Plan: docs/PLAN_2026-12-16_sif_cf_kinematics.md (v2 after the Fable and Codex reviews).

Conventions
-----------
* Positions: tangent-plane offsets (x east, y north) in arcsec from the adopted centre; ``phi`` is the position
  angle north through east, as in :class:`~ocen_dm.kinematics.outer_profile.MemberSample`.
* App. C of DPACP-204 (Gaia Collaboration, Mints, Weingrill et al. 2026, Table C.1):
  ``V_nominal = V_CF + a G + b``; for NGC 5139 the coefficients are in :data:`APP_C`. The sign was verified on the
  data: with the correction ADDED the CF cluster centre is flat in G (2026-12-15, JOURNAL).
* Error model: the true CF error covariance of star i is ``s_i^2 C_i`` with ``C_i`` the quoted 2x2 PM covariance,
  ``s_i = s(G_i) * exp(beta * (log10 rho_i - LOGRHO_REF))``; a fraction ``f_w`` of stars has an error ``w`` times
  wider (core + wing). The model is calibrated on CF - HST differences, where the cluster dispersion does not enter.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from ..cluster import OCEN_DEC, OCEN_RA

APP_C = {"pmra": (-0.097, 1.093), "pmdec": (-0.038, 0.453), "parallax": (-0.049, 0.473)}  # NGC 5139, Table C.1
HST_OFFSET = (-0.055, -0.105)        # arcsec, CF minus HST position: peak of the pair-offset histogram (2026-12-16)
G_NODES = np.array([16.0, 17.0, 18.0, 19.0, 19.5])
LOGRHO_REF = -1.0


def app_c(g: np.ndarray, value: np.ndarray, kind: str) -> np.ndarray:
    """Bias-corrected CF value on the nominal system: V_nominal = V_CF + a G + b."""
    a, b = APP_C[kind]
    return np.asarray(value, float) + a * np.asarray(g, float) + b


def tangent_xy(ra: np.ndarray, dec: np.ndarray, ra0: float = OCEN_RA, dec0: float = OCEN_DEC):
    """Gnomonic offsets (arcsec, x east, y north)."""
    ra, dec = np.radians(ra), np.radians(dec)
    a0, d0 = np.radians(ra0), np.radians(dec0)
    cosc = np.sin(d0) * np.sin(dec) + np.cos(d0) * np.cos(dec) * np.cos(ra - a0)
    x = np.cos(dec) * np.sin(ra - a0) / cosc
    y = (np.cos(d0) * np.sin(dec) - np.sin(d0) * np.cos(dec) * np.cos(ra - a0)) / cosc
    return np.degrees(x) * 3600.0, np.degrees(y) * 3600.0


def tangent_to_radec(x: np.ndarray, y: np.ndarray, ra0: float = OCEN_RA, dec0: float = OCEN_DEC):
    """Inverse of :func:`tangent_xy` (arcsec -> deg)."""
    xi, eta = np.radians(np.asarray(x, float) / 3600.0), np.radians(np.asarray(y, float) / 3600.0)
    a0, d0 = np.radians(ra0), np.radians(dec0)
    den = np.cos(d0) - eta * np.sin(d0)
    ra = a0 + np.arctan2(xi, den)
    dec = np.arctan2(np.sin(d0) + eta * np.cos(d0), np.hypot(xi, den))
    return np.degrees(ra) % 360.0, np.degrees(dec)


@dataclass
class CF:
    """CF stars (quality-selected) with corrected absolute PMs and quoted covariance."""
    source_id: np.ndarray
    x: np.ndarray
    y: np.ndarray
    g: np.ndarray
    pmra: np.ndarray
    pmdec: np.ndarray
    ea: np.ndarray
    ed: np.ndarray
    rho_ad: np.ndarray
    plx: np.ndarray
    eplx: np.ndarray
    crowd: np.ndarray        # neighbour flux within 1.0" over own flux (CF catalogue, all stars)
    pos_err: np.ndarray      # mas, max(ra_error, dec_error)

    @property
    def r(self) -> np.ndarray:
        return np.hypot(self.x, self.y)

    @property
    def phi(self) -> np.ndarray:
        return np.arctan2(self.x, self.y)

    def take(self, m) -> "CF":
        return CF(**{k: np.asarray(v)[m] for k, v in self.__dict__.items()})

    def __len__(self) -> int:
        return len(self.x)


QUALITY = {"vis_min": 20, "good_frac_min": 0.8, "g_max": 19.5, "err_max": 1.0}


def quality_mask(t) -> np.ndarray:
    """Frozen CF quality selection (plan v2 A5): not spurious, not a duplicate, 6p, >= 20 visibility periods,
    >= 80 % good AL observations, G <= 19.5, quoted 1D PM error <= 1.0 mas/yr. No dispersion is involved."""
    g = np.asarray(t["phot_g_mean_mag"], float)
    ea = np.asarray(t["pmra_error"], float); ed = np.asarray(t["pmdec_error"], float)
    dup = np.asarray(t["astrometric_duplicate_source_id"])
    nobs = np.asarray(t["astrometric_n_obs_al"], float); ngood = np.asarray(t["astrometric_n_good_obs_al"], float)
    spur = np.char.lower(np.asarray(t["is_spurious"]).astype(str)) == "true"
    return (~spur & ((dup == -9999) | (dup == 0)) & (np.asarray(t["astrometric_params"]).astype(int) == 95)
            & (np.asarray(t["visibility_periods_used"], float) >= QUALITY["vis_min"])
            & (ngood >= QUALITY["good_frac_min"] * nobs) & np.isfinite(g) & (g <= QUALITY["g_max"])
            & np.isfinite(ea) & np.isfinite(ed) & (np.sqrt(0.5 * (ea ** 2 + ed ** 2)) <= QUALITY["err_max"]))


def crowding(x: np.ndarray, y: np.ndarray, g: np.ndarray, xa: np.ndarray, ya: np.ndarray, ga: np.ndarray,
             radius: float = 1.0) -> np.ndarray:
    """Summed flux of all catalogue neighbours (xa, ya, ga) within ``radius`` arcsec over the star's own flux.
    The star itself (separation < 0.02") is excluded."""
    tree = cKDTree(np.column_stack([xa, ya]))
    fa = 10 ** (-0.4 * (np.asarray(ga, float) - 20.0))
    out = np.zeros(len(x))
    for i, nb in enumerate(tree.query_ball_point(np.column_stack([x, y]), radius)):
        nb = np.asarray(nb, int)
        if nb.size:
            sep = np.hypot(xa[nb] - x[i], ya[nb] - y[i])
            out[i] = fa[nb][sep > 0.02].sum()
    return out / 10 ** (-0.4 * (np.asarray(g, float) - 20.0))


def load_cf(t, all_t=None) -> CF:
    """Build :class:`CF` from the raw crowded_field_source table ``t`` (already quality-selected).
    ``all_t`` is the full CF table used for the crowding metric (defaults to ``t``)."""
    all_t = t if all_t is None else all_t
    g = np.asarray(t["phot_g_mean_mag"], float)
    x, y = tangent_xy(np.asarray(t["ra"], float), np.asarray(t["dec"], float))
    xa, ya = tangent_xy(np.asarray(all_t["ra"], float), np.asarray(all_t["dec"], float))
    ga = np.asarray(all_t["phot_g_mean_mag"], float)
    ok = np.isfinite(ga)
    return CF(source_id=np.asarray(t["source_id"], np.int64), x=x, y=y, g=g,
              pmra=app_c(g, t["pmra"], "pmra"), pmdec=app_c(g, t["pmdec"], "pmdec"),
              ea=np.asarray(t["pmra_error"], float), ed=np.asarray(t["pmdec_error"], float),
              rho_ad=np.nan_to_num(np.asarray(t["pmra_pmdec_corr"], float)),
              plx=app_c(g, t["parallax"], "parallax"), eplx=np.asarray(t["parallax_error"], float),
              crowd=crowding(x, y, g, xa[ok], ya[ok], ga[ok]),
              pos_err=np.maximum(np.asarray(t["ra_error"], float), np.asarray(t["dec_error"], float)))


def match_hst(x: np.ndarray, y: np.ndarray, hx: np.ndarray, hy: np.ndarray, radius: float = 0.04,
              offset: tuple[float, float] = HST_OFFSET) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Nearest HST star within ``radius`` arcsec after removing the CF - HST offset.
    Returns (cf_index, hst_index, separation)."""
    d, j = cKDTree(np.column_stack([hx, hy])).query(np.column_stack([x - offset[0], y - offset[1]]),
                                                    distance_upper_bound=radius)
    m = np.isfinite(d)
    return np.flatnonzero(m), j[m], d[m]


# ------------------------------------------------------------------ error model -------------------------------
@dataclass
class ErrorModel:
    """s_i = interp(G_i; G_NODES, s_nodes) * exp(beta (log10(crowd_i + 1e-3) - LOGRHO_REF)); wing fraction fw with
    width factor w (applied to the same scaled covariance)."""
    s_nodes: np.ndarray
    beta: float = 0.0
    fw: float = 0.0
    w: float = 3.0

    def scale(self, g: np.ndarray, crowd: np.ndarray) -> np.ndarray:
        s = np.interp(np.clip(g, G_NODES[0], G_NODES[-1]), G_NODES, self.s_nodes)
        return s * np.exp(self.beta * (np.log10(np.asarray(crowd, float) + 1e-3) - LOGRHO_REF))

    @staticmethod
    def from_vector(p: np.ndarray, with_beta: bool, with_wing: bool) -> "ErrorModel":
        p = np.asarray(p, float); n = len(G_NODES)
        s = np.exp(p[:n]); i = n
        beta = p[i] if with_beta else 0.0; i += with_beta
        if with_wing:
            fw = 1.0 / (1.0 + np.exp(-p[i])); w = 1.0 + np.exp(p[i + 1])
        else:
            fw, w = 0.0, 3.0
        return ErrorModel(s, float(beta), float(fw), float(w))


def _gauss2_logpdf(da, dd, caa, cdd, cad):
    det = caa * cdd - cad ** 2
    q = (cdd * da ** 2 - 2 * cad * da * dd + caa * dd ** 2) / det
    return -0.5 * q - np.log(2 * np.pi) - 0.5 * np.log(det)


def diff_loglike(model: ErrorModel, da, dd, ea, ed, rho, ha, hd, g, crowd, f_out=1e-3, out_sd=5.0) -> np.ndarray:
    """Per-star log-likelihood of CF - HST differences (mean field already removed): core + wing Gaussian with
    covariance s^2 C_CF (+ HST errors), plus a fixed broad outlier term for mismatches."""
    s2 = model.scale(g, crowd) ** 2
    caa0, cdd0, cad0 = s2 * ea ** 2, s2 * ed ** 2, s2 * rho * ea * ed
    lc = _gauss2_logpdf(da, dd, caa0 + ha ** 2, cdd0 + hd ** 2, cad0)
    terms = [np.log1p(-model.fw - f_out) + lc]
    if model.fw > 0:
        w2 = model.w ** 2
        terms.append(np.log(model.fw) + _gauss2_logpdf(da, dd, w2 * caa0 + ha ** 2, w2 * cdd0 + hd ** 2, w2 * cad0))
    terms.append(np.log(f_out) + _gauss2_logpdf(da, dd, out_sd ** 2, out_sd ** 2, 0.0))
    return np.logaddexp.reduce(np.vstack(terms), axis=0)


def whitened(da, dd, ea, ed, rho, ha, hd, s=1.0):
    """Differences whitened by the (scaled) CF + HST covariance: returns (z1, z2), each ~N(0,1) if the model holds.
    Uses the Cholesky factor, so correlated errors are handled exactly."""
    s2 = np.asarray(s, float) ** 2
    caa = s2 * ea ** 2 + ha ** 2; cdd = s2 * ed ** 2 + hd ** 2; cad = s2 * rho * ea * ed
    l11 = np.sqrt(caa); l21 = cad / l11; l22 = np.sqrt(np.maximum(cdd - l21 ** 2, 1e-30))
    z1 = da / l11
    z2 = (dd - l21 * z1) / l22
    return z1, z2


def robust_width(z: np.ndarray) -> float:
    z = np.asarray(z, float); z = z[np.isfinite(z)]
    return float(1.4826 * np.median(np.abs(z - np.median(z))))


# ------------------------------------------------------------------ ring likelihood ---------------------------
@dataclass
class RingData:
    """Residual PMs (systemic field removed) of the stars in one ring, plus their absolute PMs for the field."""
    a: np.ndarray        # residual pmra* (mas/yr)
    d: np.ndarray
    cos_p: np.ndarray    # radial unit vector components in (alpha*, delta)
    sin_p: np.ndarray
    caa: np.ndarray      # error covariance (already scaled by the calibrated error model, without ring amplitude K)
    cdd: np.ndarray
    cad: np.ndarray
    depth_var: np.ndarray
    mu_hat: np.ndarray   # unit vector of the systemic PM (depth term direction)
    abs_a: np.ndarray
    abs_d: np.ndarray


PARAMS = ("sigma_r", "sigma_t", "mean_r", "mean_t", "logK", "f_field", "fa", "fd", "log_sfa", "log_sfd", "t_rho",
          "off_a", "off_d")


def ring_loglike(p: np.ndarray, rd: RingData, fw: float, w: float, p2: float = 0.0, fix_K: bool = False) -> float:
    """Total log-likelihood of one ring.

    Cluster: 2-D Gaussian with covariance R diag(sigma_R^2, sigma_T^2) R^T + depth + K^2 (core / wing) error
    covariance + p2 * I (calibrated residual spatial-bias variance). Field: 2-D Gaussian in ABSOLUTE PM with free
    mean and covariance, convolved with the same error covariance. ``off_a, off_d`` (optional 12th/13th entries):
    a constant offset of the cluster PM (CF frame vs the adopted systemic motion), so that it is not read as
    dispersion.
    """
    sr, st, mr, mt, logK, f, fa, fd, lsa, lsd, trho = p[:11]
    oa, od = (p[11], p[12]) if len(p) > 11 else (0.0, 0.0)
    if sr <= 0 or st <= 0 or not (0.0 <= f < 0.5) or abs(trho) > 3:
        return -np.inf
    K2 = 1.0 if fix_K else np.exp(2 * logK)
    c, s = rd.cos_p, rd.sin_p
    dv, mh = rd.depth_var, rd.mu_hat
    caa_c = sr ** 2 * c ** 2 + st ** 2 * s ** 2 + dv * mh[0] ** 2 + p2
    cdd_c = sr ** 2 * s ** 2 + st ** 2 * c ** 2 + dv * mh[1] ** 2 + p2
    cad_c = (sr ** 2 - st ** 2) * c * s + dv * mh[0] * mh[1]
    ma = mr * c - mt * s + oa; md = mr * s + mt * c + od
    da, dd = rd.a - ma, rd.d - md
    out = []
    for frac, fac in ((1.0 - fw, 1.0), (fw, w ** 2)):
        if frac <= 0:
            continue
        e = K2 * fac
        out.append(np.log(frac) + _gauss2_logpdf(da, dd, caa_c + e * rd.caa, cdd_c + e * rd.cdd, cad_c + e * rd.cad))
    lclu = np.logaddexp.reduce(np.vstack(out), axis=0)
    sfa, sfd = np.exp(lsa), np.exp(lsd); rf = np.tanh(trho)
    lf = _gauss2_logpdf(rd.abs_a - fa, rd.abs_d - fd, sfa ** 2 + K2 * rd.caa, sfd ** 2 + K2 * rd.cdd,
                        rf * sfa * sfd + K2 * rd.cad)
    return float(np.sum(np.logaddexp(np.log1p(-f) + lclu, np.log(max(f, 1e-300)) + lf)))
