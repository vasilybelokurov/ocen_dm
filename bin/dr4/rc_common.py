"""Shared machinery for the CF root-cause tests (docs/PLAN_2026-12-19_cf_rootcause_v2.md).

Catalogues (all on tangent-plane offsets x east, y north in arcsec about the adopted centre, epoch 2017.5):
  CF    crowded_field_source, frozen quality cut, App. C corrected (cache of cf_calibrate.build_sample)
  AGIS  standard DR4 (all_source_astrometry), Q_DR4 ("strict") or "loose" cut of dr4_rings.quality
  DR3   gaia_dr3.gaia_source within 900", positions propagated 2016.0 -> 2017.5 with their own PMs (5p/6p only)
  HST   oMEGACat II/VI, pmra/pmdec_corrected (relative, local means removed)

Matching: unique MUTUAL nearest neighbours within a radius (after a fixed offset for HST).
Fits: difference vectors d_i = A_i theta + e_i with full 2x2 covariances C_i (summed over both catalogues); GLS
(weights C_i^-1, optionally inflated by a common free scale so chi2/dof = 1; this changes no estimate), or OLS
(identity weights); robust option: iterative 4-sigma clip on whitened residuals. Errors: spatial block bootstrap
(square blocks, resampled with replacement), never the formal covariance.

Model terms (columns of A_i; every term is a 2-vector field in (mu_alpha*, mu_delta)):
  off_a, off_d   constant offset
  vT, vR         constant-amplitude tangential / radial field: unit vectors e_T = (-cos phi, sin phi) ... see below
  rot, exp       solid rotation / isotropic expansion, amplitude quoted at r = 600": (-y, x)/600, (x, y)/600
  sh1, sh2       shears at 600": (x, -y)/600, (y, x)/600
  c2T, s2T       m = 2 azimuthal modulation of the tangential field: cos 2phi e_T, sin 2phi e_T
Sign convention as cf_rotation.rt: phi = atan2(x, y) (PA north through east), R = a sin phi + d cos phi,
T = -a cos phi + d sin phi, so e_R = (sin phi, cos phi) and e_T = (-cos phi, sin phi). The cluster rotates with
mean_T < 0 in this convention.
"""

from __future__ import annotations

import numpy as np
from astropy.table import Table
from scipy.spatial import cKDTree

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as DIST, OCEN_RA, OCEN_VSYS_KMS
from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.kinematics.perspective import systemic_pm_field, systemic_velocity_vector
from ocen_dm.paths import data_dir, processed_dir, raw_dir

import json
from ocen_dm.paths import project_root

MU_SYS = tuple(json.loads((project_root() / "results" / "dr4" / "bridge_rings.json").read_text())["B"]["mu_sys"])
RAW = data_dir() / "raw" / "gaia_dr4"


def systemic(x, y):
    """Systemic PM field incl. perspective at tangent-plane positions (mas/yr)."""
    ra, dec = cf.tangent_to_radec(x, y)
    v0 = systemic_velocity_vector(OCEN_RA, OCEN_DEC, MU_SYS[0], MU_SYS[1], OCEN_VSYS_KMS, DIST)
    return systemic_pm_field(ra, dec, v0, DIST)


def _cat(x, y, g, a, d, ea, ed, rho, **extra):
    out = {"x": np.asarray(x, float), "y": np.asarray(y, float), "g": np.asarray(g, float),
           "a": np.asarray(a, float), "d": np.asarray(d, float), "ea": np.asarray(ea, float),
           "ed": np.asarray(ed, float), "rho": np.nan_to_num(np.asarray(rho, float))}
    out.update({k: np.asarray(v) for k, v in extra.items()})
    return out


def load_cf(extra_cols=("scan_direction_strength_k1", "scan_direction_strength_k2", "scan_direction_strength_k4",
                        "scan_direction_mean_k1", "scan_direction_mean_k2", "n_scans", "astrometric_gof_al",
                        "astrometric_excess_noise", "pseudocolour", "visibility_periods_used")):
    S = dict(np.load(processed_dir() / "dr4" / "cf_sample.npz"))
    t = Table.read(RAW / "ocen_cf_src.fits")
    idx = {int(s): i for i, s in enumerate(np.asarray(t["source_id"], np.int64))}
    j = np.array([idx[int(s)] for s in S["source_id"]])
    ex = {c: np.asarray(t[c], float)[j] for c in extra_cols}
    return _cat(S["x"], S["y"], S["g"], S["pmra"], S["pmdec"], S["ea"], S["ed"], S["rho_ad"],
                source_id=S["source_id"], crowd=S["crowd"], in_agis=S["in_agis"], **ex)


def load_agis(kind="dr4", rmax_deg=0.26):
    import sys
    sys.path.insert(0, str(project_root() / "bin" / "dr4"))
    from dr4_rings import quality, g_mag
    t = Table.read(RAW / "ocen_dr4_agis.fits")
    t = t[(np.asarray(t["r_deg"], float) < rmax_deg) & quality(t, kind)]
    x, y = cf.tangent_xy(np.asarray(t["ra"], float), np.asarray(t["dec"], float))
    return _cat(x, y, g_mag(t), t["pmra"], t["pmdec"], t["pmra_error"], t["pmdec_error"], t["pmra_pmdec_corr"],
                source_id=np.asarray(t["source_id"], np.int64), bp_rp=np.asarray(t["bp_rp"], float),
                ruwe=np.asarray(t["ruwe"], float))


def load_dr3(ruwe_max=1.4):
    t = Table.read(RAW / "ocen_dr3_inner.fits")
    ok = (np.asarray(t["astrometric_params_solved"]) >= 31) & np.isfinite(np.asarray(t["pmra"], float)) \
        & (np.asarray(t["ruwe"], float) < ruwe_max)
    t = t[ok]
    dt = 2017.5 - np.asarray(t["ref_epoch"], float)
    dec = np.asarray(t["dec"], float)
    ra = np.asarray(t["ra"], float) + np.asarray(t["pmra"], float) * dt / 3.6e6 / np.cos(np.radians(dec))
    dec = dec + np.asarray(t["pmdec"], float) * dt / 3.6e6
    x, y = cf.tangent_xy(ra, dec)
    return _cat(x, y, t["phot_g_mean_mag"], t["pmra"], t["pmdec"], t["pmra_error"], t["pmdec_error"],
                t["pmra_pmdec_corr"], source_id=np.asarray(t["source_id"], np.int64),
                bp_rp=np.asarray(t["bp_rp"], float), ruwe=np.asarray(t["ruwe"], float))


def load_hst(hq=True):
    h = Table.read(raw_dir() / "omegacat_vi_kinematics" / "catalog_and_selections.fits")
    ok = np.isfinite(np.asarray(h["pmra_corrected"], float)) & np.isfinite(np.asarray(h["RA"], float))
    if hq:
        ok &= np.asarray(h["selection_hq_astrometry"], float) > 0
    h = h[ok]
    x, y = cf.tangent_xy(np.asarray(h["RA"], float), np.asarray(h["DEC"], float))
    return _cat(x + cf.HST_OFFSET[0], y + cf.HST_OFFSET[1], h["f625w"], h["pmra_corrected"], h["pmdec_corrected"],
                h["pmra_corrected_err"], h["pmdec_corrected_err"], np.zeros(len(h)),
                f814w=np.asarray(h["f814w"], float), member=np.asarray(h["selection_hq_astrometry_and_membership"],
                                                                       float) > 0)


def mutual_match(A, B, radius):
    """Unique mutual nearest neighbours within radius (arcsec). Returns (ia, ib, sep, sep2_a) where sep2_a is the
    distance from A's star to its SECOND nearest B star (isolation diagnostic)."""
    tb = cKDTree(np.column_stack([B["x"], B["y"]]))
    ta = cKDTree(np.column_stack([A["x"], A["y"]]))
    d_ab, j_ab = tb.query(np.column_stack([A["x"], A["y"]]), k=2)
    d_ba, j_ba = ta.query(np.column_stack([B["x"], B["y"]]), k=1)
    ia = np.flatnonzero(d_ab[:, 0] < radius)
    ib = j_ab[ia, 0]
    mut = j_ba[ib] == ia
    ia, ib = ia[mut], ib[mut]
    return ia, ib, d_ab[ia, 0], d_ab[ia, 1]


def take(C, i):
    return {k: v[i] for k, v in C.items()}


def diff(A, B, ia, ib, sub_sys_A=False):
    """Difference A - B on matched pairs; positions/G from A. Covariances summed. sub_sys_A: subtract the systemic
    field (with perspective) from A (for Gaia - HST, where HST has no mean field)."""
    a = A["a"][ia] - B["a"][ib]; d = A["d"][ia] - B["d"][ib]
    if sub_sys_A:
        fa, fd = systemic(A["x"][ia], A["y"][ia]); a = a - fa; d = d - fd
    caa = A["ea"][ia] ** 2 + B["ea"][ib] ** 2
    cdd = A["ed"][ia] ** 2 + B["ed"][ib] ** 2
    cad = A["rho"][ia] * A["ea"][ia] * A["ed"][ia] + B["rho"][ib] * B["ea"][ib] * B["ed"][ib]
    return {"x": A["x"][ia], "y": A["y"][ia], "g": A["g"][ia], "a": a, "d": d, "caa": caa, "cdd": cdd, "cad": cad}


# ----------------------------------------------------------------- linear field model -----------------------------
def design(x, y, terms):
    """Return A with shape (n, 2, p): column k is the 2-vector field of term k at each star."""
    r = np.hypot(x, y); phi = np.arctan2(x, y)
    eT = np.stack([-np.cos(phi), np.sin(phi)], 1); eR = np.stack([np.sin(phi), np.cos(phi)], 1)
    one = np.ones_like(x); zero = np.zeros_like(x)
    f = {"off_a": np.stack([one, zero], 1), "off_d": np.stack([zero, one], 1), "vT": eT, "vR": eR,
         "rot": np.stack([-y, x], 1) / 600.0, "exp": np.stack([x, y], 1) / 600.0,
         "sh1": np.stack([x, -y], 1) / 600.0, "sh2": np.stack([y, x], 1) / 600.0,
         "c2T": np.cos(2 * phi)[:, None] * eT, "s2T": np.sin(2 * phi)[:, None] * eT,
         "c1T": np.cos(phi)[:, None] * eT, "s1T": np.sin(phi)[:, None] * eT}
    if not terms:
        return np.zeros((len(x), 2, 0))
    return np.stack([f[t] for t in terms], 2)


def _winv(D, weight):
    if weight == "ols":
        n = len(D["a"]); return np.ones(n), np.zeros(n), np.ones(n)
    det = D["caa"] * D["cdd"] - D["cad"] ** 2
    return D["cdd"] / det, -D["cad"] / det, D["caa"] / det


def design_g(x, y, terms, groups=None, ngroups=0):
    """design() plus, if groups is given, a separate (off_a, off_d) pair per group (group indices 0..ngroups-1);
    'off_a'/'off_d' must then not be in terms. Group columns are appended after the terms."""
    A = design(x, y, terms)
    if groups is None:
        return A
    G = np.zeros((len(x), 2, 2 * ngroups))
    G[np.arange(len(x)), 0, 2 * groups] = 1.0
    G[np.arange(len(x)), 1, 2 * groups + 1] = 1.0
    return np.concatenate([A, G], 2)


def gls(D, terms, weight="gls", clip=4.0, idx=None, niter=5, groups=None, ngroups=0):
    """Fit; returns (theta, keep_mask). Clipping uses whitened residuals scaled by their robust width.
    groups (per star, full length): per-group offsets (see design_g)."""
    idx = np.arange(len(D["a"])) if idx is None else idx
    A = design_g(D["x"][idx], D["y"][idx], terms, None if groups is None else groups[idx], ngroups)
    v = np.stack([D["a"][idx], D["d"][idx]], 1)
    w11, w12, w22 = (q[idx] for q in _winv(D, weight))
    keep = np.isfinite(v).all(1)
    th = np.zeros(A.shape[2])
    for _ in range(niter):
        Ak, vk = A[keep], v[keep]
        W = np.stack([np.stack([w11[keep], w12[keep]], 1), np.stack([w12[keep], w22[keep]], 1)], 1)  # n,2,2
        WA = np.einsum("nij,njk->nik", W, Ak)
        M = np.einsum("nip,niq->pq", Ak, WA)
        b = np.einsum("nip,ni->p", WA, vk)
        th = np.linalg.lstsq(M, b, rcond=None)[0]   # lstsq: a group absent from a resample is harmless
        if clip is None:
            break
        res = v - np.einsum("nip,p->ni", A, th)
        chi = np.sqrt(np.maximum(w11 * res[:, 0] ** 2 + 2 * w12 * res[:, 0] * res[:, 1] + w22 * res[:, 1] ** 2, 0))
        s = np.median(chi[keep]) / np.sqrt(2 * np.log(2.0))   # chi of a 2D Gaussian is Rayleigh: median sqrt(2 ln 2)
        new = np.isfinite(chi) & (chi / s < clip)
        if np.array_equal(new, keep):
            break
        keep = new
    return th, keep


def block_ids(x, y, size=60.0):
    return np.floor(x / size).astype(np.int64) * 100000 + np.floor(y / size).astype(np.int64)


def fit_boot(D, terms, sel=None, weight="gls", clip=4.0, nboot=200, block=60.0, seed=0, groups=None, ngroups=0):
    """Point estimate + spatial block-bootstrap errors. sel: boolean mask of stars to use. Only the named terms are
    returned (group offsets are nuisances)."""
    sel = np.ones(len(D["a"]), bool) if sel is None else sel
    idx0 = np.flatnonzero(sel)
    nt = len(terms)
    th, keep = gls(D, terms, weight, clip, idx0, groups=groups, ngroups=ngroups)
    b = block_ids(D["x"][idx0], D["y"][idx0], block)
    ub, inv = np.unique(b, return_inverse=True)
    members = [idx0[inv == k] for k in range(len(ub))]
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(nboot):
        pick = rng.integers(0, len(ub), len(ub))
        ii = np.concatenate([members[k] for k in pick])
        try:
            bs.append(gls(D, terms, weight, clip, ii, groups=groups, ngroups=ngroups)[0][:nt])
        except np.linalg.LinAlgError:
            continue
    bs = np.array(bs)
    th = th[:nt]
    return {"terms": list(terms), "theta": th.tolist(), "err": bs.std(0, ddof=1).tolist(), "n": int(sel.sum()),
            "n_kept": int(keep.sum()), "n_blocks": int(len(ub)), "weight": weight, "clip": clip}
