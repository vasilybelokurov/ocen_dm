"""Gaia DR4 outer proper-motion dispersions: the production ring estimator, release-agnostic.

Plan: docs/PLAN_2026-12-03_dr4_members.md (v2). The EDR3 product (:mod:`.outer_gaia`) is left
untouched; this module reuses its estimator (:func:`.outer_profile.dispersion_2d`) and radial
nodes, and differs only where the reviews of 2026-12-03 asked it to:

* it never writes an EDR3 path (outputs go to ``data/processed/dr4/`` and ``results/dr4/``);
* it **fails loudly** instead of falling back silently: a field template that could not be
  matched to the ring's selection, a fit sitting at the dispersion bound, a fit left at the
  multistart default (every start rejected), and a profile interval that does not bracket the
  best fit all raise :class:`RingFitError`;
* the mean motions and field fraction are stored for the error model that produced the
  dispersions (raw errors), not averaged across error models;
* there is no eta variant (VB21's density-dependent inflation is an EDR3 calibration built on
  their ``source_density`` column).

Membership is fitted inside each ring, exactly as in production: no membership catalogue gates
the stars entering the fit.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np
from astropy.table import Table

from .outer_gaia import R_NODES, _radial_nodes
from .outer_profile import MemberSample, dispersion_2d

__all__ = ["RingFitError", "RingSpec", "measure_rings", "SIGMA_MAX", "INJECTION", "PRODUCT_DR4",
           "build_dr4_profile", "load_dr4_profile"]

#: marker that a call fits injected (synthetic) stars; only injection code passes it (plan v3 blinding, N7)
INJECTION = object()

#: the adopted DR4 profile as a likelihood product, same schema as outer_gaia.PRODUCT (EDR3)
PRODUCT_DR4 = "ocen_pm_dispersion_dr4_ours"

#: the production default upper bound on a cluster dispersion (mas/yr), dispersion_2d(sigma_max=1.2)
SIGMA_MAX = 1.2


class RingFitError(RuntimeError):
    """A ring measurement that must not be published."""


@dataclass(frozen=True)
class RingSpec:
    lo: float
    hi: float


def _check(out: dict, ring: tuple[float, float], sigma_max: float) -> None:
    lo, hi = ring
    sr, st = out["sigma_r"], out["sigma_t"]
    if out["at_bound"]:
        raise RingFitError(f"ring {lo:.0f}-{hi:.0f}: dispersion at bound ({sr:.3f}, {st:.3f})")
    if np.isclose(sr, sigma_max / 3) and np.isclose(st, sigma_max / 3):
        raise RingFitError(f"ring {lo:.0f}-{hi:.0f}: every multistart rejected (default solution kept)")
    for c in ("r", "t"):
        s, e = out[f"sigma_{c}"], out[f"sigma_{c}_err"]
        if not (np.isfinite(s) and np.isfinite(e) and e > 0):
            raise RingFitError(f"ring {lo:.0f}-{hi:.0f}: sigma_{c} interval not finite/positive ({s}, {e})")


def measure_rings(sample: MemberSample, keep: np.ndarray, edges: np.ndarray,
                  template: Callable[..., Callable], depth_sd: Callable[[np.ndarray], np.ndarray],
                  min_stars: int = 25, sigma_max: float = SIGMA_MAX,
                  match_err: np.ndarray | None = None, freeze: tuple | None = None,
                  injection: object | None = None) -> Table:
    """Per-ring 2D mixture fits on ``sample[keep]``.

    Parameters
    ----------
    sample : MemberSample
        Stars with residual PMs (systemic field removed star by star) and error covariance.
    keep : bool array
        The selection (quality, error ceiling); frozen by the caller.
    edges : array
        Ring edges in arcsec.
    template : callable
        ``template(err_max=..., g_range=...)`` returning a field density in absolute PM with the
        attribute ``selection_matched``; an unmatched template raises.
    depth_sd : callable
        Radius in arcsec -> line-of-sight depth PM sd (mas/yr).
    match_err : array, optional
        Per-star errors used ONLY to set the template's error ceiling (default: the sample's own
        mean projected error, as in production). The EDR3 -> DR4 bridge passes the EDR3 errors so
        that swapping the astrometry leaves the field template unchanged.
    freeze : (path, config), optional
        Required for real data when any edge lies beyond 2400 arcsec: the freeze file must record the hash of
        ``config`` (selection.dr4_outer.require_freeze). Outer rings are blinded until then (plan v3).
    injection : object, optional
        Pass :data:`INJECTION` when fitting injected stars; it bypasses the freeze guard.
    """
    from ..selection.dr4_outer import FROZEN_EDGE_ARCSEC, FreezeError, require_freeze
    if float(np.max(edges)) > FROZEN_EDGE_ARCSEC and injection is not INJECTION:
        if freeze is None:
            raise FreezeError("rings beyond 2400 arcsec on real data need freeze=(path, config)")
        require_freeze(*freeze)
    err = 0.5 * (sample.err_r + sample.err_t)
    err_match = err if match_err is None else np.asarray(match_err, float)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = keep & (sample.r_arcsec >= lo) & (sample.r_arcsec < hi)
        n = int(m.sum())
        if n < min_stars:
            raise RingFitError(f"ring {lo:.0f}-{hi:.0f}: only {n} stars")
        gm = sample.g_mag[m]
        dens = template(err_max=float(np.max(err_match[m])), g_range=(float(np.min(gm)) - 0.5, float(np.max(gm)) + 0.5))
        if not getattr(dens, "selection_matched", False):
            raise RingFitError(f"ring {lo:.0f}-{hi:.0f}: field template not selection-matched "
                               f"({getattr(dens, 'n_matched', '?')} matched stars)")
        sd = depth_sd(sample.r_arcsec[m])
        out = dispersion_2d(sample, m, dens, depth_var=sd ** 2, field_at=sample.absolute_pm, sigma_max=sigma_max)
        _check(out, (lo, hi), sigma_max)
        nodes = _radial_nodes(sample.r_arcsec[m], out["p_member"])
        rows.append((lo, float(np.median(sample.r_arcsec[m])), hi, n,
                     float(out["sigma"]), float(out["sigma_err"]),
                     out["sigma_r"], out["sigma_r_err"], out["sigma_t"], out["sigma_t_err"],
                     out["mean_r"], out["mean_t"], 0.5 * (out["mean_r"] ** 2 + out["mean_t"] ** 2),
                     out["f"], out["n_cluster"], float(np.median(gm)), float(np.median(err[m])),
                     int(dens.n_template), *nodes))
    return Table(rows=rows, names=(
        "r_lower", "r_median", "r_upper", "n_stars", "sigma_pm", "sigma_pm_err",
        "sigma_pmr", "sigma_pmr_err", "sigma_pmt", "sigma_pmt_err", "mean_pmr", "mean_pmt", "streaming2",
        "f_field", "n_cluster", "median_g", "median_err", "n_template", *[f"r_node{i}" for i in range(R_NODES)]))


def build_dr4_profile(source=None):
    """Write the adopted DR4 profile (results/dr4/profile_dr4.ecsv, bin/dr4/adopt_profile.py) as the likelihood
    product ``data/processed/kinematics/ocen_pm_dispersion_dr4_ours.ecsv``.

    Same columns as the EDR3 product where they exist (sigma_pm*, mean_pm*, streaming2, f_field, n_stars,
    median_g, r_node0-7: membership-weighted, as EDR3 since 2026-11-16); raw catalogue errors only (no eta variant).
    Extra columns: beyond_0p95deg (rings beyond 0.95 deg, flagged by user decision D2) and inj_err_low (4500-5500":
    injection pull s.d. ~1.2-1.3, errors ~20 % low). Nothing is dropped here; loaders choose the radial range.
    """
    from datetime import datetime, timezone
    from pathlib import Path
    from ..paths import processed_dir, project_root
    src = Path(source) if source else project_root() / "results" / "dr4" / "profile_dr4.ecsv"
    t = Table.read(src)
    t.meta.update({"product": PRODUCT_DR4, "source_table": str(src.relative_to(project_root())) if src.is_relative_to(project_root()) else src.name,
                   "built_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                   "error_model": "raw (catalogue errors); no eta variant",
                   "note": "Adopted 2026-12-03 (JOURNAL). streaming2 = (mean_pmr^2 + mean_pmt^2)/2."})
    out = processed_dir() / "kinematics" / f"{PRODUCT_DR4}.ecsv"
    t.write(out, format="ascii.ecsv", overwrite=True)
    return out


def load_dr4_profile(path=None) -> Table:
    """The DR4 likelihood product; built from the adopted profile on first use."""
    from ..paths import processed_dir
    from pathlib import Path
    path = Path(path) if path else processed_dir() / "kinematics" / f"{PRODUCT_DR4}.ecsv"
    if not path.exists():
        return Table.read(build_dr4_profile())
    return Table.read(path)
