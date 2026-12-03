"""Velocity-blind tools for the DR4 outer-member plan (docs/PLAN_2026-12-03_dr4_outer_members.md, v3).

Nothing here looks at proper motions except :func:`pm_offset`, which is used only for COUNTS in fixed windows
(tail axis, cleanliness, control windows) -- never for a dispersion. The freeze guard (:func:`require_freeze`) is
called by the fitting code before any ring beyond ``FROZEN_EDGE_ARCSEC`` is fitted on real data.

Conventions
-----------
* Position angle PA in degrees east of north about the adopted centre (``ocen_dm.cluster``).
* Galactic offsets (dl* = dl cos b, db) in degrees relative to the centre; at omega Cen Galactic north lies at
  PA 351.9 deg, so lines of constant latitude run at PA ~82 / 262 deg.
* Dereddening: E(B-V) = 0.86 x SFD (Schlafly & Finkbeiner 2011, https://arxiv.org/abs/1103.4949 [ApJ 737, 103]),
  colour-dependent Gaia coefficients from Zhang & Yuan (2023, ApJS 264, 14, https://arxiv.org/abs/2210.15918) via the
  ``extinction_coefficient`` package ('func' mode, observed BP-RP). UNVERIFIED: whether their coefficients are defined
  per SFD or per SF11 E(B-V); the choice changes the dereddening amplitude by 14 %, i.e. <= 0.02 mag in BP-RP across
  the SFD range of the 4.5 deg field (0.09-0.28), and is absorbed by the window's reddening term.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from ..cluster import OCEN_DEC, OCEN_RA

__all__ = ["position_angle", "axis_distance", "galactic_offsets", "deredden", "pm_offset", "config_hash",
           "require_freeze", "FreezeError", "FROZEN_EDGE_ARCSEC", "SF11_SCALE"]

SF11_SCALE = 0.86
#: rings with an outer edge beyond this radius may be fitted on real data only after the freeze
FROZEN_EDGE_ARCSEC = 2400.0 + 1e-6


class FreezeError(RuntimeError):
    """An outer ring was about to be fitted on real data without a valid freeze."""


def position_angle(ra, dec) -> np.ndarray:
    x = (np.asarray(ra, float) - OCEN_RA) * np.cos(np.radians(OCEN_DEC))
    y = np.asarray(dec, float) - OCEN_DEC
    return np.degrees(np.arctan2(x, y)) % 360.0


def axis_distance(pa, axis_pa: float) -> np.ndarray:
    """Angular distance (0-90 deg) of PA from a bipolar axis."""
    return np.abs(((np.asarray(pa, float) - axis_pa + 90.0) % 180.0) - 90.0)


def galactic_offsets(ra, dec) -> tuple[np.ndarray, np.ndarray]:
    """(dl cos b, db) in degrees relative to the cluster centre."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    c0 = SkyCoord(OCEN_RA * u.deg, OCEN_DEC * u.deg).galactic
    c = SkyCoord(np.asarray(ra) * u.deg, np.asarray(dec) * u.deg).galactic
    dl = ((c.l.deg - c0.l.deg + 180.0) % 360.0) - 180.0
    return dl * np.cos(np.radians(c.b.deg)), c.b.deg - c0.b.deg


def deredden(ra, dec, g, bp_rp) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(G0, (BP-RP)0, E(B-V)_SF11). Stars without BP-RP get NaN colours."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from dustmaps.sfd import SFDQuery
    from extinction_coefficient import extinction_coefficient

    ebv = SF11_SCALE * SFDQuery()(SkyCoord(np.asarray(ra) * u.deg, np.asarray(dec) * u.deg))
    c = np.asarray(bp_rp, float)
    ok = np.isfinite(c)
    rg = np.full(len(c), np.nan); rc = np.full(len(c), np.nan)
    # the package takes lists (it compares inputs with []): tabulate on an (E(B-V), BP-RP) grid and interpolate
    from scipy.interpolate import RegularGridInterpolator
    eg = np.linspace(0.0, 0.6, 31); cg = np.linspace(-0.5, 4.0, 91)
    E, C = np.meshgrid(eg, cg, indexing="ij")
    for band, arr in (("G", rg), ("BP-RP", rc)):
        tab = np.asarray(extinction_coefficient(band, EBV=list(E.ravel()), BP_RP=list(C.ravel())), float).reshape(E.shape)
        f = RegularGridInterpolator((eg, cg), tab, bounds_error=False, fill_value=None)
        arr[ok] = f(np.column_stack([np.clip(ebv[ok], eg[0], eg[-1]), np.clip(c[ok], cg[0], cg[-1])]))
    return np.asarray(g, float) - rg * ebv, c - rc * ebv, ebv


def pm_offset(t, mu_sys, dx: float = 0.0, dy: float = 0.0) -> np.ndarray:
    """|mu - (mu_sys projected at the star + (dx, dy))| in mas/yr: for window COUNTS only."""
    from ..cluster import OCEN_DISTANCE_KPC as D, OCEN_VSYS_KMS
    from ..kinematics.perspective import systemic_pm_field, systemic_velocity_vector

    v = systemic_velocity_vector(OCEN_RA, OCEN_DEC, mu_sys[0], mu_sys[1], OCEN_VSYS_KMS, D)
    ea, ed = systemic_pm_field(np.asarray(t["ra"], float), np.asarray(t["dec"], float), v, D)
    return np.hypot(np.asarray(t["pmra"], float) - ea - dx, np.asarray(t["pmdec"], float) - ed - dy)


def config_hash(config: dict) -> str:
    return hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest()


def require_freeze(freeze_path: Path, config: dict) -> None:
    """Raise unless ``freeze_path`` exists and records the hash of ``config``."""
    if not Path(freeze_path).exists():
        raise FreezeError(f"no freeze file at {freeze_path}: outer rings are blinded until the freeze")
    rec = json.loads(Path(freeze_path).read_text())
    if rec.get("config_hash") != config_hash(config):
        raise FreezeError("configuration differs from the frozen one (hash mismatch)")
