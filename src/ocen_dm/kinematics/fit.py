"""Mass-model families, priors and the UltraNest driver for spherical Jeans fits.

K1 combines an MGE stellar distribution, a Plummer remnant component and a
central point mass. K2 adds a truncated gNFW halo with gamma fixed to 0 or 1,
parametrised by log-uniform M_dm_100 and r_s. This cored family is not Burkert.
Distance, anisotropy and optional instrument scales complete the model.

The CLI defaults to the composite HST-count/Trager tracer; the Python family
constructor retains its historical Trager default. Explicit ladder switches
select isotropic or constant-beta models and remove scales. See
``docs/MODELLING_PLAN.md`` for the adopted choices.

The driver reserves a new run directory and snapshots the resolved model, MGE,
likelihood arrays, sampler settings and source identity before sampling. It then
writes posterior samples, summary statistics and radial profiles. Existing run
directories are preserved. There is no dynesty driver.
"""

from __future__ import annotations

import json
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np
from astropy.table import Table
from scipy.special import erfinv

from ..cluster import OCEN_DISTANCE_ERR_KPC, OCEN_DISTANCE_KPC  # Baumgardt & Vasiliev 2021
from ..light_model import MGEFit, build_stellar_mge, fit_mge_projected, load_tracer_profile
from ..mass_models import CompositeMassModel, PointMass, RemnantPlummer, TruncatedGNFW
from .anisotropy import SPLINE_NODES_ARCSEC, Anisotropy, SplineAnisotropy, TurnoverAnisotropy
from .jeans import SphericalJeans
from .likelihood import KinematicData, ProfileLikelihood

__all__ = ["Prior", "Parameter", "NoDarkMatterModel", "DarkMatterModel", "FitProblem",
           "run_nested", "maximum_likelihood", "OCEN_DISTANCE_KPC"]

#: default distance prior: the literature value. Distance is degenerate with the
#: LOS/PM dispersion ratio, which is exactly what the MUSE and HST samples disagree
#: on at the 4 per cent level (JOURNAL 2026-09-17), so it is never fixed in a fit.
DEFAULT_DISTANCE_PRIOR = None     # set below once Prior is defined
#: smallest Gaussian allowed in the light model: the innermost Trager (1995) datum.
#: Unconstrained NNLS put 0.24 per cent of the light in 5-arcsec Gaussians inside
#: the data; such a compact tracer in a harmonic core is dynamically cold and the
#: fit compensated with a spurious 3e4 Msun point mass (JOURNAL 2026-09-17).
MGE_SIGMA_RANGE_ARCSEC = (10.5, 3000.0)
#: multiplicative nuisance per instrument relative to the HST PM sample. MUSE
#: targets bright giants (median F625W 17.4) whereas the HST PM sample is 3 mag
#: fainter (20.7); energy equipartition makes the giants ~3-4 per cent colder at
#: the same radius (measured on the oMEGACat catalogue, 2026-09-17). Gaia scales
#: absorb the crowding systematics seen in the overlap with HST.
NUISANCE_INSTRUMENTS = ("MUSE", "GaiaDR2", "GaiaEDR3")
#: GaiaDR4 is NOT a default nuisance (adding it would add a parameter to every family); its range is defined for
#: explicit use, instruments=(..., "GaiaDR4"), same as EDR3 (2026-12-03)
NUISANCE_RANGE = {"MUSE": (0.85, 1.15), "GaiaDR2": (0.7, 1.3), "GaiaEDR3": (0.7, 1.3), "GaiaDR4": (0.7, 1.3)}
PROFILE_GRID_PC = np.geomspace(0.1, 500.0, 60)
#: settings of the sampled-centre option (``centre_sigma_arcsec``): CentreGeometry speed options
#: and the log-grid size of the tabulated model moments. Accuracy against the full star sets and
#: the 900-point grid: tests/test_jeans_centre.py and JOURNAL 2026-11-12.
DEFAULT_CENTRE_OPTIONS = {"cells": [8, 128], "n_moments": 200, "cont_kwargs": {"n_panel": 24, "n_theta": 96}}


# ------------------------------------------------------------------ priors ---
@dataclass(frozen=True)
class Prior:
    """A one-dimensional prior with a unit-cube transform.

    ``kind``: ``uniform(lo, hi)``, ``loguniform(lo, hi)`` (uniform in log10 of the
    value; ``lo``/``hi`` are the values themselves), ``normal(mu, sigma)`` or
    ``truncnormal(mu, sigma, lo, hi)``.
    """

    kind: str
    lo: float = -np.inf
    hi: float = np.inf
    mu: float = 0.0
    sigma: float = 1.0

    def __post_init__(self) -> None:
        if self.kind not in ("uniform", "loguniform", "normal", "truncnormal"):
            raise ValueError(f"unknown prior kind {self.kind!r}")
        if self.kind in ("uniform", "loguniform", "truncnormal") and not self.lo < self.hi:
            raise ValueError("lo must be < hi")
        if self.kind == "loguniform" and self.lo <= 0:
            raise ValueError("loguniform needs lo > 0")
        if self.kind in ("normal", "truncnormal") and self.sigma <= 0:
            raise ValueError("sigma must be positive")

    def transform(self, u: np.ndarray) -> np.ndarray:
        """Map ``u`` in (0, 1) to the parameter value."""
        u = np.asarray(u, float)
        if self.kind == "uniform":
            return self.lo + (self.hi - self.lo) * u
        if self.kind == "loguniform":
            return 10 ** (np.log10(self.lo) + (np.log10(self.hi) - np.log10(self.lo)) * u)
        if self.kind == "normal":
            return self.mu + self.sigma * np.sqrt(2) * erfinv(2 * u - 1)
        # truncated normal: map u onto the CDF interval [F(lo), F(hi)]
        from scipy.special import erf
        F = lambda x: 0.5 * (1 + erf((x - self.mu) / (self.sigma * np.sqrt(2))))
        return self.mu + self.sigma * np.sqrt(2) * erfinv(2 * (F(self.lo) + (F(self.hi) - F(self.lo)) * u) - 1)

    def describe(self) -> str:
        if self.kind in ("uniform", "loguniform"):
            return f"{self.kind}({self.lo:g}, {self.hi:g})"
        if self.kind == "normal":
            return f"normal({self.mu:g}, {self.sigma:g})"
        return f"truncnormal({self.mu:g}, {self.sigma:g}; [{self.lo:g}, {self.hi:g}])"


DEFAULT_DISTANCE_PRIOR = Prior("normal", mu=OCEN_DISTANCE_KPC, sigma=OCEN_DISTANCE_ERR_KPC)


@dataclass(frozen=True)
class Parameter:
    name: str
    prior: Prior
    unit: str = ""
    latex: str = ""


# ---------------------------------------------------------------- families ---
#: AGAMA's Cuddeford DF is undefined below this central anisotropy
AGAMA_BETA0_MIN = -0.5

#: Ceiling on the central anisotropy for a CORED tracer, from An & Evans (2006).
#: For a self-gravitating cusp the theorem gives beta <= gamma/2, so beta_0 <= 0 when
#: gamma = 0. But in a potential dominated by a central point mass the condition is
#: gamma >= beta + 1/2, so a cored tracer requires beta_0 <= -1/2. Every model here carries
#: a point mass, and the argument that its sphere of influence is unresolved fails: it
#: reaches the innermost datum at 0.11 pc once M_bh > 7400 Msun, which is 46 per cent of the
#: prior. Narrowed from 0.0 on 2026-09-20; this REMOVES freedom from both families equally.
BETA0_MAX_CORED_TRACER_WITH_BH = -0.5

#: The central An & Evans condition also applies to constant beta. This deliberately
#: broader prior defines a diagnostic Jeans baseline; it does not exempt that baseline
#: from the physical condition or certify a non-negative DF (docs/MODELLING_PLAN.md).
CONSTANT_BETA_RANGE = (-1.0, 0.5)


class NoDarkMatterModel:
    """Experiment K1. See the module docstring for the physical content."""

    label = "K1_noDM"

    def __init__(self, mge_fit: MGEFit | None = None, instruments: Sequence[str] = NUISANCE_INSTRUMENTS,
                 distance_prior: Prior | None = "default", fix_distance: bool = False,
                 tracer: str = "trager", backend: str = "jeans", fixed: dict[str, float] | None = None,
                 constant_beta: bool = False, beta0_max: float = BETA0_MAX_CORED_TRACER_WITH_BH,
                 distance_kpc: float | None = None, anisotropy_profile: str = "monotonic",
                 centre_sigma_arcsec: float | None = None, centre_options: dict | None = None,
                 inner_node_arcsec: float | None = None) -> None:
        """
        Parameters
        ----------
        fixed : dict, optional
            Parameters held at given values and removed from the sampled vector
            (e.g. ``{"M_rem": 1e4, "M_bh": 1e2}`` to switch remnants and BH off).
        constant_beta : bool
            Use a single anisotropy ``beta_0`` (``beta_inf = beta_0``); literature
            comparisons with constant-anisotropy models need this.
        beta0_max : float
            Upper edge of the ``beta_0`` prior for the radially varying anisotropy
            (default -0.5, the An & Evans bound for a cored tracer with a central point
            mass). Ignored for ``constant_beta``, which uses :data:`CONSTANT_BETA_RANGE`.
        distance_kpc : float, optional
            Fixed distance to use instead of :data:`OCEN_DISTANCE_KPC` when
            ``fix_distance`` is true.
        anisotropy_profile : str
            ``monotonic`` preserves the legacy single transition. ``turnover``
            uses three beta levels and two ordered transition radii, with
            either sign of curvature; available only for the Jeans backend.
            ``spline`` (2026-11-16): beta linear in ln r through the JAM spline nodes
            :data:`SPLINE_NODES_ARCSEC` (parameters ``b10`` ... ``b2000``; the first is
            the central value, prior [-1, beta0_max]; the others uniform [-1, 0.95], as
            JAM). Jeans backend only.
        inner_node_arcsec : float, optional
            Spline only (2026-11-19): an extra node at this radius with beta fixed at ``beta0_max``
            (the BH-dominated An & Evans limit), the first free node (b10) then has prior [-1, 0]
            instead of [-1, beta0_max]. ``None`` keeps the legacy spline.
        centre_sigma_arcsec : float, optional
            Sample the model centre: two parameters ``centre_x`` (dRA*) and ``centre_y``
            (dDec) [arcsec] about AvdM10, each with a normal(0, sigma) prior. The data stay
            binned about AvdM10; the predictions of the HST PM and MUSE bins change with the
            centre through :class:`ocen_dm.centre_model.CentreGeometry` (Gaia bins are not
            moved). ``None`` (default) keeps the centre fixed and the legacy parameter vector.
        centre_options : dict, optional
            Overrides of :data:`DEFAULT_CENTRE_OPTIONS`.
        """
        if centre_sigma_arcsec is not None:
            if not centre_sigma_arcsec > 0:
                raise ValueError("centre_sigma_arcsec must be positive")
            if backend != "jeans":
                raise ValueError("the sampled centre needs the jeans backend")
        unknown = set(centre_options or {}) - set(DEFAULT_CENTRE_OPTIONS)
        if unknown:
            raise ValueError(f"unknown centre options {sorted(unknown)}")
        self.centre_sigma_arcsec = None if centre_sigma_arcsec is None else float(centre_sigma_arcsec)
        self.centre_options = {**DEFAULT_CENTRE_OPTIONS, **(centre_options or {})} \
            if centre_sigma_arcsec is not None else None
        if backend not in ("jeans", "jam", "agama"):
            raise ValueError("backend must be 'jeans', 'jam' or 'agama'")
        if anisotropy_profile not in ("monotonic", "turnover", "spline"):
            raise ValueError("anisotropy_profile must be 'monotonic', 'turnover' or 'spline'")
        if anisotropy_profile in ("turnover", "spline") and (constant_beta or backend != "jeans"):
            raise ValueError(f"{anisotropy_profile} anisotropy requires varying beta and the jeans backend")
        self.anisotropy_profile = anisotropy_profile
        if inner_node_arcsec is not None and (anisotropy_profile != "spline" or not
                                              0 < inner_node_arcsec < SPLINE_NODES_ARCSEC[0]):
            raise ValueError("inner_node_arcsec needs the spline anisotropy and 0 < r < the first node")
        self.inner_node_arcsec = None if inner_node_arcsec is None else float(inner_node_arcsec)
        self.backend = backend
        self.tracer = tracer
        self.fixed = dict(fixed or {})
        self.constant_beta = constant_beta
        self.beta0_max = float(beta0_max)
        self.fixed_distance_kpc = float(distance_kpc) if distance_kpc is not None else OCEN_DISTANCE_KPC
        if mge_fit is None:
            profile = load_tracer_profile(tracer)
            # smallest Gaussian = innermost datum of whichever profile is used
            sigma_range = (max(MGE_SIGMA_RANGE_ARCSEC[0] if tracer == "trager" else float(profile.r_arcsec.min()), 0.5),
                           MGE_SIGMA_RANGE_ARCSEC[1])
            mge_fit = fit_mge_projected(profile, sigma_range_arcsec=sigma_range)
        self.mge_fit = mge_fit
        if tracer != "trager" and not hasattr(self, "gamma"):
            self.label = f"{self.label}_{tracer}"
        if backend != "jeans" and not hasattr(self, "gamma"):
            self.label = f"{self.label}_{backend}"
        if self.centre_sigma_arcsec is not None and not hasattr(self, "gamma"):
            self.label = f"{self.label}_centre{self.centre_sigma_arcsec:g}"
        self.nuisance_instruments = tuple(instruments)
        if fix_distance:
            distance_prior = None                      # fixed at OCEN_DISTANCE_KPC (tests, comparisons)
        elif distance_prior == "default":
            distance_prior = DEFAULT_DISTANCE_PRIOR
        self.distance_prior = distance_prior
        self.parameters: tuple[Parameter, ...] = self._parameters()
        self.names = tuple(p.name for p in self.parameters)

    def _physical_parameters(self) -> list[Parameter]:
        params = [
            Parameter("M_star", Prior("loguniform", 1e6, 1e7), "Msun", r"M_\star"),
            Parameter("M_rem", Prior("loguniform", 1e4, 3e6), "Msun", r"M_{\rm rem}"),
            Parameter("a_rem", Prior("loguniform", 0.3, 20.0), "pc", r"a_{\rm rem}"),
            Parameter("M_bh", Prior("loguniform", 1e2, 3e5), "Msun", r"M_\bullet"),
        ]
        b0max = getattr(self, "beta0_max", BETA0_MAX_CORED_TRACER_WITH_BH)
        if getattr(self, "backend", "jeans") == "agama":
            # Cuddeford-Osipkov-Merritt diagnostic: beta -> 1 beyond r_a; positivity is not certified.
            # AGAMA's implementation rejects beta_0 < -0.5 outright, so the prior is bounded
            # there rather than left to raise mid-run (2026-09-20).
            # AGAMA's Cuddeford DF is undefined below -0.5, and the An & Evans ceiling for a
            # cored tracer with a point mass is -0.5, so the two ranges meet at a single
            # point in the unsoftened central limit. This is not a global DF-positivity
            # test, and the backend softens the point mass. Its broader diagnostic prior
            # is not used for the adopted evidence comparison.
            params += [Parameter("beta_0", Prior("uniform", AGAMA_BETA0_MIN, 0.0), "", r"\beta_0"),
                       Parameter("r_a", Prior("loguniform", 1.0, 1000.0), "pc", r"r_a")]
        elif getattr(self, "constant_beta", False):
            lo_c, hi_c = CONSTANT_BETA_RANGE
            params += [Parameter("beta_0", Prior("uniform", lo_c, hi_c), "", r"\beta")]
        elif self.anisotropy_profile == "turnover":
            params += [Parameter("beta_0", Prior("uniform", -1.0, b0max), "", r"\beta_0"),
                       Parameter("beta_mid", Prior("uniform", -1.0, 1.0), "", r"\beta_{\rm mid}"),
                       Parameter("beta_inf", Prior("uniform", -1.0, 1.0), "", r"\beta_\infty"),
                       Parameter("r_beta", Prior("loguniform", 0.05, 30.0), "pc", r"r_1"),
                       Parameter("delta_r_beta", Prior("loguniform", 0.5, 150.0), "pc", r"r_2-r_1")]
        elif self.anisotropy_profile == "spline":
            for k, r in enumerate(SPLINE_NODES_ARCSEC):
                hi = (0.0 if getattr(self, "inner_node_arcsec", None) else b0max) if k == 0 else 0.95
                params.append(Parameter(f"b{int(r)}", Prior("uniform", -1.0, hi), "", rf"\beta({int(r)}'')"))
        else:
            params += [Parameter("beta_0", Prior("uniform", -1.0, b0max), "", r"\beta_0"),      # cored tracer plus central point mass: beta_0 <= -0.5
                       Parameter("beta_inf", Prior("uniform", -1.0, 1.0), "", r"\beta_\infty"),
                       Parameter("r_beta", Prior("loguniform", 0.5, 100.0), "pc", r"r_\beta")]
        return [p for p in params if p.name not in getattr(self, "fixed", {})]

    def _parameters(self) -> tuple[Parameter, ...]:
        params = self._physical_parameters()
        for inst in self.nuisance_instruments:
            lo, hi = NUISANCE_RANGE.get(inst, (0.7, 1.3))
            params.append(Parameter(f"s_{inst}", Prior("uniform", lo, hi), "", rf"s_{{\rm {inst}}}"))
        if self.distance_prior is not None:
            params.append(Parameter("distance", self.distance_prior, "kpc", "D"))
        if getattr(self, "centre_sigma_arcsec", None) is not None:
            prior = Prior("normal", mu=0.0, sigma=self.centre_sigma_arcsec)
            params += [Parameter("centre_x", prior, "arcsec", r"\Delta\alpha_*"),
                       Parameter("centre_y", prior, "arcsec", r"\Delta\delta")]
        return tuple(params)

    def centre(self, theta: dict[str, float]) -> tuple[float, float] | None:
        """Model centre (dRA*, dDec) [arcsec] about AvdM10, or ``None`` when it is fixed."""
        if self.centre_sigma_arcsec is None:
            return None
        return float(theta["centre_x"]), float(theta["centre_y"])

    # -- construction ---------------------------------------------------------
    def distance(self, theta: dict[str, float]) -> float:
        return float(theta.get("distance", self.fixed_distance_kpc))

    def complete(self, theta: dict[str, float]) -> dict[str, float]:
        """Sampled parameters plus the fixed ones and the constant-beta aliases."""
        full = {**self.fixed, **theta}
        if self.constant_beta and "beta_inf" not in full:
            full["beta_inf"] = full["beta_0"]
            full.setdefault("r_beta", 1.0)
        return full

    def scales(self, theta: dict[str, float]) -> dict[str, float]:
        return {inst: float(theta[f"s_{inst}"]) for inst in self.nuisance_instruments}

    def extra_components(self, theta: dict[str, float], distance_kpc: float) -> list:
        return []

    def build(self, theta: dict[str, float]) -> tuple[Any, float, dict[str, float]]:
        """Return ``(model, distance_kpc, instrument_scales)`` for one parameter vector.

        ``model`` is a :class:`SphericalJeans` (backend ``'jeans'``), a
        :class:`~ocen_dm.kinematics.backends.JamBackend` (``'jam'``) or an
        :class:`~ocen_dm.kinematics.backends.AgamaDFBackend` (``'agama'``); all
        expose ``projected_moments`` and ``mass``.
        """
        theta = self.complete(theta)
        D = self.distance(theta)
        stars = build_stellar_mge(self.mge_fit, D, total_mass=theta["M_star"])
        comps = [stars, RemnantPlummer(theta["M_rem"], theta["a_rem"]), PointMass(theta["M_bh"])]
        comps += self.extra_components(theta, D)
        mass = CompositeMassModel(comps)
        if self.backend == "agama":
            from .backends import AgamaDFBackend
            return AgamaDFBackend(mass, stars, beta0=theta["beta_0"], r_a=theta["r_a"], distance_kpc=D), D, self.scales(theta)
        if self.anisotropy_profile == "spline":
            pc = D * 1e3 / 206264.806
            nodes = tuple(r * pc for r in SPLINE_NODES_ARCSEC)
            vals = tuple(float(theta[f"b{int(r)}"]) for r in SPLINE_NODES_ARCSEC)
            if getattr(self, "inner_node_arcsec", None):
                nodes, vals = (self.inner_node_arcsec * pc,) + nodes, (self.beta0_max,) + vals
            anis = SplineAnisotropy(nodes, vals)
        elif self.anisotropy_profile == "turnover":
            anis = TurnoverAnisotropy(theta["beta_0"], theta["beta_mid"], theta["beta_inf"],
                                      theta["r_beta"], theta["delta_r_beta"])
        else:
            anis = Anisotropy(theta["beta_0"], theta["beta_inf"], theta["r_beta"])
        if self.backend == "jam":
            from .backends import JamBackend
            return JamBackend(mass, stars, anis, D), D, self.scales(theta)
        return SphericalJeans(mass, stars, anis), D, self.scales(theta)

    def transform(self, u: np.ndarray) -> np.ndarray:
        u = np.asarray(u, float)
        return np.array([p.prior.transform(u[..., i]) for i, p in enumerate(self.parameters)]).T

    def to_dict(self, x: np.ndarray) -> dict[str, float]:
        return dict(zip(self.names, np.asarray(x, float)))


class DarkMatterModel(NoDarkMatterModel):
    """Experiment K2: K1 plus a truncated gNFW halo.

    Parameters
    ----------
    gamma : float
        Inner slope: 0 (cored) or 1 (NFW).
    r_t : float
        Fixed halo taper radius in pc (default 1000). This is a phenomenological
        fit choice, not the Jacobi radius calculated from a Galactic orbit.
    """

    def __init__(self, gamma: float = 0.0, r_t: float = 1000.0, **kwargs: Any) -> None:
        self.gamma = float(gamma)
        self.r_t = float(r_t)
        super().__init__(**kwargs)
        self.label = "K2_cored" if gamma == 0 else ("K2_nfw" if gamma == 1 else f"K2_gnfw{gamma:g}")
        if self.tracer != "trager":
            self.label += f"_{self.tracer}"
        if self.backend != "jeans":
            self.label += f"_{self.backend}"
        if self.centre_sigma_arcsec is not None:
            self.label += f"_centre{self.centre_sigma_arcsec:g}"

    def _physical_parameters(self) -> list[Parameter]:
        return super()._physical_parameters() + [
            Parameter("M_dm_100", Prior("loguniform", 1e3, 3e7), "Msun", r"M_{\rm DM}(<100\,{\rm pc})"),
            Parameter("r_s", Prior("loguniform", 3.0, 1000.0), "pc", r"r_s"),
        ]

    def halo(self, theta: dict[str, float]) -> TruncatedGNFW:
        unit = TruncatedGNFW(rho_s=1.0, r_s=theta["r_s"], gamma=self.gamma, r_t=self.r_t)
        rho_s = theta["M_dm_100"] / float(np.asarray(unit.enclosed_mass(100.0)).reshape(-1)[0])
        return TruncatedGNFW(rho_s=rho_s, r_s=theta["r_s"], gamma=self.gamma, r_t=self.r_t,
                             name="dm_cored" if self.gamma == 0 else "dm_nfw")

    def extra_components(self, theta: dict[str, float], distance_kpc: float) -> list:
        return [self.halo(theta)]


# ---------------------------------------------------------------- problem ---
class FitProblem:
    """A model family bound to data: the callable the samplers need."""

    def __init__(self, family: NoDarkMatterModel, data: KinematicData, geometry: Any = None) -> None:
        self.family = family
        self.data = data
        self.likelihood = ProfileLikelihood(data)
        self.n_calls = 0
        self._geometry = geometry

    @property
    def geometry(self):
        """CentreGeometry of the frozen HST PM / MUSE bins (built on first use; sampled centre only)."""
        if self._geometry is None and getattr(self.family, "centre_sigma_arcsec", None) is not None:
            from ..centre_model import CentreGeometry
            o = self.family.centre_options
            self._geometry = CentreGeometry(self.data, (), cells=o["cells"], cont_kwargs=o["cont_kwargs"])
        return self._geometry

    def factors(self, jeans: Any, distance_kpc: float, theta: dict[str, float]) -> dict[str, np.ndarray] | None:
        """Per-bin second-moment multipliers for the model centre in ``theta``.

        ``None`` for a fixed centre or c = (0, 0), so the frozen likelihood is reproduced exactly.
        """
        c = self.family.centre(theta) if hasattr(self.family, "centre") else None
        if c is None or (c[0] == 0.0 and c[1] == 0.0):
            return None
        from ..centre_model import ModelMoments
        from .likelihood import ARCSEC_PER_RAD
        pc = distance_kpc * 1e3 / ARCSEC_PER_RAD
        mom = ModelMoments(jeans, distance_kpc, r_max_arcsec=min(4000.0, 0.999 * jeans.r_cut / pc),
                           n=int(self.family.centre_options["n_moments"]))
        geom = self.geometry
        return geom.factors(mom, c, geom.reference(mom))

    def _evaluate(self, x: np.ndarray):
        theta = self.family.to_dict(x)
        jeans, D, scales = self.family.build(theta)
        return jeans, D, scales, self.factors(jeans, D, theta)

    def loglike_vector(self, x: np.ndarray) -> float:
        self.n_calls += 1
        try:
            jeans, D, scales, factors = self._evaluate(x)
            ln = self.likelihood.lnlike(jeans, D, scales, factors)
        except (ValueError, FloatingPointError, ZeroDivisionError):
            return -1e100
        return ln if np.isfinite(ln) else -1e100

    def loglike_unit(self, u: np.ndarray) -> float:
        return self.loglike_vector(self.family.transform(u))

    def predict(self, x: np.ndarray) -> dict[str, np.ndarray]:
        jeans, D, scales, factors = self._evaluate(x)
        return self.likelihood.predict(jeans, D, scales, factors)

    def chi2(self, x: np.ndarray) -> dict[str, tuple[float, int]]:
        jeans, D, scales, factors = self._evaluate(x)
        return self.likelihood.chi2_terms(jeans, D, scales, factors)

    def radial_profile(self, x: np.ndarray, grid: np.ndarray = PROFILE_GRID_PC) -> dict[str, np.ndarray]:
        model, _, _ = self.family.build(self.family.to_dict(x))
        return model.mass.radial_profile(grid)

    def mock_data(self, x: np.ndarray, rng: np.random.Generator) -> KinematicData:
        """Injection values with symmetric Gaussian noise and a positive floor.

        This historical generator averages the two error bars. It is a declared
        approximation, not an exact generative model for the split-normal likelihood.
        New mock runs record it as ``gaussian_average_errors_clipped_v1``.
        """
        pred = self.predict(x)
        out = []
        for p in self.data.profiles:
            err = 0.5 * (p.err_lo + p.err_hi)
            value = pred[p.name] + rng.normal(0.0, err)
            out.append(BinnedProfile_replace(p, value=np.maximum(value, 0.05 * pred[p.name])))
        return KinematicData(tuple(out))


def BinnedProfile_replace(p, **changes):
    from dataclasses import replace
    return replace(p, **changes)


# -------------------------------------------------------------- optimiser ---
def maximum_likelihood(problem: FitProblem, n_starts: int = 8, seed: int = 0,
                       maxiter: int = 400) -> tuple[np.ndarray, float]:
    """Multi-start Nelder-Mead in the unit cube; returns ``(x_best, lnL_best)``.

    Used for smoke tests and injection recovery where the full posterior is not
    needed. Not a substitute for the nested-sampling run.
    """
    from scipy.optimize import minimize
    rng = np.random.default_rng(seed)
    n = len(problem.family.parameters)
    best_u, best = None, -np.inf
    starts = np.clip(rng.uniform(0.15, 0.85, size=(n_starts, n)), 1e-6, 1 - 1e-6)
    for u0 in starts:
        f = lambda u: -problem.loglike_unit(np.clip(u, 1e-9, 1 - 1e-9))
        res = minimize(f, u0, method="Nelder-Mead", options={"maxiter": maxiter, "xatol": 1e-4, "fatol": 1e-3})
        if -res.fun > best:
            best, best_u = -res.fun, np.clip(res.x, 1e-9, 1 - 1e-9)
    return problem.family.transform(best_u), float(best)


# ------------------------------------------------------------------ driver ---
def _mpi_rank():
    """(rank, comm) under mpiexec with more than one process, else (0, None)."""
    try:
        from mpi4py import MPI
    except ImportError:
        return 0, None
    comm = MPI.COMM_WORLD
    return (comm.Get_rank(), comm) if comm.Get_size() > 1 else (0, None)


def run_nested(problem: FitProblem, out_dir: Path, *, n_live: int = 400, dlogz: float = 0.5,
               max_ncalls: int | None = None, seed: int = 42, n_profile_samples: int = 300,
               resume: str = "resume", verbose: bool = False, step_sampler: bool = False,
               slice_nsteps: int | None = None,
               data_provenance: dict[str, Any] | None = None,
               dataset_options: dict[str, Any] | None = None) -> dict[str, Any]:
    """Run ultranest on ``problem`` and write posterior, summary and profiles to ``out_dir``.

    Files written: ``posterior.ecsv`` (equally weighted samples), ``summary.json``
    (evidence, quantiles, chi2 per dataset at the maximum-likelihood sample),
    ``profiles.npz`` (``radial_profile`` on :data:`PROFILE_GRID_PC` for a random
    subset of samples), ``data_snapshot.json`` and ``run.yaml`` (launch provenance).
    The directory must not exist, including for an interrupted earlier attempt.
    ``resume`` controls UltraNest only inside this fresh directory; resuming an
    existing project run is not implemented. UltraNest writes to ``out_dir/ultranest``.
    ``slice_nsteps`` overrides the historical 2*ndim walk length when the slice
    sampler is enabled; the resolved value is recorded in the launch manifest.
    """
    import ultranest
    import yaml
    from .run_io import code_state, family_config, write_data_snapshot

    if slice_nsteps is not None and (not step_sampler or not isinstance(slice_nsteps, int)
                                    or slice_nsteps < 1):
        raise ValueError("slice_nsteps requires the slice sampler and a positive integer")
    actual_nsteps = (slice_nsteps or 2*len(problem.family.names)) if step_sampler else None

    # MPI (2026-11-14): launched as `mpiexec -n N python ...`, UltraNest spreads the sampling over the N
    # processes; only rank 0 creates the run directory and writes files. Without mpi4py or with N = 1
    # this is the serial code path unchanged.
    rank, comm = _mpi_rank()
    out_dir = Path(out_dir)
    if rank == 0:
        try:
            out_dir.mkdir(parents=True, exist_ok=False)
        except FileExistsError as exc:
            if comm is not None:
                comm.Abort(1)
            raise FileExistsError(f"run directory already exists: {out_dir}; choose a new label") from exc
    if comm is not None:
        comm.Barrier()
    fam = problem.family
    t0 = time.time()
    model = family_config(fam)
    if rank != 0:
        np.random.seed(seed + rank)
        sampler = ultranest.ReactiveNestedSampler(list(fam.names), problem.loglike_vector, fam.transform,
                                                  log_dir=str(out_dir / "ultranest"), resume=resume)
        if step_sampler:
            import ultranest.stepsampler as uss
            sampler.stepsampler = uss.SliceSampler(
                nsteps=actual_nsteps, generate_direction=uss.generate_mixture_random_direction)
        sampler.run(min_num_live_points=n_live, dlogz=dlogz, max_ncalls=max_ncalls,
                    viz_callback=None, show_status=False)
        return {}
    snapshot = write_data_snapshot(problem.data, out_dir)
    code = code_state()
    run = {
        "schema_version": 1, "status": "started", "family": fam.label,
        "git_commit": code["git_commit"], "code": code, "model": model,
        "data_snapshot": snapshot,
        "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t0)),
        "sampler": {"name": "ultranest", "version": ultranest.__version__,
                    "n_live": n_live, "dlogz": dlogz, "seed": seed, "max_ncalls": max_ncalls,
                    "step_sampler": step_sampler, "resume": resume,
                    "slice_nsteps": actual_nsteps,
                    "n_profile_samples": n_profile_samples,
                    "mpi_processes": 1 if comm is None else comm.Get_size()},
        "data": data_provenance or {"kind": "real"},
        "dataset_options": dataset_options or {},
        "priors": {p.name: p.prior.describe() for p in fam.parameters},
        "distance_kpc": None if fam.distance_prior else fam.fixed_distance_kpc,
    }
    (out_dir / "run.yaml").write_text(yaml.safe_dump(run, sort_keys=False))
    np.random.seed(seed)
    sampler = ultranest.ReactiveNestedSampler(list(fam.names), problem.loglike_vector, fam.transform,
                                              log_dir=str(out_dir / "ultranest"), resume=resume)
    if step_sampler:
        # MLFriends rejection sampling needed ~150 calls per iteration on the 11-13-D
        # K1/K2 posteriors (2026-09-17); a slice sampler costs ~2 ndim steps per
        # iteration whatever the region shape.
        import ultranest.stepsampler as uss
        sampler.stepsampler = uss.SliceSampler(
            nsteps=actual_nsteps, generate_direction=uss.generate_mixture_random_direction)
    result = sampler.run(min_num_live_points=n_live, dlogz=dlogz, max_ncalls=max_ncalls,
                         viz_callback=None, show_status=verbose)
    elapsed = time.time() - t0

    if step_sampler and getattr(sampler.stepsampler, "logstat", None):
        stats = np.asarray(sampler.stepsampler.logstat, float)
        np.savez_compressed(out_dir / "slice_walk_statistics.npz", statistics=stats,
                            columns=np.asarray(sampler.stepsampler.logstat_labels))

    samples = np.asarray(result["samples"])
    logl = np.asarray(result["weighted_samples"]["logl"])
    wsamp = np.asarray(result["weighted_samples"]["points"])
    x_ml = wsamp[np.argmax(logl)]

    post = Table(samples, names=list(fam.names))
    post.meta["family"] = fam.label
    post.write(out_dir / "posterior.ecsv", format="ascii.ecsv", overwrite=True)
    np.save(out_dir / "ml_x.npy", x_ml)                 # for --mock-from injection runs

    q = np.percentile(samples, [16, 50, 84], axis=0)
    chi2 = problem.chi2(x_ml)
    summary = {
        "family": fam.label, "logz": float(result["logz"]), "logzerr": float(result["logzerr"]),
        "model": model, "data_snapshot": snapshot,
        "n_calls": int(result["ncall"]), "n_samples": int(len(samples)), "elapsed_s": round(elapsed, 1),
        "parameters": {n: {"p16": float(q[0, i]), "p50": float(q[1, i]), "p84": float(q[2, i]),
                           "ml": float(x_ml[i]), "unit": fam.parameters[i].unit,
                           "prior": fam.parameters[i].prior.describe()} for i, n in enumerate(fam.names)},
        "lnL_max": float(logl.max()),
        "chi2_ml": {k: {"chi2": round(c, 2), "n": n} for k, (c, n) in chi2.items()},
        "chi2_ml_total": round(sum(c for c, _ in chi2.values()), 2),
        "n_points": problem.data.n_points,
        "datasets": {p.name: {"kind": p.kind, "n": p.n, "instrument": p.instrument, "note": p.note}
                     for p in problem.data.profiles},
        # what was actually fitted: real profiles, or a mock realisation. Without this a
        # report cannot know which data to draw the model against (JOURNAL 2026-09-18).
        "data": data_provenance or {"kind": "real"},
        # every switch that changes what the likelihood is shown. Recorded because file
        # hashes alone do not distinguish two runs that read the same product differently
        # (2026-09-20).
        "dataset_options": dataset_options or {},
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))

    rng = np.random.default_rng(seed)
    idx = rng.choice(len(samples), size=min(n_profile_samples, len(samples)), replace=False)
    profs = [problem.radial_profile(samples[i]) for i in idx]
    stack = {k: np.array([p[k] for p in profs]) for k in profs[0] if k != "r"}
    np.savez_compressed(out_dir / "profiles.npz", r=PROFILE_GRID_PC, sample_index=idx, **stack)

    run.update(status="complete", elapsed_s=round(elapsed, 1))
    (out_dir / "run.yaml").write_text(yaml.safe_dump(run, sort_keys=False))
    return summary
