#!/usr/bin/env python3
"""Step 2 of the flattened-mock plan (2026-11-13): tune a flattened, rotating JAM model to omega Cen's 89 binned data.

Purpose: a realistic fake omega Cen (flattened, rotating, whose binned kinematics look like the real data) to test the
spherical Jeans pipeline (step 5). NOT a measurement of omega Cen's shape: q' and i are assumed per run.

Model: the K1 (no-DM) mass model -- stars (count MGE x M/L), Plummer remnants (NNLS MGE), point BH -- flattened by
jam_mock_rotation_test.jam_models (sigma_major = sigma/sqrt(q'), mass preserved; remnant q' separately), turnover
beta(r) as JAM's beta(r) (spherical-aligned ellipsoid, constant in theta), inclination i, distance D.
Free: M_star, M_rem, a_rem, M_bh, beta_0, beta_mid, beta_inf, r_beta, delta_r_beta, D (the K1 family's parameters and
prior ranges; D has its Gaussian prior).

Prediction per bin: the estimator rules recombine to the bin's weighted mean TOTAL second moment of the component
(HST: local mean removed + <vbar^2> added back; MUSE: ring sinusoid; Gaia: ring mean), independent of how rotation
splits <v_phi^2>. So predicted sigma = sqrt(<m2>_bin - streaming2), with streaming2 the per-estimator rotation term of
the REAL data, all from ONE measured rotation field (MeanField; HST 2026-11-13, MUSE and Gaia 2026-11-15): HST
<vbar^2>, MUSE <vbar_los^2> over the bin's stars, Gaia <vbar>^2 over the ring (see _corrected_data). JAM second moments
are computed on a polar grid in (x', y') (36 log radii 2-2600" x 24 angles in [0, pi), point symmetry) and
interpolated to the sample points (real HST/MUSE star positions; Sigma-weighted Gaia rings). Likelihood: the
pipeline's split normal; objective = lnL + distance prior. Negative/NaN second moments -> rejected.

Usage: PYTHONPATH=src:bin python bin/tune_jam_to_data.py --qobs 0.90 [--qrem Q] [--inc 44] [--nang 31] [--tag T]
       --check: compare grid interpolation with direct evaluation at the start point, then exit.
Output: results/rotation/jam_tuned_<tag>.json (git-ignored).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import replace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src")); sys.path.insert(0, str(ROOT/"bin"))
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import minimize

import jampy as jam
import jam_mock_rotation_test as J
from ocen_dm.cluster import OCEN_DISTANCE_KPC
from ocen_dm.kinematics import FitProblem, KinematicData
from ocen_dm.kinematics.likelihood import ProfileLikelihood
from ocen_dm.kinematics.report import load_run_metadata, problem_for
from plot_jeans_centre2 import map_point

GR = np.geomspace(2., 2600., 36)
GPHI = (np.arange(24)+.5)/24*np.pi
D_MEAS = OCEN_DISTANCE_KPC           # distance at which the PM rotation field was converted to km/s


def _bilinear(xp, yp):
    """Sparse bilinear weights (n_points x n_padded_grid) on the (log R, phi) grid used by Setup.interp."""
    from scipy.sparse import csr_matrix
    lr = np.log(np.clip(np.hypot(xp, yp), GR[0], GR[-1])); ph = np.mod(np.arctan2(yp, xp), np.pi)
    lg = np.log(GR); phig = np.r_[GPHI[-1]-np.pi, GPHI, GPHI[0]+np.pi]; npad = len(phig)
    i = np.clip(np.searchsorted(lg, lr)-1, 0, len(lg)-2); fi = (lr-lg[i])/(lg[i+1]-lg[i])
    j = np.clip(np.searchsorted(phig, ph)-1, 0, npad-2); fj = (ph-phig[j])/(phig[j+1]-phig[j])
    rows = np.repeat(np.arange(len(xp)), 4)
    cols = np.c_[i*npad+j, i*npad+j+1, (i+1)*npad+j, (i+1)*npad+j+1].ravel()
    vals = np.c_[(1-fi)*(1-fj), (1-fi)*fj, fi*(1-fj), fi*fj].ravel()
    return csr_matrix((vals, (rows, cols)), shape=(len(xp), len(lg)*npad))


def _current_gaia_nodes(data):
    """The production run's data snapshot with the Gaia ring nodes (r_node*) of the CURRENT edr3 product.

    The snapshot froze the nodes when every selected star (members and field) counted equally; since 2026-11-16 the
    product weights each star by its cluster membership probability (outer_gaia._radial_nodes). The dispersions and
    radii must be unchanged: asserted here."""
    from ocen_dm.kinematics.outer_gaia import load_edr3_profile
    g = load_edr3_profile()
    cols = sorted((c for c in g.colnames if c.startswith("r_node")), key=lambda c: int(c[6:]))
    nodes = np.column_stack([np.asarray(g[c], float) for c in cols])
    out = []
    for p in data.profiles:
        if p.instrument == "GaiaEDR3":
            col = "sigma_pmr" if p.kind == "pmr" else "sigma_pmt"
            assert np.allclose(np.asarray(g["r_median"], float), p.r) and np.allclose(np.asarray(g[col], float), p.value)
            p = replace(p, r_nodes=nodes)
        out.append(p)
    return KinematicData(tuple(out))


def tracer_override(mge_fit):
    """Count tracer switch (2026-12-04): env OCEN_TRACER = 'counts_c' (default: the run's own tracer, unchanged) or
    'cenv' (data/processed/kinematics/tracer_mge_counts_cenv.json: production counts + an outer envelope constrained by
    the DR4 off-tail members 2400-4500", bin/fit_count_tracer_mge_env.py). Returns the MGEFit to use."""
    import os
    tag = os.environ.get("OCEN_TRACER", "counts_c").lower()
    if tag == "counts_c":
        return mge_fit
    if tag != "cenv":
        raise ValueError(f"OCEN_TRACER must be counts_c or cenv, not {tag!r}")
    from ocen_dm.light_model import MGEFit
    from ocen_dm.paths import processed_dir
    t = json.loads((processed_dir()/"kinematics"/"tracer_mge_counts_cenv.json").read_text())
    return MGEFit(np.array(t["sigmas_arcsec"], float), np.array(t["fractions"], float), t["rms_mag"],
                  t["max_abs_resid_mag"], t["n_grid"])


def _gaia_release(gaia):
    import os
    rel = (gaia or os.environ.get("OCEN_GAIA_RELEASE", "edr3")).lower()
    if rel not in ("edr3", "dr4"):
        raise ValueError(f"gaia release must be edr3 or dr4, not {rel!r}")
    os.environ["OCEN_GAIA_RELEASE"] = rel          # MeanField (rotation field) and worker processes follow
    return rel


def _gaia_product(rel):
    """The Gaia product behind the Gaia profiles: EDR3 (9 rings) or DR4 restricted to the same 300-2400" range."""
    if rel == "dr4":
        from ocen_dm.kinematics.outer_gaia_dr4 import load_dr4_profile
        g = load_dr4_profile()
        return g[np.asarray(g["r_upper"], float) <= 2400.0 + 1e-6]
    from ocen_dm.kinematics.outer_gaia import load_edr3_profile
    return load_edr3_profile()


def _swap_to_dr4(data):
    """Replace the snapshot's EDR3 Gaia profiles by the DR4 ones (same kinds, same 300-2400" rings, raw errors,
    published rotation as loaded; the streaming terms and errors are recomputed by _corrected_data anyway)."""
    from ocen_dm.kinematics.likelihood import load_profile
    out = []
    for p in data.profiles:
        if p.instrument == "GaiaEDR3":
            p = load_profile("gaia_dr4_ours_radial" if p.kind == "pmr" else "gaia_dr4_ours_tangential")
        out.append(p)
    return KinematicData(tuple(out))


class Setup:
    def __init__(self, nang=31, nlos=150, per_bin=None, run="jeans_K1_turnover_counts_c", models=None, gaia=None):
        """gaia: 'edr3' (default) or 'dr4' (default from env OCEN_GAIA_RELEASE). 'dr4' swaps the Gaia profiles for the
        adopted DR4 ones (300-2400") and uses the DR4-based rotation field (2026-12-03).
        per_bin: max stars per HST/MUSE bin (None = all stars; 2026-11-13 redo uses all).
        run: production run whose family (parameters, priors) and data are used (K1, or the NFW run for a halo).
        models: (jeans, D, qobs, qrem) -> (lum, pot, mbh); default jam_mock_rotation_test.jam_models."""
        per_bin = 10**9 if per_bin is None else per_bin
        self.gaia = _gaia_release(gaia)
        self.pb0 = problem_for(load_run_metadata(ROOT/"results/fits"/run))
        self.pb0.data = _current_gaia_nodes(self.pb0.data)
        if self.gaia == "dr4":
            self.pb0.data = _swap_to_dr4(self.pb0.data)
        self.fam = self.pb0.family
        self.fam.mge_fit = tracer_override(self.fam.mge_fit)   # OCEN_TRACER switch; default unchanged
        self.x_map, _, _ = map_point(run, self.fam)
        self.models = J.jam_models if models is None else models
        self.nang, self.nlos = nang, nlos
        rng = np.random.default_rng(1)
        pos = J.star_positions(self.pb0.data, rng, per_bin=per_bin)
        a = np.radians(J.PA)
        self.pts = {}
        for p in self.pb0.data.profiles:
            x, y, b, nd = pos[p.name]
            xp, yp = x*np.sin(a)+y*np.cos(a), -x*np.cos(a)+y*np.sin(a)
            self.pts[p.name] = (xp, yp, b, nd)
        self.data = self._corrected_data()
        self._ops = {}
        from scipy.sparse import csr_matrix
        for p in self.pb0.data.profiles:            # equal-weight samples: bin means are linear in the grid values
            xp, yp, b, nd = self.pts[p.name]
            if np.any(nd >= 0):
                continue
            Wp = _bilinear(xp, yp)
            cnt = np.bincount(b, minlength=p.n)
            Bm = csr_matrix((1./cnt[b], (b, np.arange(len(b)))), shape=(p.n, len(b)))
            R = np.hypot(xp, yp)
            if p.kind == "los":
                coef = dict(zz=np.ones_like(R))
            else:
                e = np.array([xp/R, yp/R]) if p.kind == "pmr" else np.array([-yp/R, xp/R])
                coef = dict(xx=e[0]**2, xy=2*e[0]*e[1], yy=e[1]**2)
            self._ops[p.name] = {k: (Bm.multiply(c[None, :]).tocsr() @ Wp) for k, c in coef.items()}

    def _ring_terms(self, p, mf, w=None):
        """Per-bin (weighted) mean of the field's component at the bin's sample points, and its mean square.

        PM components in mas/yr (field converted at the measurement distance), LOS in km/s. HST/MUSE: the real star
        positions (equal weights); Gaia: the complete rings at the bin's radial nodes, weighted by the tracer surface
        density (w, as in predict)."""
        xp, yp, b, _ = self.pts[p.name]
        w = np.ones(len(xp)) if w is None else w
        v = mf(xp, yp)
        if p.kind == "los":
            m1 = v[2]
        else:
            R = np.hypot(xp, yp)
            e = (np.array([xp/R, yp/R]) if p.kind == "pmr" else np.array([-yp/R, xp/R]))
            m1 = (e[0]*v[0]+e[1]*v[1])/(4.74047*D_MEAS)
        return (np.array([np.average(m1[b == k], weights=w[b == k]) for k in range(p.n)]),
                np.array([np.average(m1[b == k]**2, weights=w[b == k]) for k in range(p.n)]))

    def _corrected_data(self, ndraw=40):
        """Real data with every rotation term from ONE rotation field: the fitted field (fit_rotation_field.py,
        cylindrical law, MAP; the grey model of plots/rotation_field_*_20261113.png). 2026-11-15: MUSE and Gaia
        moved to the field too (before: MUSE published v_rot^2/2, Gaia-T the VB21 curve, Gaia-R 0).

        Term per estimator (what the published dispersion is measured about):
          HST R, T (local mean removed): <vbar^2> over the bin's stars;
          MUSE LOS (sinusoid fitted per annulus): <vbar_los^2> over the bin's stars (= v_rot^2/2 for a pure sinusoid);
          Gaia R, T (one mean motion per annulus): <vbar>^2 over the ring.
        Errors: measurement error (+) v dv / sigma in quadrature (likelihood.streaming_error_on_sigma), v = sqrt(term),
        dv = s.d. over `ndraw` draws of the field chain of sqrt(<vbar^2>) (HST, MUSE) or of <vbar> (Gaia), i.e. of the
        quantity actually subtracted (fixed 2026-11-15: was the bin mean for all); independent between bins, as in
        production. Gaia ring weights: tracer surface density of the spherical-MAP mass model flattened at the
        rotation-field q' (fit_rotation_field.QPROJ), as predict weights the rings (2026-11-15; was equal weights). Measurement errors: HST-T from the hst_profile product (the snapshot's include the old VB21 term);
        Gaia from the edr3 profile (raw catalogue errors; the snapshot's include the VB21 term); HST-R, MUSE as given.
        """
        from ocen_dm.kinematics.hst_profile import load_hst_product
        from ocen_dm.kinematics.likelihood import streaming_error_on_sigma
        mf = J.MeanField(1.0)
        chain = np.load(ROOT/f"results/rotation/rotation_field_cylindrical_chain_20261113{J.rotation_tag()}.npy")
        draws = chain[np.random.default_rng(7).choice(len(chain), ndraw, replace=False)]
        mfs = [J.MeanField(1.0, params=d) for d in draws]
        prod, g = load_hst_product(), _gaia_product(self.gaia)
        import fit_rotation_field as F
        jeans, D, _ = self.fam.build(dict(zip(self.fam.names, self.x_map)))
        lum_ref = self.models(jeans, D, F.QPROJ, F.QPROJ)[0]
        out = []
        for p in self.pb0.data.profiles:
            xp, yp, _, nd = self.pts[p.name]
            w = J.weights(lum_ref, xp, yp, nd)
            vbar, m2 = self._ring_terms(p, mf, w)
            gaia = p.instrument in ("GaiaEDR3", "GaiaDR4")
            dv = np.std([(lambda t: t[0] if gaia else np.sqrt(t[1]))(self._ring_terms(p, m, w)) for m in mfs], axis=0)
            if gaia:
                st2 = vbar**2
                col = "sigma_pmr" if p.kind == "pmr" else "sigma_pmt"
                assert np.allclose(np.asarray(g["r_median"], float), p.r) and np.allclose(np.asarray(g[col], float), p.value)
                e_lo = e_hi = np.asarray(g[col+"_err"], float)
            else:
                st2 = m2
                if p.instrument == "HST" and p.kind == "pmt":
                    assert np.allclose(np.asarray(prod["r_median"], float), p.r)
                    e_lo = e_hi = np.asarray(prod["sigma_pmt_err"], float)
                else:
                    e_lo, e_hi = p.err_lo, p.err_hi
            de = streaming_error_on_sigma(p.value, np.sqrt(st2), dv)
            out.append(replace(p, streaming2=st2, err_lo=np.hypot(e_lo, de), err_hi=np.hypot(e_hi, de)))
        return KinematicData(tuple(out))

    def grid_moments(self, lum, pot, mbh, D, anis, inc):
        xg = (GR[:, None]*np.cos(GPHI)[None, :]).ravel(); yg = (GR[:, None]*np.sin(GPHI)[None, :]).ravel()
        beta = lambda r, th: (anis.beta(r), 0.)
        o = jam.axi.proj(lum, pot, inc, mbh, D/1e3, xg, yg, beta=beta, ml=1, moment="zz", interp=False,
                         plot=False, quiet=True, nang=self.nang, nlos=self.nlos)
        v2 = o.vel2
        comps = {k: v2[i, j].reshape(len(GR), len(GPHI)) for k, (i, j) in
                 dict(xx=(0, 0), yy=(1, 1), xy=(0, 1), zz=(2, 2)).items()}
        # stability guard (2026-11-13): the whole grid (2-2600", beyond the data too) must have finite, positive-definite
        # projected second moments; JamPy's spectral solution can blow up near the edge of the parameter space
        if not all(np.all(np.isfinite(c)) for c in comps.values()) or np.any(comps["zz"] <= 0) or \
                np.any(comps["xx"] <= 0) or np.any(comps["xx"]*comps["yy"]-comps["xy"]**2 <= 0):
            raise ValueError("non-positive-definite grid moments")
        return comps

    def interp(self, comps, xp, yp):
        """Second-moment components at points; point symmetry (x,y)->(-x,-y) maps phi into [0, pi)."""
        r = np.clip(np.hypot(xp, yp), GR[0], GR[-1]); ph = np.mod(np.arctan2(yp, xp), np.pi)
        phig = np.r_[GPHI[-1]-np.pi, GPHI, GPHI[0]+np.pi]
        q = np.column_stack([np.log(r), ph])
        out = {}
        for k, g in comps.items():
            gg = np.c_[g[:, -1:], g, g[:, :1]]
            out[k] = RegularGridInterpolator((np.log(GR), phig), gg)(q)
        return out

    def predict(self, theta, qobs, qrem, inc, direct=False):
        jeans, D, _ = self.fam.build(theta)
        lum, pot, mbh = self.models(jeans, D, qobs, qrem)
        comps = None if direct else self.grid_moments(lum, pot, mbh, D, jeans.anisotropy, inc)
        pred = {}
        for p in self.data.profiles:
            xp, yp, b, nd = self.pts[p.name]
            if direct:
                beta = lambda r, th: (jeans.anisotropy.beta(r), 0.)
                o = jam.axi.proj(lum, pot, inc, mbh, D/1e3, xp, yp, beta=beta, ml=1, interp=False, plot=False,
                                 quiet=True, nang=41, nlos=400)
                m = dict(xx=o.vel2[0, 0], yy=o.vel2[1, 1], xy=o.vel2[0, 1], zz=o.vel2[2, 2])
            elif p.name in self._ops:
                m = None
            else:
                m = self.interp(comps, xp, yp)
            if m is None:                    # precomputed bin-mean operator (equal weights, all stars)
                tot = sum(op @ np.c_[comps[k][:, -1:], comps[k], comps[k][:, :1]].ravel()
                          for k, op in self._ops[p.name].items())
            else:
                R = np.hypot(xp, yp)
                if p.kind == "los":
                    m2 = m["zz"]
                else:
                    e = np.array([xp/R, yp/R]) if p.kind == "pmr" else np.array([-yp/R, xp/R])
                    m2 = e[0]**2*m["xx"]+2*e[0]*e[1]*m["xy"]+e[1]**2*m["yy"]
                w = J.weights(lum, xp, yp, nd)
                tot = np.array([np.sum(w[b == k]*m2[b == k])/np.sum(w[b == k]) for k in range(p.n)])
            if p.kind != "los":
                tot = tot/(4.74047*D)**2
            if np.any(~np.isfinite(tot)) or np.any(tot <= 0):
                raise ValueError("non-positive second moment")
            st = 0 if p.streaming2 is None else p.streaming2
            if np.any(tot-st <= 0):
                raise ValueError("streaming exceeds second moment")
            pred[p.name] = np.sqrt(tot-st)
        return pred, D

    def lnlike(self, pred):
        return {p.name: float(np.sum(ProfileLikelihood._split_normal_lnlike(pred[p.name], p)))
                for p in self.data.profiles}

    def stats(self, pred):
        out = {}
        for p in self.data.profiles:
            err = np.where(pred[p.name] > p.value, p.err_hi, p.err_lo)
            d = (pred[p.name]-p.value)/err
            out[p.name] = dict(mean=float(d.mean()), rms=float(np.sqrt(np.mean(d**2))), chi2=float(np.sum(d**2)))
        return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qobs", type=float, required=True)
    ap.add_argument("--qrem", type=float, default=None)
    ap.add_argument("--inc", type=float, default=J.INC)
    ap.add_argument("--nang", type=int, default=31)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--maxfev", type=int, default=4000, help="calls per Powell round")
    ap.add_argument("--max-rounds", type=int, default=4, help="Powell restarts until -lnpost improves < 0.05")
    ap.add_argument("--start", default=None,
                    help="start point: 'map' (spherical MAP) or a results/rotation/jam_tuned_<name>.json name; "
                         "default: the two original starts (MAP, MAP with beta_inf=-0.4)")
    args = ap.parse_args()
    qrem = args.qobs if args.qrem is None else args.qrem
    tag = args.tag or f"q{args.qobs:.2f}_r{qrem:.2f}_i{args.inc:g}"
    S = Setup(nang=args.nang)
    fam = S.fam
    names = list(fam.names)
    prior = {p.name: p.prior for p in fam.parameters}
    lo = np.array([prior[n].transform(1e-6) for n in names]); hi = np.array([prior[n].transform(1-1e-6) for n in names])
    logp = {"M_star", "M_rem", "M_bh", "a_rem", "r_beta", "delta_r_beta"}
    to_u = lambda x: np.array([np.log10(v) if n in logp else v for n, v in zip(names, x)])
    from_u = lambda u: np.array([10**v if n in logp else v for n, v in zip(names, u)])
    dprior = prior["distance"]

    def objective(u, record=None):
        x = np.clip(from_u(u), lo, hi)
        try:
            pred, D = S.predict(dict(zip(names, x)), args.qobs, qrem, args.inc)
        except (ValueError, FloatingPointError, ZeroDivisionError):
            return 1e30
        ln = sum(S.lnlike(pred).values())-0.5*((D-dprior.mu)/dprior.sigma)**2
        pen = np.sum(np.clip(from_u(u)-hi, 0, None)**2+np.clip(lo-from_u(u), 0, None)**2)*1e6
        return -ln+pen

    x0 = S.x_map.copy()
    t0 = time.perf_counter()
    pred0, _ = S.predict(dict(zip(names, x0)), args.qobs, qrem, args.inc)
    print(f"{tag}: one evaluation {time.perf_counter()-t0:.2f} s; start (spherical MAP) per-dataset (pred-data)/err:")
    for k, v in S.stats(pred0).items():
        print(f"   {k:28s} mean {v['mean']:+6.2f} rms {v['rms']:5.2f}")
    if args.check:
        pd, _ = S.predict(dict(zip(names, x0)), args.qobs, qrem, args.inc, direct=True)
        for p in S.data.profiles:
            print(f"   grid vs direct {p.name:28s} max |rel| {np.max(np.abs(pred0[p.name]/pd[p.name]-1)):.4f}, "
                  f"max |diff|/err {np.max(np.abs(pred0[p.name]-pd[p.name])/p.err_lo):.3f}")
        return
    if args.start is None:
        starts = [x0]
        x1 = x0.copy(); x1[names.index("beta_inf")] = -0.4; starts.append(x1)
    elif args.start == "map":
        starts = [x0]
    else:
        sj = json.loads((ROOT/f"results/rotation/jam_tuned_{args.start}.json").read_text())
        assert sj["names"] == names
        starts = [np.clip(np.array(sj["x"]), lo, hi)]
        tag = f"{tag}_from_{args.start}"
    f0 = objective(to_u(starts[0]))
    print(f"   start {args.start}: -lnpost {f0:.3f}", flush=True)
    best, rounds = None, []
    for s in starts:
        u, fprev, nfev = to_u(s), objective(to_u(s)), 0
        for k in range(args.max_rounds):       # restart Powell (fresh direction set) until it stops improving
            r = minimize(objective, u, method="Powell", options=dict(maxfev=args.maxfev, xtol=1e-4, ftol=1e-7))
            nfev += r.nfev; u = r.x
            print(f"   round {k+1}: -lnpost {r.fun:.3f} ({r.nfev} calls, {time.perf_counter()-t0:.0f} s)", flush=True)
            rounds.append(float(r.fun))
            if fprev-r.fun < 0.05:
                break
            fprev = r.fun
        if best is None or r.fun < best.fun:
            best = r
    xb = np.clip(from_u(best.x), lo, hi)
    # numerical check at the optimum: angular resolution 31 vs 41 (per bin, in units of the error)
    pr31, _ = S.predict(dict(zip(names, xb)), args.qobs, qrem, args.inc)
    nang0 = S.nang; S.nang = 41
    try:
        pr41, _ = S.predict(dict(zip(names, xb)), args.qobs, qrem, args.inc)
        dres = {p.name: float(np.max(np.abs(pr31[p.name]-pr41[p.name])/p.err_lo)) for p in S.data.profiles}
    except ValueError as exc:
        dres = {"failed": str(exc)}
    S.nang = nang0
    print("   nang 31 vs 41, max |diff|/err:", dres, flush=True)
    pred, D = S.predict(dict(zip(names, xb)), args.qobs, qrem, args.inc)
    st = S.stats(pred)
    out = dict(tag=tag, created=time.strftime("%Y-%m-%dT%H:%M:%S"), qobs=args.qobs, qrem=qrem, inc=args.inc,
               nang=args.nang, names=names, x=xb.tolist(), neg_lnpost=float(best.fun),
               lnL=S.lnlike(pred), stats=st, pred={k: v.tolist() for k, v in pred.items()},
               spherical_map=dict(zip(names, map(float, x0))), start=args.start, rounds=rounds, nang_check=dres,
               per_bin="all")
    (ROOT/"results/rotation").mkdir(parents=True, exist_ok=True)
    (ROOT/f"results/rotation/jam_tuned_{tag}.json").write_text(json.dumps(out, indent=1))
    print(f"{tag}: best -lnpost {best.fun:.3f}; parameters (tuned | spherical MAP):")
    for n, v, v0 in zip(names, xb, x0):
        print(f"   {n:14s} {v:12.5g} | {v0:12.5g}")
    for k, v in st.items():
        print(f"   {k:28s} mean {v['mean']:+6.2f} rms {v['rms']:5.2f} chi2 {v['chi2']:.1f}")


if __name__ == "__main__":
    main()
