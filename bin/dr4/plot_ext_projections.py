"""Clearest per-ring projections of the DR4 ring data: omega Cen + field vs radius (unblinded, user decision).

Per ring (rows; edges 300-5500"), stars of bin/dr4/ext_rings_unblinded.py (variant given on the command line, default
A = all azimuths; S2+S3 selection, production error ceiling), PMs relative to the star-by-star systemic PM projected on
the local radial (R) / tangential (T) axes:
  col 1  vector-point diagram in equatorial axes (dmu_a*, dmu_d), wide: the field is one cloud ~6 mas/yr from the
         cluster (in R/T axes it would smear into a ring because the offset rotates with position angle)
  col 2  zoom (+-2 mas/yr), R/T axes
  col 5  |dmu| histogram (all stars): cluster spike vs field; model = per-star error-convolved cluster (Monte Carlo)
         + template |dmu| (rotation invariant) scaled to the fitted counts
  col 3  mu_R histogram of stars with |mu_T| < 1, log counts
  col 4  mu_T histogram of stars with |mu_R| < 1, log counts
Overlay in cols 3-4: field = far-field template (3-4.5 deg, same selection, error ceiling of the ring) projected on
the R/T axes of randomly drawn ring-star position angles, scaled to the fitted field count f_field x N; cluster = the
fitted Gaussian (sigma, mean) convolved with each star's error (sum over the ring stars' errors, weighted to the fitted
cluster count), restricted to the same strip. This is a visual overlay of the fitted model, not a new fit.
Output: plots/dr4_ext_projections_<variant>.png
Usage: PYTHONPATH=src python bin/dr4/plot_ext_projections.py [A|M|T]
"""

from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from scipy.special import erf

from ocen_dm.cluster import OCEN_DISTANCE_KPC as D
from ocen_dm.kinematics.outer_profile import load_members
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import processed_dir, project_root

OUT = project_root() / "results" / "dr4" / "ext"
TMP = processed_dir() / "dr4"


def gauss_strip(x, mu, s, other_mu, other_s, half=1.0):
    """Density in x of a 2D Gaussian, times the probability that the other coordinate lies within +-half."""
    px = np.exp(-0.5 * ((x - mu) / s) ** 2) / (np.sqrt(2 * np.pi) * s)
    po = 0.5 * (erf((half - other_mu) / (np.sqrt(2) * other_s)) - erf((-half - other_mu) / (np.sqrt(2) * other_s)))
    return px * po


def main(variant: str = "A") -> int:
    res = json.loads((OUT / "rings_ext.json").read_text())
    mu_sys = tuple(res["config"]["mu_sys"])
    rings = Table.read(OUT / f"rings_ext_{variant}.ecsv")
    s = load_members(TMP / f"ext_members_{variant}.ecsv", exact=True, distance_kpc=D, mu_sys=mu_sys)
    rp, sp = published_profile()
    err = 0.5 * (s.err_r + s.err_t)
    keep = err < 0.4 * np.interp(s.r_arcsec, rp, sp)

    # far-field template (same construction as ext_rings_unblinded): rebuild from the saved selection
    sys.path.insert(0, str(project_root() / "bin" / "dr4"))
    import ext_rings_unblinded as U  # noqa: E402
    import ext_e1  # noqa: E402
    import ext_e2 as E  # noqa: E402
    from ocen_dm.selection.dr4_outer import axis_distance, deredden, position_angle
    e1 = json.loads((OUT / "e1.json").read_text())
    t = ext_e1.load()
    r = np.asarray(t["r_deg"], float)
    on = axis_distance(position_angle(t["ra"], t["dec"]), E.TAIL_PA) <= E.TAIL_HW
    g0, c0, _ = deredden(t["ra"], t["dec"], t["phot_g_mean_mag"], t["bp_rp"])
    s23 = U._s23_without_s1(t, e1, g0, c0)
    tmpl = U.template_table(t[s23 & ~on & (r >= 3.0)], mu_sys)
    ta, td, te = (np.asarray(tmpl[c], float) for c in ("mu_a", "mu_d", "pm_error"))

    rng = np.random.default_rng(3)
    n = len(rings)
    fig, ax = plt.subplots(n, 5, figsize=(21, 3.1 * n), squeeze=False)
    bins = np.arange(-6, 6.01, 0.2); bc = 0.5 * (bins[1:] + bins[:-1]); bw = bins[1] - bins[0]
    for i, row in enumerate(rings):
        lo, hi = row["r_lower"], row["r_upper"]
        m = keep & (s.r_arcsec >= lo) & (s.r_arcsec < hi)
        R, T = s.mu_r[m], s.mu_t[m]; eR, eT = s.err_r[m], s.err_t[m]
        N = int(m.sum()); Nf = row["f_field"] * N; Nc = N - Nf
        # field: template stars within the ring's error ceiling, rotated to random ring-star PAs
        emax = float(np.max(err[m])); sel = te <= emax
        x_t = ta[sel]; y_t = td[sel]
        # ring-star position angles from their (R, T) basis: recover via the stored radial unit vector
        xs = s.mu_a[m]; ys = s.mu_d[m]
        # invert mu_r = a c + d s, mu_t = -a s + d c  ->  a = c R - s T, d = s R + c T
        cos_p = (xs * R + ys * T) / np.maximum(R ** 2 + T ** 2, 1e-12)
        sin_p = (ys * R - xs * T) / np.maximum(R ** 2 + T ** 2, 1e-12)
        k = rng.integers(0, N, size=len(x_t))
        fR = x_t * cos_p[k] + y_t * sin_p[k]; fT = -x_t * sin_p[k] + y_t * cos_p[k]
        # cluster: per-star convolved Gaussian
        sR, sT, mR, mT = row["sigma_pmr"], row["sigma_pmt"], row["mean_pmr"], row["mean_pmt"]
        cR = np.zeros_like(bc); cT = np.zeros_like(bc)
        for er, et in zip(eR, eT):
            tr_, tt_ = np.hypot(sR, er), np.hypot(sT, et)
            cR += gauss_strip(bc, mR, tr_, mT, tt_); cT += gauss_strip(bc, mT, tt_, mR, tr_)
        cR *= Nc / N * bw; cT *= Nc / N * bw
        stripR, stripT = np.abs(T) < 1, np.abs(R) < 1
        fsR = np.histogram(fR[np.abs(fT) < 1], bins)[0] * Nf / len(fR)
        fsT = np.histogram(fT[np.abs(fR) < 1], bins)[0] * Nf / len(fT)

        a = ax[i, 0]
        a.scatter(xs, ys, s=1.5 if N < 3000 else 0.4, c="k", alpha=0.5, rasterized=True)
        a.set_xlim(-12, 8); a.set_ylim(-6, 14); a.set_aspect("equal")
        a.set_ylabel(f"{lo:.0f}-{hi:.0f}\"\ndmu_d [mas/yr]", fontsize=9); a.set_xlabel("dmu_a* [mas/yr]", fontsize=8)
        a.set_title(f"N={N}, cluster {Nc:.0f}, field {Nf:.0f}", fontsize=9)
        a = ax[i, 1]
        a.scatter(R, T, s=3 if N < 3000 else 1, c="k", alpha=0.5, rasterized=True)
        a.add_patch(plt.Circle((mR, mT), 2 * np.hypot(sR, np.median(eR)), fill=False, ec="r", lw=0.8))
        a.set_xlim(-2, 2); a.set_ylim(-2, 2); a.set_aspect("equal")
        a.set_title(f"zoom; red: 2 x (sigma (+) median err)", fontsize=8)
        for a, data, cl, fl, lab, sg in ((ax[i, 2], R[stripR], cR, fsR, "mu_R  (|mu_T|<1)", sR),
                                         (ax[i, 3], T[stripT], cT, fsT, "mu_T  (|mu_R|<1)", sT)):
            h = np.histogram(data, bins)[0]
            a.errorbar(bc, h, np.sqrt(np.maximum(h, 1)), fmt="k.", ms=3, lw=0.6)
            a.plot(bc, fl, "b-", lw=0.9, label="field")
            a.plot(bc, cl, "r-", lw=0.9, label=f"cluster (sigma {sg:.3f})")
            a.plot(bc, cl + fl, "m--", lw=0.9, label="total")
            a.set_yscale("log"); a.set_ylim(0.3, 3 * max(h.max(), 1)); a.set_xlim(-6, 6)
            a.set_title(lab, fontsize=9); a.legend(fontsize=6, loc="upper left")
        # |dmu| histogram with model
        a = ax[i, 4]
        rb = np.arange(0, 10.01, 0.2); rc = 0.5 * (rb[1:] + rb[:-1])
        h = np.histogram(np.hypot(R, T), rb)[0]
        kk = rng.integers(0, N, size=200000)
        mcR = mR + rng.normal(size=kk.size) * np.hypot(sR, eR[kk]); mcT = mT + rng.normal(size=kk.size) * np.hypot(sT, eT[kk])
        hc = np.histogram(np.hypot(mcR, mcT), rb)[0] * Nc / kk.size
        hf = np.histogram(np.hypot(x_t, y_t), rb)[0] * Nf / len(x_t)
        a.errorbar(rc, h, np.sqrt(np.maximum(h, 1)), fmt="k.", ms=3, lw=0.6)
        a.plot(rc, hf, "b-", lw=0.9, label="field"); a.plot(rc, hc, "r-", lw=0.9, label="cluster")
        a.plot(rc, hc + hf, "m--", lw=0.9, label="total")
        a.set_yscale("log"); a.set_ylim(0.3, 3 * max(h.max(), 1)); a.set_xlim(0, 10)
        a.set_title("|dmu| (all stars)", fontsize=9); a.legend(fontsize=6)
    for j, lab in enumerate(("dmu_a* [mas/yr]", "mu_R [mas/yr]", "mu_R [mas/yr]", "mu_T [mas/yr]", "|dmu| [mas/yr]")):
        ax[-1, j].set_xlabel(lab)
    fig.suptitle(f"DR4 rings, variant {variant} ({ {'A': 'all azimuths', 'M': 'off-tail', 'T': 'tail sectors'}[variant[0]] }), "
                 "S2+S3 + error ceiling; PMs relative to the local systemic PM", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.99))
    fig.savefig(project_root() / "plots" / f"dr4_ext_projections_{variant}.png", dpi=80)
    print("saved", variant)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1] if len(sys.argv) > 1 else "A"))
