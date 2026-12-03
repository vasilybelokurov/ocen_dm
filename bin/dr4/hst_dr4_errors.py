"""Step 1b: Gaia DR4 PM errors vs HST (oMEGACat, Haeberle+2025) on the same stars, for stars passing Q_DR4.

Match: epoch offset (-0.045, -0.105)" = peak of the AGIS-HST pair-offset histogram (the median of a crowded first pass is
biased), then nearest HST star with a finite PM within 0.04". HST PMs are relative: the median difference is removed.
Finding (2026-12-03): only 213 Q_DR4 stars have an HST PM (47 HST-hq): the HST footprint ends at ~345-470" and Q_DR4
keeps 5-28 % of stars there; bright Q_DR4 stars are saturated in HST (f625w ~13-15). Per bin we compare the robust sd of
the PM difference with the quoted errors added in quadrature, and fit Gaia = A HST + b to rule out a scale mismatch.
Outputs: results/dr4/hst_dr4_errors.json, plots/dr4_hst_errors.png (difference vs quoted error, data + 1:1 line).
Usage: PYTHONPATH=src python bin/dr4/hst_dr4_errors.py
"""

from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from scipy.spatial import cKDTree

from ocen_dm.cluster import OCEN_DEC, OCEN_RA
from ocen_dm.paths import data_dir, project_root, raw_dir

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from dr4_rings import g_mag, quality  # noqa: E402

OFFSET = (-0.045, -0.105)   # arcsec, Gaia minus HST position (from the pair-offset histogram peak, 0.01" bins)
BINS = {"G<16": ("G", 0, 16), "G16-17.5": ("G", 16, 17.5), "G17.5-18.5": ("G", 17.5, 18.5), "G>18.5": ("G", 18.5, 30),
        "R<300": ("R", 0, 300), "R300-460": ("R", 300, 460)}


def main() -> int:
    g = Table.read(data_dir() / "raw" / "gaia_dr4" / "ocen_dr4_agis.fits")
    g = g[(np.asarray(g["r_deg"], float) < 0.15) & quality(g, "dr4")]
    h = Table.read(raw_dir() / "omegacat_vi_kinematics" / "catalog_and_selections.fits")
    cd = np.cos(np.radians(OCEN_DEC))
    hx = (np.asarray(h["RA"], float) - OCEN_RA) * cd * 3600; hy = (np.asarray(h["DEC"], float) - OCEN_DEC) * 3600
    ok = np.isfinite(hx) & np.isfinite(hy) & np.isfinite(np.asarray(h["pmra_corrected"], float))
    h, hx, hy = h[ok], hx[ok], hy[ok]
    gx = (np.asarray(g["ra"], float) - OCEN_RA) * cd * 3600; gy = (np.asarray(g["dec"], float) - OCEN_DEC) * 3600
    d, j = cKDTree(np.column_stack([hx, hy])).query(np.column_stack([gx - OFFSET[0], gy - OFFSET[1]]), distance_upper_bound=0.04)
    m = np.isfinite(d); gg, hh = g[m], h[j[m]]
    G, R = g_mag(gg), np.hypot(gx, gy)[m]; hq = np.asarray(hh["selection_hq_astrometry"], float) > 0
    GA = np.c_[np.asarray(gg["pmra"], float), np.asarray(gg["pmdec"], float)]
    HA = np.c_[np.asarray(hh["pmra_corrected"], float), np.asarray(hh["pmdec_corrected"], float)]
    X = np.c_[HA, np.ones(len(HA))]; coef = np.linalg.lstsq(X, GA, rcond=None)[0]
    dz = GA - HA; dz -= np.median(dz, 0)
    eq = np.sqrt(np.c_[gg["pmra_error"], gg["pmdec_error"]].astype(float) ** 2
                 + np.c_[hh["pmra_corrected_err"], hh["pmdec_corrected_err"]].astype(float) ** 2)
    res = {"n_q_dr4_r540": int(len(g)), "n_with_hst_pm": int(m.sum()), "n_hst_hq": int(hq.sum()),
           "A": coef[:2].T.round(4).tolist(), "bins": {}}
    print(f"Q_DR4 stars R<540\": {len(g)}; with HST PM: {m.sum()} (HST hq {hq.sum()})")
    print("Gaia = A HST + b, A =", coef[:2].T.round(3).tolist(), "(no scale/rotation mismatch if ~identity)")
    print(" bin        |   N  med R  med f625w | robust sd(dmu)  quoted (quad)  ratio")
    for nm, (kind, lo, hi) in BINS.items():
        x = G if kind == "G" else R; s = (x >= lo) & (x < hi)
        sd = float(1.4826 * np.median(np.abs(dz[s]))); qe = float(np.median(eq[s]))
        res["bins"][nm] = {"n": int(s.sum()), "med_r": float(np.median(R[s])), "sd": sd, "quoted": qe}
        print(f"{nm:11s} | {s.sum():4d}  {np.median(R[s]):4.0f}   {np.nanmedian(np.asarray(hh['f625w'], float)[s]):5.1f}   |"
              f"    {sd:.3f}         {qe:.3f}       {sd / qe:.1f}")
    (project_root() / "results" / "dr4" / "hst_dr4_errors.json").write_text(json.dumps(res, indent=1))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    for k, (nm, b) in enumerate(res["bins"].items()):
        ax[0].plot(b["quoted"], b["sd"], "o", color=f"C{k}", label=f'{nm} (N {b["n"]})')
    xx = np.array([0, 0.4]); ax[0].plot(xx, xx, "k-", lw=0.8, label="errors right")
    ax[0].set_xlabel("quoted error, Gaia (+) HST [mas/yr]"); ax[0].set_ylabel("robust sd of Gaia - HST [mas/yr]")
    ax[0].legend(fontsize=7); ax[0].set_xlim(0, 0.4); ax[0].set_ylim(0, 0.4)
    ax[1].scatter(R, np.abs(dz[:, 0]) / eq[:, 0], s=6, c=G, cmap="viridis"); ax[1].axhline(1, color="k", lw=0.8)
    ax[1].set_yscale("log"); ax[1].set_xlabel("R [arcsec]"); ax[1].set_ylabel("|dmu_ra| / quoted error (colour: G)")
    fig.suptitle("Gaia DR4 (Q_DR4) vs HST oMEGACat on the same stars")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_hst_errors.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
