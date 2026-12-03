"""Per-ring data views for E2 (docs/PLAN_2026-12-03_dr4_outer_members.md v3), baseline selection S1+S2+S3.

Blinding: in rings beyond 2400" the cluster window |dmu| < 1 mas/yr is hidden in every PM panel (vector-point diagram
and |dmu| histogram), so no outer-ring velocity distribution is seen before the freeze. Positions and the CMD of the
window stars are velocity-blind and are shown.

Figures
  plots/dr4_ext_e2_rings_inner.png  rings 300-2400": vector-point diagram (dmu, star-by-star systemic PM removed) with
                                    control windows; |dmu| histogram vs the far-field model (scaled on the
                                    normalisation region); sky positions (off-tail black, tail sectors orange).
  plots/dr4_ext_e2_rings_outer.png  rings 2400-5500": same three panels with |dmu| < 1 hidden, plus the dereddened
                                    CMD of |dmu| < 1 stars (red) and of an equal-area-scaled far-field sample (grey)
                                    with the S3 window.
Usage: PYTHONPATH=src python bin/dr4/plot_e2_rings.py
"""

from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA, OCEN_VSYS_KMS
from ocen_dm.kinematics.outer_gaia import DEFAULT_EDGES
from ocen_dm.kinematics.perspective import systemic_pm_field, systemic_velocity_vector
from ocen_dm.paths import project_root
from ocen_dm.selection.dr4_outer import axis_distance, deredden, position_angle

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
import ext_e2 as E  # noqa: E402

BLIND_R = 2400.0


def main() -> int:
    e1 = json.loads((E.OUT / "e1.json").read_text())
    t = E.load()
    mu = e1["mu_sys"]
    ra, dec = np.asarray(t["ra"], float), np.asarray(t["dec"], float)
    ea, ed = systemic_pm_field(ra, dec, systemic_velocity_vector(OCEN_RA, OCEN_DEC, mu[0], mu[1], OCEN_VSYS_KMS, D), D)
    dx = np.asarray(t["pmra"], float) - ea; dy = np.asarray(t["pmdec"], float) - ed
    dm = np.hypot(dx, dy)
    ras = np.asarray(t["r_deg"], float) * 3600.0
    pa = position_angle(ra, dec); on = axis_distance(pa, E.TAIL_PA) <= E.TAIL_HW
    x = (ra - OCEN_RA) * np.cos(np.radians(OCEN_DEC)); y = dec - OCEN_DEC
    g0, c0, _ = deredden(ra, dec, t["phot_g_mean_mag"], t["bp_rp"])
    s = E.selections(t, e1, g0, c0)["S1S2S3"]
    tm = s & ~on & (ras >= 3 * 3600)
    cen = np.array([np.median(dx[tm]), np.median(dy[tm])]); ctrl = E.windows(cen)
    bins = np.arange(0, 10.01, 0.25); bc = 0.5 * (bins[1:] + bins[:-1])
    ht = np.histogram(dm[tm], bins)[0].astype(float)
    C = e1["cmd"]; gg = np.linspace(*C["g0_range"], 200)
    rr = np.interp(gg, C["nodes_g0"], C["nodes_ridge"])
    hw = 3 * np.sqrt(np.interp(gg, C["nodes_g0"], C["nodes_width"]) ** 2 + C["reddening_spread"] ** 2)
    # unselected-by-S3 sample for the CMD panel (S1+S2 only), so the window's effect is visible
    s12 = E.selections(t, e1, g0, c0)["S1S2"]
    far12 = s12 & ~on & (ras >= 3 * 3600)
    area_far = np.pi * (4.5 ** 2 - 3.0 ** 2) / 2                      # half the annulus survives the bipolar mask

    for which, edges in (("inner", DEFAULT_EDGES), ("outer", E.OUTER_EDGES)):
        n = len(edges) - 1; ncol = 3 if which == "inner" else 4
        fig, ax = plt.subplots(n, ncol, figsize=(4.2 * ncol, 3.4 * n), squeeze=False)
        for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
            ring = (ras >= lo) & (ras < hi)
            m = s & ~on & ring
            blind = hi > BLIND_R
            show = m & ~(blind & (dm < E.CL_R))
            a = ax[i, 0]
            a.scatter(dx[show], dy[show], s=2 if m.sum() < 3000 else 0.5, c="k", alpha=0.6, rasterized=True)
            for c in ctrl:
                a.add_patch(Circle(c, E.CL_R, fill=False, ec="C0", lw=0.8))
            a.add_patch(Circle((0, 0), E.CL_R, fill=blind, fc="0.75", ec="r", lw=0.8))
            a.set_xlim(-12, 8); a.set_ylim(-6, 14); a.set_aspect("equal")
            a.set_title(f"{lo:.0f}-{hi:.0f}\": N={m.sum()} (off-tail)" + (" [|dmu|<1 hidden]" if blind else ""), fontsize=9)
            a.set_xlabel("dmu_a* [mas/yr]", fontsize=8); a.set_ylabel("dmu_d [mas/yr]", fontsize=8)
            # |dmu| histogram vs model
            ho = np.histogram(dm[m], bins)[0].astype(float)
            nm = bc >= E.NORM[0]; sc = ho[nm].sum() / ht[nm].sum() if ht[nm].sum() else np.nan
            a = ax[i, 1]
            vis = ~(blind & (bc < E.CL_R))
            a.step(bc[vis], ho[vis], where="mid", color="k", label="observed")
            a.plot(bc, sc * ht, "r-", lw=0.9, label="far-field model")
            if blind:
                a.axvspan(0, E.CL_R, color="0.85")
            a.set_yscale("log"); a.set_ylim(0.5, None); a.set_xlabel("|dmu| [mas/yr]", fontsize=8); a.legend(fontsize=7)
            # sky
            a = ax[i, 2]
            a.scatter(x[m & (dm < 1.5) & ~blind] if False else x[s & ~on & ring], y[s & ~on & ring], s=0.5, c="k", rasterized=True)
            a.scatter(x[s & on & ring], y[s & on & ring], s=0.5, c="C1", rasterized=True)
            lim = hi / 3600 * 1.05; a.set_xlim(lim, -lim); a.set_ylim(-lim, lim); a.set_aspect("equal")
            a.set_xlabel("x (E) [deg]", fontsize=8); a.set_ylabel("y (N) [deg]", fontsize=8)
            a.set_title("sky: off-tail (black), tail sectors (orange)", fontsize=8)
            if which == "outer":
                a = ax[i, 3]
                ring_area = np.pi * ((hi / 3600) ** 2 - (lo / 3600) ** 2) / 2
                win = s12 & ~on & ring & (dm < E.CL_R)
                fw = far12 & (dm < E.CL_R)
                a.scatter(c0[fw], g0[fw], s=1, c="0.6", alpha=min(1.0, 3 * ring_area / area_far) + 0.05,
                          label=f"far field |dmu|<1 (x{ring_area / area_far:.2f} area)", rasterized=True)
                a.scatter(c0[win], g0[win], s=5, c="r", label=f"ring |dmu|<1 (S1+S2): {win.sum()}")
                a.plot(rr - hw, gg, "b--", lw=0.7); a.plot(rr + hw, gg, "b--", lw=0.7)
                a.set_xlim(-0.2, 2.2); a.set_ylim(20.6, 12.5); a.legend(fontsize=6, loc="lower left")
                a.set_xlabel("(BP-RP)0", fontsize=8); a.set_ylabel("G0", fontsize=8)
                a.set_title("CMD (S3 window dashed)", fontsize=8)
        fig.suptitle(f"DR4 rings, S1+S2+S3, tail mask PA {E.TAIL_PA:.0f}+-{E.TAIL_HW:.0f} deg; control windows blue, cluster window red",
                     fontsize=11)
        fig.tight_layout(rect=(0, 0, 1, 0.985))
        fig.savefig(project_root() / "plots" / f"dr4_ext_e2_rings_{which}.png", dpi=85)
        print(which, "done", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
