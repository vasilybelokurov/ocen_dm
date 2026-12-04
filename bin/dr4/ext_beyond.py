"""Is omega Cen detected beyond 5500"? Counts only, no dispersion fit (step 1 of the 2026-12-04 proposal).

Rings 4500-5500" (reference: last fitted ring), 5500-7000", 7000-9000", 9000-10800" (2.5-3 deg; the far template
starts at 3 deg). Selection = the adopted one (Q_DR4, G < 20.5, S1 error < 0.091 mas/yr, S2 parallax, S3 CMD), as in
bin/dr4/ext_e2.py. PM offset dmu = mu - mu_sys(star) (perspective included). Two sector sets: off-tail (tail mask
PA 120 +- 45 deg excluded) and tail sectors.
Field prediction in a PM window: N_obs(norm) x W_F(window) / W_F(norm), norm = 2.5 <= |dmu| < 10 minus the control
windows; F = off-tail template at 3-4.5 deg, weighted w = exp(lambda db) so that its mean Galactic-latitude offset
equals that of the ring's field stars (|dmu| > 2), as for the adopted template (bin/dr4/ext_rings_btilt.py).
Windows: cluster |dmu| < W (W = 0.6 and 1.0 mas/yr) and 5 control windows of the same radius (cluster position
rotated about the field centroid by 60..300 deg) -> control pulls validate the prediction in each ring.
Output: printed table, results/dr4/ext/beyond.json, plots/dr4_ext_beyond.png (|dmu| histogram data vs field, residuals).
Usage: PYTHONPATH=src python bin/dr4/ext_beyond.py
"""
from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA, OCEN_VSYS_KMS
from ocen_dm.kinematics.perspective import systemic_pm_field, systemic_velocity_vector
from ocen_dm.paths import project_root
from ocen_dm.selection.dr4_outer import axis_distance, deredden, galactic_offsets, position_angle

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
import ext_e2 as E  # noqa: E402
from ext_e1 import load  # noqa: E402
from ext_rings_btilt import tilt  # noqa: E402

RINGS = [(4500, 5500), (5500, 7000), (7000, 9000), (9000, 10800)]
WIN = (0.6, 1.0)


def wcount(dx, dy, w, ctrl, W):
    dm = np.hypot(dx, dy)
    inw = [np.hypot(dx - c[0], dy - c[1]) < W for c in ctrl]
    anyc = np.any(inw, axis=0); norm = (dm >= E.NORM[0]) & (dm < E.NORM[1]) & ~anyc
    s = lambda m: float(np.sum(w[m]))
    return {"norm": s(norm), "cl": s(dm < W), "ctrl": [s(m) for m in inw], "n_eff_norm": float(np.sum(w[norm]) ** 2 / max(np.sum(w[norm] ** 2), 1e-9))}


def main() -> int:
    e1 = json.loads((E.OUT / "e1.json").read_text())
    t = load()
    mu = tuple(e1["mu_sys"])
    ra, dec = np.asarray(t["ra"], float), np.asarray(t["dec"], float)
    v = systemic_velocity_vector(OCEN_RA, OCEN_DEC, mu[0], mu[1], OCEN_VSYS_KMS, D)
    ea, ed = systemic_pm_field(ra, dec, v, D)
    dx = np.asarray(t["pmra"], float) - ea; dy = np.asarray(t["pmdec"], float) - ed
    ras = np.asarray(t["r_deg"], float) * 3600
    on = axis_distance(position_angle(ra, dec), E.TAIL_PA) <= E.TAIL_HW
    g0, c0, _ = deredden(ra, dec, t["phot_g_mean_mag"], t["bp_rp"])
    sel = E.selections(t, e1, g0, c0)["S1S2S3"]
    db = galactic_offsets(ra, dec)[1]
    tm = sel & ~on & (ras >= 3 * 3600)
    cen = np.array([np.median(dx[tm]), np.median(dy[tm])]); ctrl = E.windows(cen)
    res = {"rings": RINGS, "windows": WIN, "rows": []}
    print(f"template stars {tm.sum()}, field centroid {np.round(cen, 2)}")
    print(" sector  ring        W  |  N_ring  obs_cl  field_pred      excess    z  | ctrl obs/pred  pull")
    hists = {}
    for sector, smask in (("offtail", ~on), ("tail", on)):
        for lo, hi in RINGS:
            m = sel & smask & (ras >= lo) & (ras < hi)
            fld = m & (np.hypot(dx, dy) > 2)
            w = tilt(db[tm], float(np.mean(db[fld])))
            for W in WIN:
                F = wcount(dx[tm], dy[tm], w, ctrl, W)
                O = wcount(dx[m], dy[m], np.ones(m.sum()), ctrl, W)
                s = O["norm"] / F["norm"]
                fe = lambda wt: np.sqrt(1 / max(O["norm"], 1) + 1 / max(wt, 1e-9) * (F["norm"] / F["n_eff_norm"]) / F["norm"] * F["norm"] + 1 / F["n_eff_norm"])
                p = s * F["cl"]; pe = p * np.sqrt(1 / max(O["norm"], 1) + 1 / max(F["cl"], 1) + 1 / F["n_eff_norm"])
                pc = s * sum(F["ctrl"]); pce = pc * np.sqrt(1 / max(O["norm"], 1) + 1 / max(sum(F["ctrl"]), 1) + 1 / F["n_eff_norm"])
                oc = int(round(sum(O["ctrl"])))
                z = E.zpois(int(O["cl"]), p, pe); zc = E.zpois(oc, pc, pce)
                row = dict(sector=sector, ring=[lo, hi], W=W, n=int(m.sum()), obs=int(O["cl"]), pred=p, pred_err=pe,
                           excess=O["cl"] - p, excess_err=float(np.sqrt(O["cl"] + pe ** 2)), z=z, ctrl_obs=oc, ctrl_pred=pc, ctrl_pull=zc)
                res["rows"].append(row)
                print(f" {sector:7s} {lo:5d}-{hi:5d} {W:.1f} | {m.sum():6d}  {O['cl']:5.0f}  {p:7.1f}+-{pe:4.1f}  {O['cl'] - p:6.1f}+-{row['excess_err']:4.1f}"
                      f" {z:+5.1f} | {oc:4d}/{pc:6.1f}  {zc:+.1f}")
            bins = np.arange(0, 10.01, 0.2)
            hists[(sector, lo)] = (np.histogram(np.hypot(dx[m], dy[m]), bins)[0],
                                   np.histogram(np.hypot(dx[tm], dy[tm]), bins, weights=w)[0], bins)
    (E.OUT / "beyond.json").write_text(json.dumps(res, indent=1, default=float))
    fig, ax = plt.subplots(2, 4, figsize=(18, 6.5), sharex=True, gridspec_kw={"height_ratios": [3, 1.2]})
    for j, (lo, hi) in enumerate(RINGS):
        ho, ht, bins = hists[("offtail", lo)]; bc = 0.5 * (bins[1:] + bins[:-1])
        nm = (bc >= E.NORM[0]); sc = ho[nm].sum() / ht[nm].sum(); hp = sc * ht
        ax[0, j].step(bc, ho, where="mid", color="k", label="data (off-tail)")
        ax[0, j].plot(bc, hp, "r-", label="field model (tilted 3-4.5 deg)")
        ax[0, j].set_yscale("log"); ax[0, j].set_title(f'{lo}-{hi}" off-tail'); ax[0, j].axvspan(0, 0.6, color="0.9")
        ax[1, j].plot(bc, (ho - hp) / np.sqrt(np.maximum(hp, 1)), "k.", ms=4); ax[1, j].axhline(0, color="r", lw=0.6)
        ax[1, j].set_ylim(-5, 8); ax[1, j].set_xlabel("|dmu| [mas/yr]")
    ax[0, 0].legend(fontsize=8); ax[0, 0].set_ylabel("stars per 0.2 mas/yr"); ax[1, 0].set_ylabel("(obs-model)/sqrt(model)")
    fig.suptitle("Beyond 5500\": stars at the cluster proper motion vs the field model (off-tail sectors)")
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_ext_beyond.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
