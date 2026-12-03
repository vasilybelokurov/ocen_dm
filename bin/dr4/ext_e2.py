"""E2 / V1 of docs/PLAN_2026-12-03_dr4_outer_members.md (v3): field-model fidelity out of radius, counts only.

No dispersion is computed. The field model F is the empirical distribution of the PM offset vector
dmu = mu - mu_sys(star) (star-by-star systemic PM incl. perspective) of the template stars. A region's field counts in
any PM window are predicted as

    N_pred(window) = N_obs(norm) * n_F(window) / n_F(norm),

where "norm" is the PM normalisation region (2.5 <= |dmu| < 10 mas/yr, minus every control window), so the windows
tested are never used for the normalisation.

Tests
  T1  out of radius: F from 3.0-4.5 deg predicts 2.0-3.0 and 1.0-2.0 deg; F from 3.75-4.5 deg predicts 3.0-3.75 deg.
      Windows: the cluster window |dmu| < 1 (tails/cluster expected there at 1-3 deg -> an indicator, not a gate) and
      the control windows.
  T2  in-ring control windows (binding gate): radius-1 mas/yr windows centred on the cluster position rotated about
      the field centroid by 60, 120, ..., 300 deg (same offset from the field centroid as the cluster), in every
      production ring (300-2400") and every candidate outer ring (2400-5500"). Pass: |pull| < 3 per ring and
      chi^2 across rings consistent with dof (p > 0.0027).
  T3  contrast forecast for the candidate outer rings: N_obs - N_pred in |dmu| < 1 (counts only).

Selection (frozen definitions from E1, applied identically to rings and template; tail mask on both):
  Q_DR4, G < 20.5; S1 mean PM error 0.5 (pmra_error + pmdec_error) < 0.091 mas/yr; S2 one-sided parallax cut
  plx - bias > plx_c + 3 k(G) sigma_plx removed; S3 |(BP-RP)0 - ridge(G0)| < 3 sqrt(w(G0)^2 + s_red^2) within the
  node range of G0; tail mask: bipolar axis PA 120 deg (E1: 124+-4 / 116+-4 / 120+-9), half-width 45 deg.
  Variants: S1 only; S1+S2; S1+S2+S3 (baseline). No (G, colour) or latitude reweighting here (next ladder step).

Outputs: results/dr4/ext/e2.json, plots/dr4_ext_e2.png.
Usage: PYTHONPATH=src python bin/dr4/ext_e2.py
"""

from __future__ import annotations

import json
import subprocess
import sys
from datetime import datetime, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2 as chi2_dist, norm as norm_dist, poisson

from ocen_dm.cluster import OCEN_DEC, OCEN_DISTANCE_KPC as D, OCEN_RA, OCEN_VSYS_KMS
from ocen_dm.kinematics.outer_gaia import DEFAULT_EDGES
from ocen_dm.kinematics.perspective import systemic_pm_field, systemic_velocity_vector
from ocen_dm.paths import project_root
from ocen_dm.selection.dr4_outer import axis_distance, deredden, position_angle

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from ext_e1 import load  # noqa: E402

OUT = project_root() / "results" / "dr4" / "ext"
TAIL_PA, TAIL_HW = 120.0, 45.0
S1_MAX = 0.091
OUTER_EDGES = np.array([2400.0, 3000.0, 3700.0, 4500.0, 5500.0])
NORM = (2.5, 10.0)
CL_R = 1.0
CTRL_ANGLES = np.arange(60, 301, 60)


def selections(t, e1, g0, c0) -> dict:
    g = np.asarray(t["phot_g_mean_mag"], float)
    pme = 0.5 * (np.asarray(t["pmra_error"], float) + np.asarray(t["pmdec_error"], float))
    s1 = pme < S1_MAX
    P = e1["parallax"]
    kg = np.array([x[2] for x in P["k_by_g"]], float)
    gmid = np.array([13.5, 16.0, 17.5, 18.5, 19.5, 20.25])            # mid-points of the E1 k(G) bins
    k = np.interp(g, gmid, kg)
    plx = np.asarray(t["parallax"], float) - np.asarray(t["tentative_parallax_bias"], float)
    s2 = ~(plx > P["plx_c"] + 3.0 * k * np.asarray(t["parallax_error"], float))      # NaN parallax kept
    C = e1["cmd"]
    rid = np.interp(g0, C["nodes_g0"], C["nodes_ridge"]); w = np.interp(g0, C["nodes_g0"], C["nodes_width"])
    hw = 3.0 * np.sqrt(w ** 2 + C["reddening_spread"] ** 2)
    s3 = (g0 >= C["g0_range"][0]) & (g0 <= C["g0_range"][1]) & np.isfinite(c0) & (np.abs(c0 - rid) < hw)
    return {"S1": s1, "S1S2": s1 & s2, "S1S2S3": s1 & s2 & s3}


def windows(centroid: np.ndarray) -> list[np.ndarray]:
    """Control-window centres: the cluster (dmu = 0) rotated about the field centroid."""
    v = -centroid
    out = []
    for a in np.radians(CTRL_ANGLES):
        R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
        out.append(centroid + R @ v)
    return out


def counts(dx, dy, ctrl) -> dict:
    dm = np.hypot(dx, dy)
    inw = [np.hypot(dx - c[0], dy - c[1]) < CL_R for c in ctrl]
    anyc = np.any(inw, axis=0)
    norm = (dm >= NORM[0]) & (dm < NORM[1]) & ~anyc
    return {"norm": int(norm.sum()), "cl": int((dm < CL_R).sum()), "ctrl": [int(m.sum()) for m in inw]}


def zpois(o: int, p: float, e: float) -> float:
    """Signed Gaussian-equivalent z of an observed count o given prediction p +- e: exact Poisson tail (mid-p) for
    p < 30, Gaussian (Poisson + prediction variance) otherwise."""
    if not np.isfinite(p):
        return float("nan")
    if p >= 30:
        return float((o - p) / np.sqrt(p + e ** 2))
    if o >= p:
        tail = poisson.sf(o, p) + 0.5 * poisson.pmf(o, p)
        return float(min(norm_dist.isf(tail), 8.0))
    tail = poisson.cdf(o - 1, p) + 0.5 * poisson.pmf(o, p)
    return float(-min(norm_dist.isf(tail), 8.0))


def predict(obs: dict, tmpl: dict) -> dict:
    """Predicted counts + errors (observed-norm Poisson and template Poisson both propagated)."""
    s = obs["norm"] / tmpl["norm"]
    def one(nt):
        p = s * nt
        e = p * np.sqrt(1 / max(obs["norm"], 1) + 1 / max(nt, 1) + 1 / tmpl["norm"])
        return float(p), float(e)
    cl = one(tmpl["cl"]); ct = [one(n) for n in tmpl["ctrl"]]
    ctrl_tot = (float(sum(p for p, _ in ct)), float(s * sum(tmpl["ctrl"]) * np.sqrt(1 / max(obs["norm"], 1) + 1 / max(sum(tmpl["ctrl"]), 1) + 1 / tmpl["norm"])))
    o_tot = sum(obs["ctrl"])
    if obs["norm"] == 0:                                   # no field stars to normalise on: untestable
        pull, pulls = float("nan"), [float("nan")] * len(ct)
    else:
        pull = zpois(o_tot, *ctrl_tot)
        pulls = [zpois(o, p, e) for o, (p, e) in zip(obs["ctrl"], ct)]
    return {"obs": obs, "pred_cl": cl, "pred_ctrl": ct, "ctrl_obs_total": o_tot, "ctrl_pred_total": ctrl_tot,
            "ctrl_pull_total": float(pull), "ctrl_pulls": [float(x) for x in pulls],
            "ctrl_ratio": float(o_tot / ctrl_tot[0]) if ctrl_tot[0] > 0 else np.nan,
            "cl_excess": float(obs["cl"] - cl[0]), "cl_excess_err": float(np.sqrt(obs["cl"] + cl[1] ** 2))}


def main() -> int:
    e1 = json.loads((OUT / "e1.json").read_text())
    t = load()
    print("sample", len(t), flush=True)
    mu = tuple(e1["mu_sys"])
    ra, dec = np.asarray(t["ra"], float), np.asarray(t["dec"], float)
    v = systemic_velocity_vector(OCEN_RA, OCEN_DEC, mu[0], mu[1], OCEN_VSYS_KMS, D)
    ea, ed = systemic_pm_field(ra, dec, v, D)
    dx = np.asarray(t["pmra"], float) - ea; dy = np.asarray(t["pmdec"], float) - ed
    r = np.asarray(t["r_deg"], float); ras = r * 3600.0
    pa = position_angle(ra, dec)
    offtail = axis_distance(pa, TAIL_PA) > TAIL_HW
    g0, c0, _ = deredden(ra, dec, t["phot_g_mean_mag"], t["bp_rp"])
    sels = selections(t, e1, g0, c0)

    res = {"config": {"tail_pa": TAIL_PA, "tail_hw": TAIL_HW, "s1_max": S1_MAX, "norm": NORM, "cl_r": CL_R,
                      "ctrl_angles": CTRL_ANGLES.tolist(), "rings": DEFAULT_EDGES.tolist(), "outer": OUTER_EDGES.tolist(),
                      "reweighting": "none (raw F1)"}}
    for sname, s in sels.items():
        base = s & offtail
        tm = base & (r >= 3.0)
        cen = np.array([np.median(dx[tm]), np.median(dy[tm])])
        ctrl = windows(cen)
        R = {"field_centroid": cen.tolist(), "cluster_offset": float(np.hypot(*cen)),
             "ctrl_centres": [c.tolist() for c in ctrl], "n_template": int(tm.sum())}
        F = counts(dx[tm], dy[tm], ctrl)
        F375 = counts(dx[base & (r >= 3.75)], dy[base & (r >= 3.75)], ctrl)
        R["T1"] = {"2.0-3.0": predict(counts(dx[base & (r >= 2) & (r < 3)], dy[base & (r >= 2) & (r < 3)], ctrl), F),
                   "1.0-2.0": predict(counts(dx[base & (r >= 1) & (r < 2)], dy[base & (r >= 1) & (r < 2)], ctrl), F),
                   "3.0-3.75 (F 3.75-4.5)": predict(counts(dx[base & (r >= 3) & (r < 3.75)], dy[base & (r >= 3) & (r < 3.75)], ctrl), F375)}
        rows = []
        edges = np.concatenate([DEFAULT_EDGES, OUTER_EDGES[1:]])
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = base & (ras >= lo) & (ras < hi)
            p = predict(counts(dx[m], dy[m], ctrl), F)
            p["ring"] = [float(lo), float(hi)]; p["n"] = int(m.sum())
            rows.append(p)
        R["T2_rings"] = rows
        pl = np.array([x["ctrl_pull_total"] for x in rows]); pl = pl[np.isfinite(pl)]
        R["T2_chi2"] = float(np.sum(pl ** 2)); R["T2_dof"] = len(pl)
        R["T2_p"] = float(chi2_dist.sf(R["T2_chi2"], len(pl)))
        R["T2_pass"] = bool(np.all(np.abs(pl) < 3) and R["T2_p"] > 0.0027)
        res[sname] = R
        print(f"\n== {sname}: template {R['n_template']}, field centroid {np.round(cen, 2)} (offset {R['cluster_offset']:.2f})")
        for k, p in R["T1"].items():
            print(f" T1 {k:>22}: ctrl obs {p['ctrl_obs_total']} pred {p['ctrl_pred_total'][0]:.1f}+-{p['ctrl_pred_total'][1]:.1f}"
                  f" pull {p['ctrl_pull_total']:+.2f} | cl obs {p['obs']['cl']} pred {p['pred_cl'][0]:.1f} excess {p['cl_excess']:.0f}+-{p['cl_excess_err']:.0f}")
        for p in rows:
            print(f" T2 {p['ring'][0]:5.0f}-{p['ring'][1]:5.0f} n {p['n']:6d} ctrl {p['ctrl_obs_total']:5d}/{p['ctrl_pred_total'][0]:7.1f}"
                  f" pull {p['ctrl_pull_total']:+.2f}  windows {np.round(p['ctrl_pulls'], 1)} | cl {p['obs']['cl']:5d} field {p['pred_cl'][0]:6.1f}"
                  f" excess {p['cl_excess']:6.0f}+-{p['cl_excess_err']:.0f}")
        print(f" T2 chi2 {R['T2_chi2']:.1f}/{R['T2_dof']} p={R['T2_p']:.3g} pass={R['T2_pass']}")
    res["meta"] = {"created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                   "git": subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                                         cwd=project_root()).stdout.strip()}
    (OUT / "e2.json").write_text(json.dumps(res, indent=1))

    # ---- plots: (a) |dmu - centroid| radial profiles, data vs model + residual for the T1 test sets (baseline);
    # (b) control-window pulls per ring for each variant; (c) contrast forecast for the outer rings
    S = res["S1S2S3"]; s = sels["S1S2S3"] & offtail; cen = np.array(S["field_centroid"])
    fig, ax = plt.subplots(2, 3, figsize=(16, 8), gridspec_kw={"height_ratios": [3, 1.3]})
    bins = np.arange(0, 10.01, 0.25); bc = 0.5 * (bins[1:] + bins[:-1])
    tm = s & (r >= 3.0)
    for j, (lab, m) in enumerate((("2.0-3.0 deg", s & (r >= 2) & (r < 3)), ("1.0-2.0 deg", s & (r >= 1) & (r < 2)))):
        ho = np.histogram(np.hypot(dx[m], dy[m]), bins)[0].astype(float)
        ht = np.histogram(np.hypot(dx[tm], dy[tm]), bins)[0].astype(float)
        nm = (bc >= NORM[0]); sc = ho[nm].sum() / ht[nm].sum(); hp = sc * ht
        ax[0, j].step(bc, ho, where="mid", label=f"observed {lab}"); ax[0, j].plot(bc, hp, "r-", label="F(3-4.5 deg) scaled")
        ax[0, j].set_yscale("log"); ax[0, j].set_title(f"|dmu| (cluster-centred), S1S2S3, tail-masked: {lab}")
        ax[0, j].legend(fontsize=8); ax[0, j].axvspan(0, CL_R, color="0.9")
        ax[1, j].plot(bc, (ho - hp) / np.sqrt(hp + sc ** 2 * ht), "k.")
        ax[1, j].axhline(0, color="r", lw=0.6); ax[1, j].set_ylim(-6, 6); ax[1, j].set_xlabel("|dmu| [mas/yr]")
        ax[1, j].set_ylabel("(obs-pred)/err")
    for k, (sname, col) in enumerate((("S1", "C0"), ("S1S2", "C1"), ("S1S2S3", "C3"))):
        rr = res[sname]["T2_rings"]
        x = [0.5 * (p["ring"][0] + p["ring"][1]) for p in rr]
        ax[0, 2].plot(np.array(x) * (1 + 0.01 * k), [p["ctrl_pull_total"] for p in rr], "o-", color=col,
                      label=f"{sname}: chi2 {res[sname]['T2_chi2']:.1f}/{res[sname]['T2_dof']}")
    ax[0, 2].axhspan(-3, 3, color="0.92"); ax[0, 2].axhline(0, color="k", lw=0.5); ax[0, 2].set_xscale("log")
    ax[0, 2].axvline(2400, color="0.5", ls=":"); ax[0, 2].legend(fontsize=8)
    ax[0, 2].set_title("T2 control windows: (obs-pred)/err per ring"); ax[0, 2].set_xlabel("R [arcsec]")
    outer = [p for p in S["T2_rings"] if p["ring"][0] >= 2400]
    xo = [0.5 * (p["ring"][0] + p["ring"][1]) for p in outer]
    for sname, col in (("S1", "C0"), ("S1S2S3", "C3")):
        oo = [p for p in res[sname]["T2_rings"] if p["ring"][0] >= 2400]
        ax[1, 2].errorbar(xo, [p["cl_excess"] for p in oo], [p["cl_excess_err"] for p in oo], fmt="o", color=col,
                          label=f"{sname} excess in |dmu|<1")
    ax[1, 2].set_xlabel("R [arcsec]"); ax[1, 2].set_ylabel("N_obs - N_field"); ax[1, 2].legend(fontsize=7)
    ax[1, 2].axhline(0, color="k", lw=0.5)
    fig.tight_layout(); fig.savefig(project_root() / "plots" / "dr4_ext_e2.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
