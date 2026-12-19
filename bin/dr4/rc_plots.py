"""Figures for the CF root-cause tests (results/dr4/cf/rc_tangential.json, rc_dispersion.json).

plots/rc_tangential_rings.png   A1 d_T(R) for CF-AGIS, CF-DR3, AGIS-DR3 (triples); A1 G dependence (460-900" mean);
                                A2 other CF regions; A3 CF-HST d_T vs G inside the HST field.
plots/rc_tangential_map.png     2D binned residual vector maps (CF-AGIS, AGIS-DR3) after per-G offsets.
plots/rc_mocks.png              A0 recovered per-ring d_T for each injected case, with the truth.
plots/rc_dispersion.png         B1 K by reference catalogue and band; B2 HST/CF dispersions like-for-like.
Usage: VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=src:bin/dr4 python bin/dr4/rc_plots.py
"""

from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ocen_dm.paths import project_root

OUT = project_root() / "results" / "dr4" / "cf"
PL = project_root() / "plots"
COL = {"CF-AGIS": "C3", "CF-DR3": "C1", "AGIS-DR3": "C0"}


def wmean(v, e):
    v, e = np.asarray(v), np.asarray(e); w = 1 / e ** 2
    return float(np.sum(w * v) / np.sum(w)), float(1 / np.sqrt(np.sum(w)))


def tangential():
    R = json.loads((OUT / "rc_tangential.json").read_text())
    T = R["tasks"]
    fig, ax = plt.subplots(1, 4, figsize=(21, 4.8))
    a = ax[0]
    for k, pair in enumerate(COL):
        rows = [t for t in T if t["tag"] == "A1_ring" and t["set"] == "tri" and t["pair"] == pair and t["weight"] == "gls"]
        rm = [0.5 * sum(t["ring"]) + 6 * (k - 1) for t in rows]
        a.errorbar(rm, [t["theta"][0] for t in rows], [t["err"][0] for t in rows], fmt="o", color=COL[pair], label=f"{pair} GLS")
        rows = [t for t in T if t["tag"] == "A1_ring" and t["set"] == "tri" and t["pair"] == pair and t["weight"] == "ols"]
        a.errorbar([x + 3 for x in rm], [t["theta"][0] for t in rows], [t["err"][0] for t in rows], fmt="s", mfc="none",
                   color=COL[pair], label=f"{pair} OLS")
    for pair in ("CF-DR3", "CF-AGIS"):
        rows = [t for t in T if t["tag"] == "A3_inner" and t["pair"] == pair and not t.get("skip")]
        a.errorbar([0.5 * sum(t["ring"]) for t in rows], [t["theta"][0] for t in rows], [t["err"][0] for t in rows],
                   fmt="^", color=COL[pair], mfc="none")
    a.axhline(0, color="k", lw=0.6); a.set_xlabel("R [arcsec]"); a.set_ylabel("d_T, same stars [mas/yr]")
    a.set_title("A1: per-ring d_T, triples (triangles: inside 300\", all pairs)"); a.legend(fontsize=7)
    a = ax[1]
    GB = R["G_bins"]
    for k, pair in enumerate(COL):
        v, e, gm = [], [], []
        for gb in range(len(GB) - 1):
            rows = [t for t in T if t["tag"] == "A1_G" and t["pair"] == pair and t.get("gbin") == gb
                    and t["ring"][0] >= 460 and not t.get("skip")]
            if rows:
                m, s = wmean([t["theta"][0] for t in rows], [t["err"][0] for t in rows])
                v.append(m); e.append(s); gm.append(0.5 * (GB[gb] + GB[gb + 1]) + 0.08 * (k - 1))
        a.errorbar(gm, v, e, fmt="o-", color=COL[pair], label=pair)
    a.axhline(0, color="k", lw=0.6); a.set_xlabel("G"); a.set_ylabel("d_T, 460-900\" [mas/yr]")
    a.set_title("A1: G dependence (triples, per-G offsets)"); a.legend(fontsize=8)
    a = ax[2]
    for k, (name, o) in enumerate(R["A2_regions"].items()):
        rr = o["rings"]
        a.errorbar([0.5 * (x["lo"] + x["hi"]) + 5 * k for x in rr], [x["vT"] for x in rr], [x["vT_err"] for x in rr],
                   fmt="o-", label=f"{name} (N {o['n_strict']})")
    a.axhline(0, color="k", lw=0.6); a.set_xlabel("R about cluster centre [arcsec]"); a.set_ylabel("CF - AGIS d_T [mas/yr]")
    a.set_title("A2: other crowded-field regions"); a.legend(fontsize=7)
    a = ax[3]
    rows = [t for t in T if t["tag"] == "A3_hst" and not t.get("skip")]
    for gb in range(len(GB) - 1):
        rr = [t for t in rows if t["gbin"] == gb]
        a.errorbar([0.5 * sum(t["ring"]) + 2 * gb for t in rr], [t["theta"][0] for t in rr], [t["err"][0] for t in rr],
                   fmt="o-", ms=3, label=f"G {GB[gb]}-{GB[gb + 1]}")
    a.set_xlabel("R [arcsec]"); a.set_ylabel("(CF - systemic) - HST_corr, d_T [mas/yr]")
    a.set_title("A3: CF - HST tangential (rotation + CF bias) by G"); a.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(PL / "rc_tangential_rings.png", dpi=110); plt.close(fig)

    # mocks
    M = R["mocks"]
    cases = ["null", "vortex", "solid", "gtrans", "shear"]
    fig, ax = plt.subplots(1, len(cases), figsize=(20, 4), sharey=True)
    for a, case in zip(ax, cases):
        for blk, mk in ((60.0, "o"), (120.0, "s")):
            rings = sorted({tuple(x["ring"]) for m in M for x in m["rings"]})
            mean, sd, mederr = [], [], []
            for ring in rings:
                v = np.array([x["vT"] for m in M if m["case"] == case for x in m["rings"]
                              if tuple(x["ring"]) == ring and x["block"] == blk])
                e = np.array([x["vT_err"] for m in M if m["case"] == case for x in m["rings"]
                              if tuple(x["ring"]) == ring and x["block"] == blk])
                mean.append(v.mean()); sd.append(v.std(ddof=1)); mederr.append(np.median(e))
            rm = np.array([0.5 * sum(r) for r in rings]) + (0 if blk == 60 else 8)
            a.errorbar(rm, mean, sd, fmt=mk, label=f"{int(blk)}\" blocks: mean +- scatter")
            a.plot(rm, np.array(mean) + np.array(mederr), "_", color="k"); a.plot(rm, np.array(mean) - np.array(mederr), "_", color="k")
        truth = {"vortex": -0.04, "null": 0, "gtrans": 0, "shear": 0}.get(case)
        if truth is not None:
            a.axhline(truth, color="k", ls=":")
        else:
            rr = np.linspace(300, 900, 50); a.plot(rr, -0.04 * rr / 600, "k:")
        a.set_title(f"mock: {case}"); a.set_xlabel("R [arcsec]")
    ax[0].set_ylabel("recovered d_T [mas/yr] (bars: median bootstrap error)"); ax[0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(PL / "rc_mocks.png", dpi=110); plt.close(fig)


def vector_map():
    import rc_tangential as rt
    import rc_common as rc
    rt.init()
    fig, ax = plt.subplots(1, 2, figsize=(13, 6.3))
    for a, pair in zip(ax, ("CF-AGIS", "AGIS-DR3")):
        D = rt.DATA["T"][pair]
        g = rt.gbin(D["g"]); idx = np.arange(len(g))
        th, keep = rc.gls(D, [], idx=idx, groups=g, ngroups=len(rt.GB) - 1)
        A = rc.design_g(D["x"], D["y"], [], g, len(rt.GB) - 1)
        res = np.stack([D["a"], D["d"]], 1) - np.einsum("nip,p->ni", A, th)
        cell = 90.0
        ix = np.floor(D["x"] / cell).astype(int); iy = np.floor(D["y"] / cell).astype(int)
        X, Y, U, V = [], [], [], []
        for kx in np.unique(ix):
            for ky in np.unique(iy):
                m = keep & (ix == kx) & (iy == ky)
                if m.sum() < 40:
                    continue
                X.append((kx + 0.5) * cell); Y.append((ky + 0.5) * cell)
                U.append(np.median(res[m, 0])); V.append(np.median(res[m, 1]))
        X, Y, U, V = map(np.array, (X, Y, U, V))
        q = a.quiver(X, Y, U, V, angles="xy", scale_units="xy", scale=0.05 / 60, width=0.004)
        a.quiverkey(q, 0.85, 1.03, 0.05, "0.05 mas/yr", labelpos="W")
        for rr in (300, 460, 600, 900):
            t = np.linspace(0, 2 * np.pi, 200); a.plot(rr * np.cos(t), rr * np.sin(t), color="0.7", lw=0.6)
        a.set_aspect("equal"); a.set_xlim(950, -950); a.set_ylim(-950, 950)   # east to the left
        a.set_xlabel("x east [arcsec]"); a.set_ylabel("y north [arcsec]")
        a.set_title(f"{pair}: median residual per 90\" cell (offsets per G removed)")
    fig.tight_layout(); fig.savefig(PL / "rc_tangential_map.png", dpi=110); plt.close(fig)


def dispersion():
    R = json.loads((OUT / "rc_dispersion.json").read_text())
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
    a = ax[0]
    mids = {"0-150": 75, "150-225": 187, "225-300": 262, "300-380": 340, "380-460": 420, "460-600": 530, "600-900": 750}
    for k, (ref, col) in enumerate((("HST", "k"), ("AGIS", "C3"), ("DR3", "C0"))):
        rows = R["B1"][ref]
        a.errorbar([mids[b] + 5 * k for b in rows], [rows[b]["all"]["K"] for b in rows],
                   [rows[b]["all"]["K_err"] for b in rows], fmt="o", color=col, label=f"K from CF - {ref}")
    a.set_xlabel("R [arcsec]"); a.set_ylabel("CF error amplitude K"); a.set_title("B1: K by reference catalogue")
    a.legend(fontsize=8)
    for k, comp in enumerate(("r", "t")):
        a = ax[1 + k]
        B2 = R["B2"]
        for tag, col, mk in ((("hst_all", False), "0.5", "s"), (("hst_all", True), "k", "s"),
                             (("hst_matched", True), "C2", "^"), (("hst_matched", False), "C2", "v")):
            rows = [b for b in B2 if b["sample"] == tag[0] and b["depth"] == tag[1]]
            a.errorbar([0.5 * sum(b["ring"]) for b in rows], [b[f"sigma_{comp}"] for b in rows],
                       [b[f"sigma_{comp}_err"] for b in rows], fmt=mk, color=col, mfc="none" if not tag[1] else None,
                       label=f"HST {tag[0][4:]} depth {'on' if tag[1] else 'off'}")
        for kt, col in (("K_HST", "C3"), ("K_AGIS_out", "C1")):
            rows = [b for b in B2 if b["sample"] == "cf_matched" and b.get("K_tag") == kt]
            a.errorbar([0.5 * sum(b["ring"]) + 4 for b in rows], [b[f"sigma_{comp}"] for b in rows],
                       [b[f"sigma_{comp}_err"] for b in rows], fmt="D", color=col, label=f"CF matched, {kt}")
        for t in range(3):
            rows = [b for b in B2 if b["sample"] == "hst_tercile" and b["tercile"] == t]
            a.errorbar([0.5 * sum(b["ring"]) - 4 - 2 * t for b in rows], [b[f"sigma_{comp}"] for b in rows],
                       [b[f"sigma_{comp}_err"] for b in rows], fmt=".", color=f"C{4 + t}", label=f"HST err tercile {t}")
        a.set_xlabel("R [arcsec]"); a.set_ylabel(f"sigma_{comp.upper()} [mas/yr]"); a.set_title(f"B2: sigma_{comp.upper()}")
        a.legend(fontsize=6)
    fig.tight_layout(); fig.savefig(PL / "rc_dispersion.png", dpi=110); plt.close(fig)


if __name__ == "__main__":
    import sys
    what = sys.argv[1:] or ["tangential", "map", "dispersion"]
    if "tangential" in what:
        tangential()
    if "map" in what:
        vector_map()
    if "dispersion" in what:
        dispersion()
