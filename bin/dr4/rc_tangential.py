"""CF root cause, part A: the tangential pattern (docs/PLAN_2026-12-19_cf_rootcause_v3.md, tests A0-A4).

Estimand: per-ring d_T (and d_R) of same-star PM differences X - Y, with constant offsets fitted separately in G bins
(absorbs any G-dependent translation, incl. App. C residuals). Errors: spatial block bootstrap.
Sign: T as in cf_rotation.rt (cluster rotation has mean_T < 0 here).

A0 validation on mocks with the real CF-AGIS geometry, G and (empirically rescaled) covariances.
A1 CF-AGIS, CF-DR3, AGIS-DR3 on triples and on all pairs; per ring and per (ring, G); GLS/OLS; 30/60/120" blocks;
   App. C leakage (raw, correction vector alone, corrected; global vs per-G offsets); members vs field (DR3 PMs);
   affine + constant-T fit with its parameter correlation (descriptive only); 2D vector map.
A2 other CF regions: CF - AGIS per ring about the cluster centre (data/raw/gaia_dr4/cfreg_pairs.fits).
A3 inside 300": CF-DR3, CF-AGIS direct; CF - HST d_T per 30" ring and G bin.
A4 error-ellipse alignment and instrumental columns (one pass), 460-900", G >= 17.

Outputs: results/dr4/cf/rc_tangential.json, plots/rc_tangential_*.png.
Usage: VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=src:bin/dr4 python bin/dr4/rc_tangential.py --procs 5
"""

from __future__ import annotations

import argparse
import json
import time
from multiprocessing import Pool

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

import rc_common as rc
from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.paths import project_root

OUT = project_root() / "results" / "dr4" / "cf"
PLOTS = project_root() / "plots"
RINGS = [(300, 380), (380, 460), (460, 600), (600, 750), (750, 900)]
GB = [12.0, 16.0, 17.0, 18.0, 18.75, 19.5]
TERMS = ["vT", "vR"]
REGION_C = {"NGC 104": (6.02379, -72.08131), "NGC 4372": (186.4391, -72.65908), "NGC 6121": (245.89674, -26.52575),
            "NGC 6656": (279.09976, -23.90475), "NGC 5139": (201.69683333, -47.47956944)}
APP_C_REG = {"NGC 104": ((0.095, -1.555), (-0.023, 0.240)), "NGC 4372": ((-0.073, 1.094), (0.011, -0.506)),
             "NGC 6121": ((-0.107, 0.977), (-0.110, 1.371)), "NGC 6656": ((-0.067, 1.269), (-0.130, 1.844)),
             "NGC 5139": ((-0.097, 1.093), (-0.038, 0.453))}   # DPACP-204 Table C.1 (pmra*, pmdec): (a, b)

DATA: dict = {}


def gbin(g):
    return np.clip(np.digitize(g, GB[1:-1]), 0, len(GB) - 2)


def build():
    C = rc.load_cf(); A = rc.load_agis("dr4"); D3 = rc.load_dr3(); H = rc.load_hst()
    ca, ac, _, _ = rc.mutual_match(C, A, 0.15)
    cd, dc, _, _ = rc.mutual_match(C, D3, 0.15)
    ad, da, _, _ = rc.mutual_match(A, D3, 0.15)
    ch, hc, _, _ = rc.mutual_match(C, H, 0.04)
    P = {"CF-AGIS": rc.diff(C, A, ca, ac), "CF-DR3": rc.diff(C, D3, cd, dc), "AGIS-DR3": rc.diff(A, D3, ad, da)}
    # use CF G for every pair containing CF; AGIS G otherwise
    # triples: CF star in both CF matches and the AGIS-DR3 match consistent
    m_ad = dict(zip(ad.tolist(), da.tolist()))
    c2a = dict(zip(ca.tolist(), ac.tolist())); c2d = dict(zip(cd.tolist(), dc.tolist()))
    tri = np.array([(c, c2a[c], c2d[c]) for c in c2a if c in c2d and m_ad.get(c2a[c], -1) == c2d[c]], int)
    T = {"CF-AGIS": rc.diff(C, A, tri[:, 0], tri[:, 1]), "CF-DR3": rc.diff(C, D3, tri[:, 0], tri[:, 2]),
         "AGIS-DR3": rc.diff(A, D3, tri[:, 1], tri[:, 2])}
    for k in T:   # same positions and G (CF) for all three pairs of a triple
        T[k]["x"], T[k]["y"], T[k]["g"] = C["x"][tri[:, 0]], C["y"][tri[:, 0]], C["g"][tri[:, 0]]
    # DR3-based membership (symmetric): DR3 PM within 1.5 mas/yr of the local systemic field
    fa, fd = rc.systemic(D3["x"], D3["y"])
    D3mem = np.hypot(D3["a"] - fa, D3["d"] - fd) < 1.5
    T["mem"] = D3mem[tri[:, 2]]
    # App. C correction vector on CF-AGIS pairs: corrected = raw + (a G + b)
    gC = C["g"][ca]
    corr_a = cf.APP_C["pmra"][0] * gC + cf.APP_C["pmra"][1]; corr_d = cf.APP_C["pmdec"][0] * gC + cf.APP_C["pmdec"][1]
    P["CF-AGIS"]["corr_a"], P["CF-AGIS"]["corr_d"] = corr_a, corr_d
    for k in ("scan_direction_strength_k2", "scan_direction_mean_k2", "n_scans", "astrometric_excess_noise", "crowd",
              "ea", "ed", "rho"):
        P["CF-AGIS"]["cf_" + k] = C[k][ca]
    P["CF-HST"] = rc.diff(C, H, ch, hc, sub_sys_A=True)
    P["CF-HST"]["mem"] = H["member"][hc]
    return {"P": P, "T": T, "n_tri": len(tri)}


def init():
    DATA.update(build())


def ring_mask(D, lo, hi):
    r = np.hypot(D["x"], D["y"]); return (r >= lo) & (r < hi)


def task(spec):
    kind = spec["kind"]
    if kind == "ring":
        D = (DATA["T"] if spec["set"] == "tri" else DATA["P"])[spec["pair"]]
        if spec.get("variant") in ("raw", "appc"):
            D = dict(D)
            if spec["variant"] == "raw":
                D["a"] = D["a"] - D["corr_a"]; D["d"] = D["d"] - D["corr_d"]
            else:
                D["a"] = D["corr_a"].copy(); D["d"] = D["corr_d"].copy()
        sel = ring_mask(D, *spec["ring"])
        if "gbin" in spec:
            sel &= gbin(D["g"]) == spec["gbin"]
        if "mem" in spec:
            sel &= DATA["T"]["mem"] == spec["mem"]
        if spec.get("extra") is not None:
            sel &= spec["extra"](D)
        if sel.sum() < 30:
            return dict(spec, n=int(sel.sum()), skip=True)
        if spec.get("offsets", "perG") == "perG":
            out = rc.fit_boot(D, TERMS, sel, spec.get("weight", "gls"), nboot=spec.get("nboot", 200),
                              block=spec.get("block", 60.0), groups=gbin(D["g"]), ngroups=len(GB) - 1)
        else:
            out = rc.fit_boot(D, ["off_a", "off_d"] + TERMS, sel, spec.get("weight", "gls"),
                              nboot=spec.get("nboot", 200), block=spec.get("block", 60.0))
            out["theta"], out["err"], out["terms"] = out["theta"][2:], out["err"][2:], TERMS
        spec = {k: v for k, v in spec.items() if k != "extra"}
        return dict(spec, **out)
    if kind == "mock":
        return mock_task(spec)
    raise ValueError(kind)


# ------------------------------------------------------------------------- A0 mocks --------------------------------
def mock_task(spec):
    """One mock realisation of CF-AGIS (300-900") with real geometry/G and covariances rescaled per G bin so that the
    whitened width matches the data; inject the case's signal; fit every ring (per-G offsets, 60/120" blocks)."""
    D = DATA["P"]["CF-AGIS"]
    rng = np.random.default_rng(1000 + spec["real"])
    r = np.hypot(D["x"], D["y"]); phi = np.arctan2(D["x"], D["y"]); g = D["g"]
    sel = (r >= 300) & (r < 900)
    M = {k: v for k, v in D.items()}
    s = DATA["wscale"][gbin(g)]
    caa, cdd, cad = s ** 2 * D["caa"], s ** 2 * D["cdd"], s ** 2 * D["cad"]
    l11 = np.sqrt(caa); l21 = cad / l11; l22 = np.sqrt(np.maximum(cdd - l21 ** 2, 1e-12))
    z = rng.standard_normal((len(g), 2))
    na, nd = l11 * z[:, 0], l21 * z[:, 0] + l22 * z[:, 1]
    eT = np.stack([-np.cos(phi), np.sin(phi)]); eR = np.stack([np.sin(phi), np.cos(phi)])
    case = spec["case"]
    sa = np.zeros_like(g); sd = np.zeros_like(g)
    if case == "vortex":
        sa, sd = -0.04 * eT
    elif case == "solid":
        sa, sd = -0.04 * np.stack([-D["y"], D["x"]]) / 600.0
    elif case == "gtrans":    # G-dependent translation as large as App. C (0.1 mas/yr per mag)
        sa = -0.097 * (g - 17.0); sd = -0.038 * (g - 17.0)
    elif case == "shear":
        sa, sd = 0.02 * np.stack([D["x"], -D["y"]]) / 600.0
    M["a"] = sa + na; M["d"] = sd + nd
    M["caa"], M["cdd"], M["cad"] = caa, cdd, cad
    res = []
    for lo, hi in RINGS:
        m = sel & (r >= lo) & (r < hi)
        for blk in (60.0, 120.0):
            o = rc.fit_boot(M, TERMS, m, nboot=50, block=blk, seed=spec["real"], groups=gbin(g), ngroups=len(GB) - 1)
            res.append({"ring": [lo, hi], "block": blk, "vT": o["theta"][0], "vT_err": o["err"][0]})
    # truth d_T per ring for the solid case = -0.04 * r/600 averaged over the ring stars
    return {"kind": "mock", "case": case, "real": spec["real"], "rings": res}


def wscale(D):
    """Robust whitened width of CF-AGIS (after per-ring/per-G offsets) per G bin, 300-900"."""
    r = np.hypot(D["x"], D["y"]); out = np.ones(len(GB) - 1)
    for k in range(len(GB) - 1):
        m = (r >= 300) & (r < 900) & (gbin(D["g"]) == k)
        if m.sum() < 50:
            continue
        a = D["a"][m] - np.median(D["a"][m]); d = D["d"][m] - np.median(D["d"][m])
        z1, z2 = cf.whitened(a, d, np.sqrt(D["caa"][m]), np.sqrt(D["cdd"][m]),
                             D["cad"][m] / np.sqrt(D["caa"][m] * D["cdd"][m]), 0.0, 0.0)
        out[k] = 0.5 * (cf.robust_width(z1) + cf.robust_width(z2))
    return out


# ------------------------------------------------------------------------- A2 regions ------------------------------
def regions(nboot=200):
    t = Table.read(project_root() / "data" / "raw" / "gaia_dr4" / "cfreg_pairs.fits")
    res = {}
    for name, (ra0, dec0) in REGION_C.items():
        s = t[np.asarray(t["cluster"]).astype(str) == name]
        if len(s) == 0:
            res[name] = {"n_pairs": 0, "n_strict": 0, "rings": []}
            print(f"{name}: no CF-AGIS pairs in the cone", flush=True)
            continue
        x, y = cf.tangent_xy(np.asarray(s["ra"], float), np.asarray(s["dec"], float), ra0, dec0)
        A = {"x": x, "y": y}
        xa, ya = cf.tangent_xy(np.asarray(s["ag_ra"], float), np.asarray(s["ag_dec"], float), ra0, dec0)
        # mutual nearest within the pair list: keep, for each cf_id and each ag_id, the closest partner
        sep = np.hypot(x - xa, y - ya)
        o = np.lexsort((sep, np.asarray(s["cf_id"])))
        first_cf = np.r_[True, np.diff(np.asarray(s["cf_id"])[o]) != 0]
        keep = np.zeros(len(s), bool); keep[o[first_cf]] = True
        o2 = np.lexsort((sep, np.asarray(s["ag_id"])))
        first_ag = np.r_[True, np.diff(np.asarray(s["ag_id"])[o2]) != 0]
        keep2 = np.zeros(len(s), bool); keep2[o2[first_ag]] = True
        k = keep & keep2
        g = np.asarray(s["g"], float)[k]
        (aa, ba), (ad, bd) = APP_C_REG[name]
        da = np.asarray(s["cf_pmra"], float)[k] + aa * g + ba - np.asarray(s["ag_pmra"], float)[k]
        dd = np.asarray(s["cf_pmdec"], float)[k] + ad * g + bd - np.asarray(s["ag_pmdec"], float)[k]
        ea, ed = np.asarray(s["cf_ea"], float)[k], np.asarray(s["cf_ed"], float)[k]
        fa, fd = np.asarray(s["ag_ea"], float)[k], np.asarray(s["ag_ed"], float)[k]
        rc_, rf = np.nan_to_num(np.asarray(s["cf_rho"], float)[k]), np.nan_to_num(np.asarray(s["ag_rho"], float)[k])
        strict = (np.asarray(s["ruwe"], float)[k] < 1.075) & (np.asarray(s["ipd_frac_multi_peak"], float)[k] <= 2)
        D = {"x": x[k], "y": y[k], "g": g, "a": da, "d": dd, "caa": ea ** 2 + fa ** 2, "cdd": ed ** 2 + fd ** 2,
             "cad": rc_ * ea * ed + rf * fa * fd}
        r = np.hypot(D["x"], D["y"])
        out = {"n_pairs": int(k.sum()), "n_strict": int(strict.sum()), "rings": []}
        edges = [0, 150, 300, 460, 600, 750, 900]
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = strict & (r >= lo) & (r < hi)
            if m.sum() < 50:
                continue
            o = rc.fit_boot(D, TERMS, m, nboot=nboot, groups=gbin(g), ngroups=len(GB) - 1)
            ob = rc.fit_boot(D, TERMS, m & (g < 18), nboot=nboot, groups=gbin(g), ngroups=len(GB) - 1) \
                if (m & (g < 18)).sum() >= 50 else None
            of = rc.fit_boot(D, TERMS, m & (g >= 18), nboot=nboot, groups=gbin(g), ngroups=len(GB) - 1) \
                if (m & (g >= 18)).sum() >= 50 else None
            out["rings"].append({"lo": lo, "hi": hi, "n": int(m.sum()), "vT": o["theta"][0], "vT_err": o["err"][0],
                                 "vR": o["theta"][1], "vR_err": o["err"][1],
                                 "vT_bright": None if ob is None else [ob["theta"][0], ob["err"][0], ob["n"]],
                                 "vT_faint": None if of is None else [of["theta"][0], of["err"][0], of["n"]]})
            print(f"{name} {lo}-{hi} N {m.sum():6d} vT {o['theta'][0]:+.4f}+-{o['err'][0]:.4f}"
                  f" vR {o['theta'][1]:+.4f}+-{o['err'][1]:.4f}", flush=True)
        res[name] = out
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=5)
    ap.add_argument("--nmock", type=int, default=50)
    a = ap.parse_args(argv)
    t0 = time.time()
    init()
    P, T = DATA["P"], DATA["T"]
    DATA["wscale"] = wscale(P["CF-AGIS"])
    res = {"n_triples": DATA["n_tri"], "n_pairs": {k: int(len(v["a"])) for k, v in P.items()},
           "wscale_cf_agis": DATA["wscale"].tolist(), "G_bins": GB}
    print("pairs", res["n_pairs"], "triples", DATA["n_tri"], "wscale", np.round(DATA["wscale"], 2), flush=True)

    specs = []
    for pair in ("CF-AGIS", "CF-DR3", "AGIS-DR3"):
        for st in ("tri", "all"):
            for ring in RINGS:
                for w in ("gls", "ols"):
                    specs.append({"kind": "ring", "tag": "A1_ring", "set": st, "pair": pair, "ring": ring, "weight": w})
                if st == "tri":
                    for blk in (30.0, 120.0):
                        specs.append({"kind": "ring", "tag": "A1_block", "set": st, "pair": pair, "ring": ring,
                                      "block": blk})
                    for gb in range(len(GB) - 1):
                        specs.append({"kind": "ring", "tag": "A1_G", "set": st, "pair": pair, "ring": ring, "gbin": gb})
                    for mem in (True, False):
                        specs.append({"kind": "ring", "tag": "A1_mem", "set": st, "pair": pair, "ring": ring,
                                      "mem": mem})
    for ring in RINGS:
        for var in ("corrected", "raw", "appc"):
            for off in ("perG", "global"):
                specs.append({"kind": "ring", "tag": "A1_appc", "set": "all", "pair": "CF-AGIS", "ring": ring,
                              "variant": var, "offsets": off})
    for pair in ("CF-DR3", "CF-AGIS"):
        for ring in ((0, 150), (150, 300)):
            specs.append({"kind": "ring", "tag": "A3_inner", "set": "all", "pair": pair, "ring": ring})
    for lo in range(0, 360, 30):
        for gb in range(len(GB) - 1):
            specs.append({"kind": "ring", "tag": "A3_hst", "set": "all", "pair": "CF-HST", "ring": (lo, lo + 30),
                          "gbin": gb, "offsets": "global"})
    for case in ("null", "vortex", "solid", "gtrans", "shear"):
        for k in range(a.nmock):
            specs.append({"kind": "mock", "case": case, "real": k})

    with Pool(a.procs, initializer=_init_full) as pool:
        outs = pool.map(task, specs, chunksize=4)
    res["tasks"] = [o for o in outs if o.get("kind") != "mock"]
    res["mocks"] = [o for o in outs if o.get("kind") == "mock"]
    save = lambda: (OUT / "rc_tangential.json").write_text(json.dumps(res, indent=1, default=_js))
    save()
    res["A4"] = a4(); save()
    res["A1_affine"] = affine(); save()
    res["A2_regions"] = regions()
    res["seconds"] = round(time.time() - t0)
    (OUT / "rc_tangential.json").write_text(json.dumps(res, indent=1, default=_js))
    print(f"done in {res['seconds']} s")
    return 0


def _js(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def _init_full():
    init()
    DATA["wscale"] = wscale(DATA["P"]["CF-AGIS"])


# ------------------------------------------------------------------------- A1 affine / A4 ---------------------------
def affine():
    """Descriptive: offset + affine + constant-T + constant-R fit of each triple pair, 300-900", with the correlation
    between constT and rot (the degeneracy both reviewers flagged)."""
    out = {}
    terms = ["vT", "vR", "rot", "exp", "sh1", "sh2"]
    for pair in ("CF-AGIS", "CF-DR3", "AGIS-DR3"):
        D = DATA["T"][pair]; sel = ring_mask(D, 300, 900)
        o = rc.fit_boot(D, terms, sel, nboot=200, groups=gbin(D["g"]), ngroups=len(GB) - 1)
        # bootstrap correlation constT-rot: rerun quickly to get samples
        idx0 = np.flatnonzero(sel)
        b = rc.block_ids(D["x"][idx0], D["y"][idx0]); ub, inv = np.unique(b, return_inverse=True)
        mem = [idx0[inv == k] for k in range(len(ub))]; rng = np.random.default_rng(3); bs = []
        for _ in range(150):
            ii = np.concatenate([mem[k] for k in rng.integers(0, len(ub), len(ub))])
            bs.append(rc.gls(D, terms, idx=ii, groups=gbin(D["g"]), ngroups=len(GB) - 1)[0][:len(terms)])
        bs = np.array(bs)
        o["corr_vT_rot"] = float(np.corrcoef(bs[:, 0], bs[:, 2])[0, 1])
        o["dT_at_600"] = [float(o["theta"][0] + o["theta"][2]), float(np.std(bs[:, 0] + bs[:, 2], ddof=1))]
        out[pair] = o
        print(f"affine {pair}: vT {o['theta'][0]:+.4f}+-{o['err'][0]:.4f} rot600 {o['theta'][2]:+.4f}+-{o['err'][2]:.4f}"
              f" corr {o['corr_vT_rot']:+.2f}  sum {o['dT_at_600'][0]:+.4f}+-{o['dT_at_600'][1]:.4f}", flush=True)
    return out


def a4():
    """CF-AGIS, 460-900", G >= 17: vT in terciles of (i) |cos| of the angle between e_T and the CF error-ellipse major
    axis, (ii) scan_direction_strength_k2, (iii) n_scans, (iv) excess noise, (v) crowding."""
    D = DATA["P"]["CF-AGIS"]; r = np.hypot(D["x"], D["y"])
    base = (r >= 460) & (r < 900) & (D["g"] >= 17)
    ea, ed, rho = D["cf_ea"], D["cf_ed"], D["cf_rho"]
    th = 0.5 * np.arctan2(2 * rho * ea * ed, ea ** 2 - ed ** 2)     # major-axis angle from the alpha* axis
    maj = np.stack([np.cos(th), np.sin(th)])
    phi = np.arctan2(D["x"], D["y"]); eT = np.stack([-np.cos(phi), np.sin(phi)])
    align = np.abs(np.sum(maj * eT, 0))
    ell = np.sqrt(np.maximum((ea ** 2 + ed ** 2) / 2 + np.sqrt(((ea ** 2 - ed ** 2) / 2) ** 2 + (rho * ea * ed) ** 2), 0)) \
        / np.sqrt(np.maximum((ea ** 2 + ed ** 2) / 2 - np.sqrt(((ea ** 2 - ed ** 2) / 2) ** 2 + (rho * ea * ed) ** 2), 1e-12))
    cols = {"align_major_eT": align, "axis_ratio": ell, "scan_strength_k2": D["cf_scan_direction_strength_k2"],
            "n_scans": D["cf_n_scans"], "excess_noise": D["cf_astrometric_excess_noise"], "crowd": D["cf_crowd"]}
    out = {}
    for name, v in cols.items():
        q = np.nanpercentile(v[base], [0, 33.3, 66.7, 100])
        rows = []
        for k in range(3):
            m = base & (v >= q[k]) & (v <= q[k + 1])
            o = rc.fit_boot(D, TERMS, m, nboot=100, groups=gbin(D["g"]), ngroups=len(GB) - 1)
            rows.append({"lo": float(q[k]), "hi": float(q[k + 1]), "n": o["n"], "vT": o["theta"][0], "vT_err": o["err"][0]})
        out[name] = rows
        print("A4", name, [f"{x['vT']:+.3f}+-{x['vT_err']:.3f}" for x in rows], flush=True)
    return out


if __name__ == "__main__":
    raise SystemExit(main())
