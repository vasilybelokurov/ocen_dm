"""Crowding check, inner DR4 rings: do the stars dropped by the S2+S3 (parallax + CMD) cuts have a larger PM spread?

Sample: variant-D stars (data/processed/dr4/members_D.ecsv: Q_DR4, all G, AGIS, < 2400"), production error ceiling,
production 1.0-1.6 deg DR4 template, production estimator (as bin/dr4/dr4_rings.py). Split by source_id:
  kept    = also in the new-version sample (data/processed/dr4/ext_members_A.ecsv: S2+S3 passed)
  dropped = not in it (failed the CMD window, has no BP-RP, or failed the parallax cut)
Each group is fitted separately in rings 300-1182". If 'dropped' gives larger sigma than 'kept' in the rings where the two
versions differ (380-582"), the first version is inflated by those stars (crowding / blends).
--matched: magnitude-matched version. In each ring and 0.2-mag G bin both groups are randomly cut down to the smaller of
the two counts (seed 1), so kept and dropped have the same G distribution; separates crowding from faint-star errors.
Output: printed table, results/dr4/ext/crowding_split[_matched].json, plots/dr4_crowding_split[_matched].png.
Usage: PYTHONPATH=src python bin/dr4/crowding_split.py [--matched]
"""

from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

from ocen_dm.cluster import OCEN_DISTANCE_KPC as D
from ocen_dm.kinematics.outer_gaia import DEFAULT_EDGES, _composite_tracer
from ocen_dm.kinematics.outer_gaia_dr4 import measure_rings
from ocen_dm.kinematics.outer_profile import load_members
from ocen_dm.kinematics.perspective import depth_dispersion
from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import data_dir, processed_dir, project_root
from ocen_dm.selection.field_template import field_density_2d

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from bridge_rings import R_INNER_DEG, R_OUTER_DEG, dr4_template_table  # noqa: E402
from dr4_rings import quality  # noqa: E402

EDGES = DEFAULT_EDGES[:7]          # 300 ... 1182"
G_BIN = 0.2


def match_g(r, g, a, b, edges, rng):
    """Subsample masks a, b so that in every (ring, G bin) cell they have equal counts."""
    a2, b2 = np.zeros_like(a), np.zeros_like(b)
    gb = np.floor(g / G_BIN).astype(int)
    for lo, hi in zip(edges[:-1], edges[1:]):
        inr = (r >= lo) & (r < hi)
        for k in np.unique(gb[inr & (a | b)]):
            ia = np.flatnonzero(inr & a & (gb == k)); ib = np.flatnonzero(inr & b & (gb == k))
            n = min(ia.size, ib.size)
            a2[rng.choice(ia, n, replace=False)] = True; b2[rng.choice(ib, n, replace=False)] = True
    return a2, b2


def main() -> int:
    matched = "--matched" in sys.argv
    sfx = "_matched" if matched else ""
    mu = tuple(json.loads((project_root() / "results" / "dr4" / "bridge_rings.json").read_text())["B"]["mu_sys"])
    tD = Table.read(processed_dir() / "dr4" / "members_D.ecsv")
    tA = Table.read(processed_dir() / "dr4" / "ext_members_A.ecsv")
    kept_ids = set(np.asarray(tA["source_id"], np.int64).tolist())
    kept = np.array([int(x) in kept_ids for x in np.asarray(tD["source_id"], np.int64)])
    s = load_members(processed_dir() / "dr4" / "members_D.ecsv", exact=True, distance_kpc=D, mu_sys=mu)
    rp, sp = published_profile()
    keep = 0.5 * (s.err_r + s.err_t) < 0.4 * np.interp(s.r_arcsec, rp, sp)
    agis = Table.read(data_dir() / "raw" / "gaia_dr4" / "ocen_dr4_agis.fits")
    r_deg = np.asarray(agis["r_deg"], float)
    tmpl = dr4_template_table(agis[quality(agis, "dr4") & (r_deg > R_INNER_DEG) & (r_deg < R_OUTER_DEG)], mu)
    fn = lambda **kw: field_density_2d(table=tmpl, **kw)
    tr = _composite_tracer(D); depth = lambda rr: depth_dispersion(tr, rr * D * 1e3 / 206264.806, float(np.hypot(*mu)), D)
    res = {}
    tabs = {}
    groups = {"all": keep, "kept": keep & kept, "dropped": keep & ~kept}
    if matched:
        groups["kept"], groups["dropped"] = match_g(s.r_arcsec, s.g_mag, groups["kept"], groups["dropped"], EDGES,
                                                    np.random.default_rng(1))
        groups["all"] = groups["kept"] | groups["dropped"]
    for name, m in groups.items():
        tabs[name] = measure_rings(s, m, EDGES, fn, depth)
        res[name] = {c: np.asarray(tabs[name][c], float).round(5).tolist()
                     for c in ("r_lower", "r_upper", "n_stars", "f_field", "sigma_pmr", "sigma_pmr_err", "sigma_pmt",
                               "sigma_pmt_err", "median_g", "median_err")}
    print(" ring      |   N kept / dropped | med G kept/dropped | sigma_R kept    dropped        (diff/err) | sigma_T kept    dropped        (diff/err)")
    for i in range(len(EDGES) - 1):
        k, d = tabs["kept"][i], tabs["dropped"][i]
        z = lambda c: (d[c] - k[c]) / np.hypot(d[c + "_err"], k[c + "_err"])
        print(f"{EDGES[i]:4.0f}-{EDGES[i+1]:4.0f} | {k['n_stars']:6d} / {d['n_stars']:6d}   | {k['median_g']:.2f} / {d['median_g']:.2f}"
              f"      | {k['sigma_pmr']:.3f}+-{k['sigma_pmr_err']:.3f} {d['sigma_pmr']:.3f}+-{d['sigma_pmr_err']:.3f} ({z('sigma_pmr'):+.1f})"
              f" | {k['sigma_pmt']:.3f}+-{k['sigma_pmt_err']:.3f} {d['sigma_pmt']:.3f}+-{d['sigma_pmt_err']:.3f} ({z('sigma_pmt'):+.1f})")
    (project_root() / "results" / "dr4" / "ext" / f"crowding_split{sfx}.json").write_text(json.dumps(res, indent=1))
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
    for j, c in enumerate(("sigma_pmr", "sigma_pmt")):
        for name, col, off in (("all", "k", 1.0), ("kept", "C0", 1.02), ("dropped", "C3", 1.04)):
            t = tabs[name]
            ax[j].errorbar(np.asarray(t["r_median"]) * off, t[c], t[c + "_err"], fmt="o", color=col, ms=4,
                           label={"all": "kept + dropped" if matched else "first version (all stars)", "kept": "kept by colour+parallax cuts",
                                  "dropped": "dropped by the cuts"}[name])
        ax[j].set_xscale("log"); ax[j].set_xlabel("R [arcsec]"); ax[j].set_title(c)
    ax[0].set_ylabel("PM dispersion [mas/yr]"); ax[0].legend(fontsize=8)
    fig.suptitle("Crowding check: DR4 inner rings split by the new version's colour + parallax cuts"
                 + (" (G-matched)" if matched else ""))
    fig.tight_layout(); fig.savefig(project_root() / "plots" / f"dr4_crowding_split{sfx}.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
