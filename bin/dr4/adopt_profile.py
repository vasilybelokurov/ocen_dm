"""Adopted Gaia DR4 PM-dispersion profile of omega Cen, one selection at all radii (decided 2026-12-03).

Source: results/dr4/ext/rings_ext_A_b.ecsv = Q_DR4, G < 20.5, error ceiling 0.4 sigma_VB21(R) (0.091 beyond 2400"),
S2 parallax cut + S3 dereddened CMD window, far 3-4.5 deg field template (all azimuths, latitude-tilted), production
2D mixture estimator, rings 300-5500". Chosen over the first DR4 version (results/dr4/rings_D.ecsv) because the stars
the S2+S3 cuts remove are broader at fixed G in 380-582" (bin/dr4/crowding_split.py --matched); beyond 582" the two agree.
Flags: ring 4500-5500" errors ~20% low with a slight upward bias in injections (report only); rings beyond 0.95 deg flagged.
Output: results/dr4/profile_dr4.ecsv (with provenance meta) and plots/dr4_profile_adopted.png
(adopted vs first DR4 version vs VB21 EDR3, plus difference adopted - first: nested error < 1182", quadrature beyond).
Usage: PYTHONPATH=src python bin/dr4/adopt_profile.py
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

from ocen_dm.kinematics.vb2021_replication import published_profile
from ocen_dm.paths import project_root


def main() -> int:
    root = project_root()
    t = Table.read(root / "results" / "dr4" / "ext" / "rings_ext_A_b.ecsv")
    d = Table.read(root / "results" / "dr4" / "rings_D.ecsv")
    t["beyond_0p95deg"] = np.asarray(t["r_lower"]) >= 0.95 * 3600
    t["inj_err_low"] = np.asarray(t["r_lower"]) >= 4500
    t.meta.update(source="results/dr4/ext/rings_ext_A_b.ecsv", adopted="2026-12-03",
                  selection="Q_DR4, G<20.5, err<0.4 sigma_VB21 (0.091 beyond 2400), S2 parallax, S3 CMD window",
                  field="far 3-4.5 deg template, all azimuths, latitude-tilted", units="mas/yr, arcsec")
    out = root / "results" / "dr4" / "profile_dr4.ecsv"; t.write(out, overwrite=True); print("saved", out)
    rp, sp = published_profile()
    fig, ax = plt.subplots(2, 2, figsize=(12, 7), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    n = min(len(t), len(d))
    for j, c in enumerate(("sigma_pmr", "sigma_pmt")):
        a = ax[0, j]
        a.errorbar(d["r_median"], d[c], d[c + "_err"], fmt="s", mfc="none", color="0.5", ms=5, label="first DR4 version (rings_D)")
        a.errorbar(t["r_median"], t[c], t[c + "_err"], fmt="o", color="C0", ms=4, label="adopted DR4 profile")
        a.plot(rp, sp, "k:", lw=1, label="VB21 EDR3 (1D sigma_pm)")
        a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(250, 6500); a.set_title(c); a.set_ylabel("dispersion [mas/yr]")
        # < 1182": negligible field, adopted stars a subset of rings_D -> nested error sqrt(e_sub^2 - e_full^2).
        # Beyond: different field templates, fits not nested -> quadrature sum (conservative).
        m = np.isclose(np.asarray(d["r_lower"][:n]), np.asarray(t["r_lower"][:n]))
        et, ed = np.asarray(t[c + "_err"][:n]), np.asarray(d[c + "_err"][:n])
        inner = np.asarray(t["r_upper"][:n]) <= 1183
        e = np.where(inner, np.sqrt(np.clip(et ** 2 - ed ** 2, 1e-12, None)), np.hypot(et, ed))
        z = (np.asarray(t[c][:n]) - np.asarray(d[c][:n])) / e
        ax[1, j].axhline(0, color="k", lw=0.8); ax[1, j].plot(np.asarray(t["r_median"][:n])[m], z[m], "o", color="C0")
        ax[1, j].set_ylabel("(adopted - first) / err"); ax[1, j].set_xlabel("R [arcsec]")
        for k in range(n):
            if m[k]: print(f"{c} {t['r_lower'][k]:6.0f}-{t['r_upper'][k]:6.0f}: adopted {t[c][k]:.4f} first {d[c][k]:.4f} z {z[k]:+.1f}")
    ax[0, 0].legend(fontsize=8)
    fig.suptitle("omega Cen PM dispersion, Gaia DR4: adopted profile (one selection at all radii)")
    fig.tight_layout(); fig.savefig(root / "plots" / "dr4_profile_adopted.png", dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
