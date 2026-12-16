"""POST-FAILURE DIAGNOSTIC (not an adopted model): why the CF same-star dispersions fall below HST
(results/dr4/cf/rings.json, 2026-12-16). Two hypotheses, each tested on the identical HST-matched stars:
  H1 the free error amplitude K is biased high (it absorbs any G-dependence of the dispersion): refit CF with K fixed
     at K_HST of the band (measured from CF - HST differences, no dispersion involved) -> CF should then match HST;
  H2 the dispersion depends on G (mass segregation): HST dispersion of the same stars in G < 18 / 18-19 / 19-19.5.
Outputs: results/dr4/cf/diag_samestar.json.
Usage: PYTHONPATH=src python bin/dr4/cf_diag_samestar.py
"""

from __future__ import annotations

import json
import sys

import numpy as np

from ocen_dm.kinematics import cf_dr4 as cf
from ocen_dm.paths import project_root

sys.path.insert(0, str(project_root() / "bin" / "dr4"))
from cf_calibrate import hst_table  # noqa: E402
from cf_rings import OUT, fit, prepare, ring_data, show  # noqa: E402


def main() -> int:
    S, cal, model = prepare()
    p2 = {b: 0.5 * (v[0] + v[2]) for b, v in cal["p2"].items()}
    h, hx, hy = hst_table()
    hq = np.asarray(h["selection_hq_astrometry"], float) > 0
    i_cf, i_h, _ = cf.match_hst(S["x"], S["y"], hx[hq], hy[hq], radius=0.04)
    hh = h[hq][i_h]
    res = {}
    for lo, hi in ((225, 300), (300, 380)):
        b = f"{lo}-{hi}"; kb = cal["K_HST"][b][0]
        for g1, g2 in ((0, 30), (0, 18), (18, 19), (19, 19.5)):
            sel = (S["r"][i_cf] >= lo) & (S["r"][i_cf] < hi) & (S["g"][i_cf] >= g1) & (S["g"][i_cf] < g2)
            idx = i_cf[sel]; hs = hh[sel]; order = np.argsort(idx); idx, hs = idx[order], hs[order]
            m = np.zeros(len(S["r"]), bool); m[idx] = True
            tag = f"{b} G{g1}-{g2}"
            o = {}
            o["cf_Kfix"] = fit(ring_data(S, m, S["s_cal"], kfix=kb), model.fw, model.w, p2[b], True)
            pmh = (np.asarray(hs["pmra_corrected"], float), np.asarray(hs["pmdec_corrected"], float))
            erh = (np.asarray(hs["pmra_corrected_err"], float), np.asarray(hs["pmdec_corrected_err"], float), np.zeros(len(hs)))
            o["hst"] = fit(ring_data(S, m, 1.0, pm=pmh, err=erh), 0.0, 3.0, 0.0, True, offset=False)
            if (g1, g2) != (0, 30):
                o["cf_Kfree"] = fit(ring_data(S, m, S["s_cal"]), model.fw, model.w, p2[b], False)
                show(f"{tag} CF K free", o["cf_Kfree"])
            o["K_HST"] = kb
            show(f"{tag} CF K={kb:.3f} fixed", o["cf_Kfix"]); show(f"{tag} HST", o["hst"])
            res[tag] = o
    (OUT / "diag_samestar.json").write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
