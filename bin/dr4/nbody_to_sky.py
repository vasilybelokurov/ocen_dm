"""Project the no-DM N-body present-day snapshot onto the sky as the pipeline sees omega Cen (case N, injection plan v3 P4).

Steps
  1. Luminous particles (species 0) of results/nbody/A_nodm/orbit/snap_today.npz; centre and core velocity by shrinking
     spheres (run_nbody.cluster_centre; core velocity within 10 pc).
  2. Shift every particle so the centre and core velocity equal omega Cen's catalogue 6D (run_nbody.OCEN_TODAY).
  3. Heliocentric (l, b, d, v_los, pm) per particle at its OWN distance (analyse_tails.to_sky: Baumgardt frame ->
     astropy Galactocentric with the solar parameters that reproduce the catalogue values), then ICRS.
  4. Residual PM = particle PM - systemic PM field of the N-body core (its own ICRS PM and v_los at the core distance),
     evaluated at the particle's position: this is what the pipeline's star-by-star subtraction leaves, including the
     line-of-sight depth effect. Positions: x = (ra - ra0) cos dec0, y = dec - dec0 about the pipeline centre.
Output: data/processed/dr4/nbody_A_nodm_sky.npz (r_arcsec, phi, res_a, res_d, dist_kpc, plus the core values) and a
printed check (core position/PM vs pipeline; ring counts and robust dispersions).
Usage: PYTHONPATH=src python bin/dr4/nbody_to_sky.py
"""

from __future__ import annotations

import sys

import numpy as np

from ocen_dm.cluster import OCEN_DEC, OCEN_RA
from ocen_dm.kinematics.perspective import systemic_pm_field, systemic_velocity_vector
from ocen_dm.paths import processed_dir, project_root

sys.path.insert(0, str(project_root() / "bin" / "nbody"))


def main() -> int:
    import astropy.units as u
    from astropy.coordinates import Galactic, SkyCoord
    from analyse_tails import to_sky
    from run_nbody import OCEN_TODAY, cluster_centre

    run = project_root() / "results" / "nbody" / "A_nodm"
    snap = np.load(run / "orbit" / "snap_today.npz"); ics = np.load(run / "ics.npz")
    lum = ics["species"] == 0
    pos, vel, mass = snap["pos"].astype(float), snap["vel"].astype(float), ics["mass"].astype(float)
    guess = np.median(pos[lum], axis=0)
    c, vc = cluster_centre(pos, vel, mass, lum, guess)
    print("N-body centre offset from catalogue [pc]:", np.round(c - OCEN_TODAY[:3] * 1e3, 1),
          " core velocity offset [km/s]:", np.round(vc - OCEN_TODAY[3:], 2))
    p = pos[lum] - c + OCEN_TODAY[:3] * 1e3; v = vel[lum] - vc + OCEN_TODAY[3:]
    l, b, d, vr, pml, pmb = to_sky(p, v)
    g = SkyCoord(l=l * u.deg, b=b * u.deg, distance=d * u.kpc, pm_l_cosb=pml * u.mas / u.yr, pm_b=pmb * u.mas / u.yr,
                 radial_velocity=vr * u.km / u.s, frame=Galactic()).icrs
    ra, dec = g.ra.deg, g.dec.deg; pmra, pmdec = g.pm_ra_cosdec.to_value(u.mas / u.yr), g.pm_dec.to_value(u.mas / u.yr)
    # core (cluster centre) values in ICRS
    lc, bc, dc, vrc, pmlc, pmbc = to_sky(OCEN_TODAY[None, :3] * 1e3, OCEN_TODAY[None, 3:])
    gc = SkyCoord(l=lc * u.deg, b=bc * u.deg, distance=dc * u.kpc, pm_l_cosb=pmlc * u.mas / u.yr, pm_b=pmbc * u.mas / u.yr,
                  radial_velocity=vrc * u.km / u.s, frame=Galactic()).icrs
    ra0, dec0 = float(gc.ra.deg[0]), float(gc.dec.deg[0]); D0 = float(gc.distance.kpc[0])
    mu0 = (float(gc.pm_ra_cosdec.to_value(u.mas / u.yr)[0]), float(gc.pm_dec.to_value(u.mas / u.yr)[0]))
    print(f"core: ra {ra0:.4f} dec {dec0:.4f} (pipeline {OCEN_RA:.4f} {OCEN_DEC:.4f}), D {D0:.3f} kpc, pm {mu0[0]:.3f} {mu0[1]:.3f}, vlos {float(vrc[0]):.1f}")
    vsys = systemic_velocity_vector(ra0, dec0, mu0[0], mu0[1], float(vrc[0]), D0)
    ea, ed = systemic_pm_field(ra, dec, vsys, D0)
    res_a, res_d = pmra - ea, pmdec - ed
    # positions about the N-body core (placed at the catalogue position, ~pipeline centre)
    x = (ra - ra0) * np.cos(np.radians(dec0)) * 3600; y = (dec - dec0) * 3600
    r = np.hypot(x, y); phi = np.arctan2(x, y)
    out = processed_dir() / "dr4" / "nbody_A_nodm_sky.npz"
    np.savez(out, r_arcsec=r, phi=phi, res_a=res_a, res_d=res_d, dist_kpc=d, ra=ra, dec=dec,
             core=np.array([ra0, dec0, D0, mu0[0], mu0[1], float(vrc[0])]))
    print("saved", out)
    cp, sp_ = np.sin(phi), np.cos(phi)
    mr = res_a * cp + res_d * sp_; mt = -res_a * sp_ + res_d * cp
    for lo, hi in ((1895, 2400), (2400, 3000), (3000, 3700), (3700, 4500), (4500, 5500)):
        m = (r >= lo) & (r < hi)
        mad = lambda z: 1.4826 * np.median(np.abs(z - np.median(z)))
        print(f" {lo}-{hi}: N {m.sum()}  MAD sd R {mad(mr[m]):.3f} T {mad(mt[m]):.3f}  plain sd R {np.std(mr[m]):.3f} T {np.std(mt[m]):.3f}"
              f"  frac |mu|>1: {np.mean(np.hypot(mr[m], mt[m]) > 1):.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
