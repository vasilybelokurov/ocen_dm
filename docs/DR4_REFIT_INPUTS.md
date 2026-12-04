# Gaia DR4 inputs for the dynamical refit (2026-12-03)

What changes when a fit uses Gaia DR4 instead of EDR3, and what does not. Nothing here has been fitted yet.

## Products

| product | path | built by |
|---|---|---|
| adopted DR4 ring profile (13 rings, 300-5500") | `results/dr4/profile_dr4.ecsv` | `bin/dr4/adopt_profile.py` |
| likelihood product, same schema as EDR3 | `data/processed/kinematics/ocen_pm_dispersion_dr4_ours.ecsv` | `outer_gaia_dr4.build_dr4_profile()` |
| DR4-based rotation field (MUSE + oMEGACat II + DR4 rings to 2400") | `results/rotation/rotation_field_cylindrical_20261113_dr4.json` (+ `_chain_..._dr4.npy`) | `bin/fit_rotation_field.py --gaia dr4` |

The DR4 profile: Q_DR4 quality, G < 20.5, error ceiling 0.4 sigma_VB21(R) (0.091 mas/yr beyond 2400"), parallax (S2) and
dereddened CMD (S3) cuts, far 3-4.5 deg latitude-tilted field template, production 2D mixture estimator, raw catalogue
errors, membership-weighted radial nodes. Validation: JOURNAL 2026-12-03 (E2 control windows, injections, no-DM N-body,
crowding split, G split, HST overlap 300-380" ratio 1.04 +- 0.04, DR3 vs DR4 figure `plots/ocen_profile_dr3_dr4.png`).

## How to select DR4

* Spherical / CLI (`ocen fit`): datasets `gaia_dr4_ours_radial,gaia_dr4_ours_tangential` instead of the
  `gaia_edr3_ours_*` pair; `--gaia-rotation published|ours` as for EDR3; `--gaia-dr4-r-max` (default 2400).
  The likelihood refuses any combination of a DR4 dataset with an EDR3/DR2 Gaia dataset (same stars).
* JAM (`bin/fit_jam_halo.py --gaia dr4`, or `Setup(gaia="dr4")`, or env `OCEN_GAIA_RELEASE=dr4`): the snapshot's EDR3
  Gaia profiles are swapped for the DR4 ones (same 9 rings), and every rotation term (HST, MUSE, Gaia) comes from the
  DR4-based rotation field. Output names get `_dr4`.

Defaults stay EDR3 everywhere: no existing run or script changes behaviour.

## Choices made like-for-like (tell the user; change only on request)

1. **Radial range 300-2400"** (9 rings, the EDR3 range). The four DR4 rings beyond 2400" are available
   (`--gaia-dr4-r-max 0`, `r_max_arcsec=None`) but lie partly beyond 0.95 deg (decision D2: flagged) and the last one
   has injection errors ~20 % low.
2. **Rotation field** refitted with the DR4 rings replacing the EDR3 rings (same model, same 1500 emcee steps).
3. **Instrument scale**: `GaiaDR4` is not a default nuisance (adding it would change every family); its range (0.7-1.3, as EDR3) applies only if passed explicitly in `instruments=`.
4. **380-460" ring kept as is** (user decision 2026-12-03) despite the G-split sigma_T difference (3.1 sigma).

## Not redone with DR4 (unchanged inputs)

HST (oMEGACat) and MUSE profiles; the count tracer MGE (`tracer_mge_counts_c.json`: HST counts + Gaia EDR3 G < 17
counts; JOURNAL 2026-11-15 found its outer slope confirmed by PM members); the shape q'(R) profile; distance prior.
