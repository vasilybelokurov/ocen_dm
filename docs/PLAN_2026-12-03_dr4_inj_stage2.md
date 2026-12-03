# Plan (for adversarial review): V2 stage-2 injections for the DR4 outer rings

Status: v1, 2026-12-03. Parent plan: docs/PLAN_2026-12-03_dr4_outer_members.md (v3). Blinding was dropped by the user
(2026-12-03); the outer rings have been fitted.

## What exists (all committed)

- Ring fits 300-5500" (bin/dr4/ext_rings_unblinded.py; results/dr4/ext/rings_ext_{A,M,T}.ecsv): production estimator
  `outer_gaia_dr4.measure_rings` -> `outer_profile.dispersion_2d` (per-ring 2D PM mixture: cluster Gaussian in R/T with
  per-star error covariance + LOS depth term, plus a fixed-shape empirical field density in absolute PM from
  `selection.field_template.field_density_2d`, selection-matched on err_max and G range). Stars: Gaia DR4 AGIS, Q_DR4,
  G < 20.5, error ceiling 0.4 sigma_VB21(R) (0.091 mas/yr beyond 2400"), S2 one-sided parallax cut, S3 dereddened CMD
  window (bin/dr4/ext_e1.py, ext_e2.py). Field template: 3.0-4.5 deg, same S2+S3, tail mask PA 120 +- 45 deg.
  Variant A (all azimuths), outer rings (sigma_R / sigma_T, mas/yr; N_cluster; f_field):
    2400-3000  0.198+-0.008 / 0.221+-0.009   393   0.84
    3000-3700  0.195+-0.013 / 0.202+-0.012   166   0.94
    3700-4500  0.172+-0.017 / 0.190+-0.018    90   0.98
    4500-5500  0.192+-0.032 / 0.246+-0.047    46   0.99
- E2 field-model tests (counts only): out-of-radius predictions and in-ring PM control windows pass (chi2 20.0/12).
- V2 stage 1 (bin/dr4/ext_injections.py): 500 realisations per outer ring, variant A. Field = N - Nc stars drawn from
  the far template (residual PM vectors placed at random real-ring positions; error = template mean PM error, no
  correlation); cluster = Nc stars with positions, G and full error covariance from real ring stars with |dmu| < 1,
  velocities Gaussian with truth = the real-ring fit, k = 1; fit density from a bootstrap resample of the SAME template;
  no depth term injected or fitted. Result: 2400-4500" bias <= 0.09 sigma_stat, pull sd 1.03-1.09, 68% coverage
  0.64-0.68; 4500-5500" bias +0.15/+0.27 sigma_stat, pull sd 1.11-1.12, coverage 0.63, sigma_stat 0.029/0.036.

## Proposed stage 2 (trimmed from the v3 grid of 24,000 fits)

One change at a time relative to stage 1, 200 realisations x 4 outer rings each (3,200 fits; ~2 s/fit measured ->
~1.8 core-h, ~15 min on 8 cores):

  C1 winged velocities: 90% Gaussian(sigma) + 10% Gaussian(3 sigma) (same total N_c).
  C2 binaries: a fraction f_b = 0.1 of cluster stars get an extra PM offset from a binary orbit model (parameters to
     be set from the omega Cen binary fraction literature; UNVERIFIED values).
  C3 error scale k = 1.10: injected errors scaled by k, fit uses raw (quoted) errors.
  C4 error scale k = 1.15.
  (The no-DM N-body velocity family of v3 is dropped from stage 2.)

Outputs per ring and case: bias (mas/yr and in sigma_stat), pull s.d., 68% coverage, failure fraction; plot of the
recovered-sigma histograms vs truth. Gates (from v3): report bias; admission needs |bias| < 0.3 sigma_stat, pull s.d.
within 0.9-1.1, sigma_stat <= 0.03. Ring 4500-5500" already fails sigma_stat in T and is flagged.

## Known open points not addressed here

f_c(r) gradient within a ring (E3), bright/faint split (V3), per-ring PPC (V5), tail-sector out-of-equilibrium stars,
inner-ring CMD losses from crowding (S3 ridge measured at 0.45-0.67 deg), the possible red offset of the S3 ridge vs the
outer-ring sequence (seen by eye).
