# Plan (for adversarial review): V2 stage-2 injections for the DR4 outer rings

Status: v3 after adversarial round 2 (docs/reviews/adversary_dr4_inj_round2_20261203.md). v2 and v1 kept below.

## v3

### Correction withdrawn; production consequence
- [V] Referee A (round 2) is right: the field must be counted in ABSOLUTE PM at the ring's cluster locus (the frame
  dispersion_2d scores the field in). Template stars within the 0.091 ceiling inside 1 mas/yr of the absolute locus
  (-3.23, -6.73): b > b_c 74/19,311 = 0.00383, b < b_c 42/31,474 = 0.00133, ratio 2.8 +- 0.5 (same in all four outer
  rings). The v2 "correction" (ratio 1.09, residual frame) is withdrawn.
- The tail mask leaves the template 38 % high-b; variant-A rings are ~50 % high-b. Template fraction at the locus 0.00228
  vs 0.00257 for a 50/50 mix: the production template under-predicts the field at the cluster PM by ~13 % in the
  all-azimuth rings (e.g. 4500-5500": 14.4 -> ~16.3 field stars in |dmu| < 1). Off-tail (M) and tail (T) rings have
  their own b mixes.

### Preconditions (before any stage-2 run)
  P1 b-reweighted template (the v3 "F(mu|b)", approved in the parent plan, not yet built): template stars weighted so
     their db distribution matches each ring's; requires an optional weight column in field_density_2d (tooling).
     Real rings refitted as a NEW variant (existing products kept, D4); compared with the current fits.
  P2 dispersion_2d returns the asymmetric interval (lo, hi) (tooling; no model change).
  P3 injection code: absolute-PM frame fix; RANDOM disjoint template halves (not spatial); donors = 1500-2400" members
     (|dmu| < 0.6) with the 0.091 ceiling, positions drawn from the real ring, covariance from G-matched donors rotated
     to the new PA; production depth term injected and fitted.
  P4 N-body (results/nbody/A_nodm/orbit/snap_today.npz): shift particles so centre and core (r < 5 pc) velocity equal
     the observed 6D, project each particle at its own distance with the pipeline's Sun position/velocity, pass through
     load_members unchanged; draw Nc per ring without replacement (579/255/134/67 available vs 393/166/90/46);
     state: one snapshot, equal-mass particles, no rotation, one orbit.

### Cases (fits at ~2 s; ~14,100 fits ~ 7.8 core-h ~ 1 h on 8 cores)
  B0  baseline (P3), truth = real fit, 4 rings x 500
  G   truth sigma = 0.10, 0.14, 0.25 (R = T), rings 2400-4500", paired seeds, 3 x 3 x 300
  N   no-DM N-body (P4), 4 rings x 500. PRIMARY statistic: posterior predictive -- fraction of realisations with
      recovered sigma >= observed, per ring and component. Secondary truths: (a) estimator on noiseless particles with
      no field; (b) MAD s.d.; (c) MAD s.d. of particles with Jacobi energy (McMillan17, present position) < E_crit.
  F_b held-out 2.0-3.0 deg field, b-matched IN ABSOLUTE PM, fitted with the production (P1) template, 3 x 500
  NF  N + F_b (end-to-end null), 3 x 500
  C   n = 10, 20 extra stars at the cluster PM with sd 0.6 mas/yr, paired, 3 x 2 x 300
  TB  template bootstrap refits of the REAL rings (template-noise covariance across rings), 4 x 200
  AN  analytic K (k(G) bracket; k = 1.3), D (z ~ N(0, 50 pc)), S (delta = 0.05, 0.10), binaries; one confirming run each
      (3 x 3 x 200)
  Ring 4500-5500" is pre-registered as reported only (sigma_stat >= 0.03): B0 and N only.
  K, D, S, F+- and C2 binaries are no longer injection cases beyond the confirming runs.

### Gates and what they mean
  Admission of a ring (2400-4500"): B0, F_b and NF all with |bias| < 0.3 sigma_stat (bias error quoted), upper CI of
    pull s.d. <= 1.1, asymmetric 68 % coverage >= 0.63. Fail -> ring reported only, or errors inflated by the measured
    factor ONLY with user approval.
  G: recovered-vs-true slope < 1 by > 2 sigma, or bias at 0.10 > 0.3 sigma_stat -> the outer profile cannot tell a falling
    truth from a flat one; those rings are not used against models.
  C: n_0.3 (extra stars per 0.3 sigma_stat shift) must exceed the field-model uncertainty at the locus (from F_b and the
    P1 vs current comparison); otherwise the ring is dropped (no systematic floor without approval).
  N: all-particle vs E < E_crit truths differing by > sigma_stat -> the ring is a non-equilibrium tracer (D2 flag).
  PM k(G): measured from the G dependence of fitted sigma in rings 4-8 (sigma_obs^2(G) = sigma^2 + (k^2-1)<e^2>(G));
    degenerate with partial equipartition (stated); analytic table reported, k not applied without approval.

### Not answered by this plan (user decision)
  Nothing here discriminates DM from no-DM: N tests only whether no-DM reproduces the profile (referee B: the projected
  no-DM snapshot gives ~0.2 mas/yr in these rings with most particles above E_crit at r_J = 185 pc). Options: (a) DM mock
  (tidally truncated DF with halo) through the same pipeline; (b) the B_dm run with an iterated start point (compute);
  (c) power statement: the sigma difference per ring detectable at the achieved sigma_stat (cheap).

---

## v2

Status: v2 after adversarial round 1.

### Round-1 findings accepted (verified by the lead author where marked [V])
- [V] Frame bug in stage 1: injected field residuals were taken relative to the systemic PM at the TEMPLATE star and
  re-referenced to the RING star (ext_injections.py, field block), while the estimator treats the field as invariant in
  ABSOLUTE PM. Stage-1 numbers are superseded; stage 1 is rerun with the fix (case B0).
- Circularity: field drawn from the fitting template (and injected stars present in the bootstrap fit template).
  Fix: disjoint template halves (inject from one, fit with the other) in every case; plus a held-out field.
- One truth only: add a truth grid and the no-DM N-body velocity family (pre-registered in v3; dropping it is reverted).
- Stage-1 errors were 4-12 % low in every ring (pull s.d. 1.03-1.12): report pull-s.d. CIs, use asymmetric profile
  intervals for coverage, and report an error-inflation factor (not applied without user approval).
- Gates need >= 500 realisations for gated cases; common random numbers (stage-1 seeds) for paired comparisons.
- Error scale k is analytic: bias = [sqrt(sigma^2 + (k^2-1)<e^2>_w) - sigma]; computed for k(G) from e1.json and flat
  k = 1.10/1.15/1.20/1.30; one confirming injection run only.
- Cluster donors from |dmu| < 1 are not pure at 3700-5500" (73 % at 4500-5500"): donors from 1500-2400" members matched
  in G and error.
- Depth: inject a line-of-sight spread and fit with the production depth term (stage 1 had neither).
- Tail streaming: inject a mean-motion offset in the tail sectors.
- Binaries dropped: analytic bound (f_b ~ 2 %, Wragg+2024 https://arxiv.org/abs/2411.05680; Raghavan+2010 periods
  https://arxiv.org/abs/1007.0414; 66-month averaging) gives a bias ~1e-4 mas/yr (referee B estimate).
### Round-1 claims corrected (WITHDRAWN in v3: wrong frame)
- Referee A's b-half field counts (23.3 vs 9.0 in |dmu|<1 at 4500-5500") overstate the latitude effect on the field
  SHAPE: among template stars inside the 0.091 ceiling the |dmu|<1 fraction is 0.00274 (b > b_c, n 19,311) vs 0.00251
  (b < b_c, n 31,474), ratio 1.09 +- 0.18. The template split itself is asymmetric ([V] 67,923 vs 113,723), so a b-matched
  held-out field remains a case.

### Cases (all: frame fix, disjoint template halves, donors from 1500-2400", production depth term in the fit)
  B0  baseline rerun: Gaussian, truth = real fit, depth injected as production, 4 rings x 500
  G   truth grid sigma = 0.10, 0.14, 0.25 mas/yr (R = T), 3 rings x 300 (flat-floor test: does a falling truth come back
      falling?)
  N   no-DM N-body velocities (results/nbody/A_nodm/orbit/snap_today.npz projected to the observer, particles in the
      ring, true distances -> depth, wings and tail streaming included); truth reported for all particles and for
      E < E_crit; 4 rings x 500
  F   field from the held-out 2.0-3.0 deg annulus (tail-masked, b-matched to the ring), fit with the 3-4.5 deg template;
      3 rings x 500
  F+- F with the field density within 1 mas/yr of the cluster PM scaled x1.25 and x0.8; 3 rings x 300 each
  D   depth z ~ N(0, 50 pc) along mu_sys, fit with production depth_sd; 3 rings x 300
  S   tail-sector streaming mean_R = +delta (PA 120 +- 45 both tails), delta = 0.05, 0.10 mas/yr; 3 rings x 300 each
  C   contamination tolerance: n extra stars at mu_sys with sd 0.6 mas/yr, n = 5, 10, 20; 3 rings x 300 each (v3 F1
      tolerance: stars per 0.3 sigma_stat)
  K   analytic table + one run at k = 1.2 (3 rings x 200)
  NF  N + F combined (end-to-end null); 3 rings x 500
  ~20,000 fits x ~2 s ~ 11 core-h ~ 80 min on 8 cores (to be confirmed with the user before launch).

Outputs per case/ring: bias (mas/yr, sigma_stat) with error, pull s.d. with CI, asymmetric 68 % coverage, failure
fraction, recovered vs true (G, N); one plot per case.

---

## v1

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
