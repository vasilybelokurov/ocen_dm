# Adversarial review, round 1: docs/PLAN_2026-12-03_dr4_outer_members.md (v1)

Two independent Opus referees, read-only access to the repository, the local DR4 cone and the DR4 doc pack; no
database access. [N] = checked numerically by the referee on data/raw/gaia_dr4/ocen_dr4_agis.fits with Q_DR4;
[R] = reasoning only. Lead-author checks are marked "Verified".

## Referee A (statistics / estimator)

1. FATAL -- the template annulus holds a narrow cluster-like PM peak, made dominant by CMD+parallax selection [N].
   At 1.6-2.0 deg (current error ceiling, crude inner CMD window, |plx pull| < 3), surface density in |dmu| rings
   0-0.25/0.25-0.5/0.5-0.75/0.75-1/1-1.25 mas/yr = 137.5/47.5/15/17/24 per (mas/yr)^2: 55 stars within 0.5 vs ~13
   expected (8x); 244 vs ~30 without the ceiling; 113 vs ~8 at 1.0-1.3 deg. Concentrated at PA 90-135 and 270-315
   (tails), ~2x elsewhere, so +-30 deg tail masking does not clean it. PM-only: ~2x (229 vs ~105) -> present in
   production. T2/T3 inherit it. Fix: field from >~3 deg off-track, or CMD sidebands at the ring's radius; fitting
   f_c in the template with the model fixed is circular.
2. MAJOR -- the Gaussian estimand depends on contrast [N; dispersion_2d sims, 400 stars, real template field, 60
   realisations]: Gaussian 0.22 -> PM-only 0.2165, CMD+plx 0.2228; core 0.20 + 10% at 0.50 (2nd moment 0.247) ->
   0.2081 vs 0.2207 (sigma_stat ~0.009). Fix: define the estimand; non-Gaussian injections in T3; T4 vs
   injection-predicted difference.
3. MAJOR -- error ceiling: 0.4 x VB21 sigma(R) clamps at 0.2277 beyond 2400" -> 0.091 mas/yr; only 3.9% of G 19-20.5
   stars pass in 2400-3000" [N]. Parallax k applied but PM k not (R5). Fix: explicit sigma-independent ceiling;
   k_PM a measured nuisance in T3.
4. MAJOR -- normalisation: (a) P_c from rings 4-7 vs outer G-truncation by the ceiling -> condition on G
   (P_c(colour|G), F(.|G), f_c(G)); (b) parallax-pull binning needs the 1/(k sigma_plx) Jacobian; (c) f_c constant
   within a ring while the cluster density falls ~4x per ring [N] -> f_c(r) power law.
5. MAJOR -- CMD model from PM-selected members leaks velocity information (wings down-weighted) [R]. Fix:
   background-subtracted CMD (ring minus area-scaled template), no PM.
6. MAJOR -- T3 circular (injections drawn from the fit's own CMD/parallax model). Fix: real photometry/parallax of
   members from rings not used for P_c, or isochrone stars with outer-ring errors.
7. MAJOR -- gate statistics: coverage +-3.3 pts at n=200 is 1 sigma (fails 32% by chance); pull-sd window ~2 sigma;
   T4 |Delta| < 1 sigma in 18 ring-components passes with p ~ 0.001; template noise ~0.5 sigma_stat not resampled.
   Fix: 3-sigma per ring + chi^2 across rings, template resampled, >= 500 realisations.
8. MAJOR -- T2 has no power (same annulus, same peak, correlated splits, RingFitError outcomes, boundary test).
   Fix: train at one radius, test at another, independent patches.
9. MAJOR -- blinding leaks: T1 uses outer PM-window counts; template choice and wiring decided after unblinding;
   measure_rings can be run with new edges unguarded. Fix: pre-register rules in freeze.json; guard in measure_rings.
10. MINOR -- T1 measures the wrong thing: PM-only purity within 1 mas/yr is ~96% in 1900-2400" already; ~400 expected
    stars in 2400-3000" [N]. Gate on field density at the cluster peak and on injection sigma_stat.
11. MINOR -- PM-parallax conditional must use the joint 3x3 including S_c with k consistent.

Mandatory: (1) field source free of cluster and tail stars (>= 3 deg, off-track), validated out of radius;
(2) likelihood conditional on G and errors, f_c(r,G), P_c without PM selection, parallax Jacobian, sigma-independent
ceiling, k_PM reported nuisance; (3) validation redesign (non-Gaussian real-photometry injections with error-scale
misspecification; T4 vs injection-predicted Delta with chi^2/3-sigma and template resampling; T2 out-of-radius;
post-unblinding choices pre-registered).

## Referee B (astrophysics / Gaia DR4 data)

1. MAJOR -- T1 figure of merit wrong. Field fraction within |dmu| < 1 mas/yr, G < 20.5 [N]: 1900-2400" 0.03
   (excess 2750+-53), 2400-3000" 0.09 (1069+-35), 3000-3700" 0.25 (476+-26), 3700-4500" 0.56 (175+-22), 4500-5500"
   0.90 (38+-24); with parallax + CMD window (+-2.5 widths): 0.01/0.03/0.10/0.28/0.67 (outermost 51+-15). CMD helps
   only beyond ~3000". Fix: local contrast at mu_sys or Fisher information on sigma.
2. MAJOR -- faint DR4 PM errors underestimated: inferred sigma_int with raw errors rises with G in every ring
   (1182-1900": 0.285 -> 0.304 from G 15-18 to 20-20.5; 2400-3700" 0.24 -> 0.294) [N]; k ~1.09-1.11 at G 20-20.5,
   ~1.0 at 19.5-20 (DPACP-215). Faint share grows outward -> spurious flattening. Ceiling unspecified (clamp ->
   0.09, G <~ 19.2). Fix: freeze a ceiling, bright/faint G-split pass/fail gate per ring, report k.
3. MAJOR -- template contains cluster stars: PM-window density 251+-11, 162+-8, 155+-9, 137+-8 per deg^2 at
   1.0-1.3, 1.3-1.6, 1.6-1.8, 1.8-2.0 deg (8.7 sigma excess at 1.0-1.3). Production template (r >= 3600") carries
   ~300 cluster stars at mu_sys. Fix: >= 2-3 deg template as default; recompute the R3 reference with it.
   Verified (lead): 248+-11, 162+-8, 156+-9, 138+-8 per deg^2; offset control window flat at 63-80.
4. MAJOR -- T2/T3 cannot detect a wrong field model: sector-to-sector PM-window density at 1.6-2.0 deg 118-196 per
   deg^2 vs Poisson +-12. Fix: in-ring PM control windows at equal offsets from the field centroid
   (selection/periphery_density.py); bipolar masks on ring and template.
5. MAJOR -- CMD model from rings 4-7 does not describe the outskirts: member median BP-RP at G 19.5-20.5 shifts 0.05-0.08
   mag redward from 0.25-0.4 to 0.75-1.1 deg (width 0.10-0.16); 0.1 mag bluer and 2x wider at 0.15-0.25 deg
   (blended BP/RP); ebv 0.085-0.184 between sectors at 1.6-2.0 deg. Fix: P_c from 0.45-0.67 deg members, deredden
   per star, test sigma vs colour offset; a wide hard window is safer.
6. MAJOR -- Jacobi radius inconsistent: JOURNAL 2026-09-19 (AGAMA McMillan17) gives 90 pc at pericentre (0.95 deg),
   185 pc at the present position (1.95 deg); King r_t ~48' (Harris 2010, arXiv:1012.3224, not re-checked). Cluster
   detected beyond every pericentric value (175+-22 at 1.03-1.25 deg); ~45 Myr after pericentre, t_cross(100 pc)
   ~16 Myr -> outskirts out of equilibrium. Verified (lead): JOURNAL lines 2568-2569.
7. MAJOR -- T9 not quantitative: A_nodm snap_today projected; outer ring counts normalised to 1900-2400" are
   0.41/0.18/0.096/0.046 (N-body) vs 0.39/0.17/0.064/0.014 (data); ~3x too extended beyond 1.25 deg; non-rotating;
   54 pc from the observed position; 50-140 particles per outer ring. Fix: qualitative null only, or match density.
8. MINOR -- DR4 [M/H] unusable (member median -0.8 vs true ~-1.6; field -0.33/-0.50 at G 19-20; none at G > 20).
9. MINOR -- parallax nearly useless at G > 19 (87-98% of PM-window field passes 3 sigma); use as a one-sided cut.
   AGIS origin 99.3-99.8% at every radius -> supersession not an issue.

Mandatory: (1) T1 -> local contrast/Fisher; template from >= 2 deg by default; in-ring PM control windows; recompute
the R3 reference with the clean template; (2) frozen error ceiling + bright/faint G-split gate per ring; (3) one
documented Jacobi radius; CMD model from outskirt members, dereddened; T9 qualitative.
