# Review of docs/PLAN_2026-12-16_sif_cf_kinematics.md (Fable, 2026-12-16)

Labels: [V] measured here from local files, [E] estimate from those numbers, [A] assumed.
Local reads (1 core, no WSDB, no fit): `data/raw/gaia_dr4/ocen_dr4_cf.fits`, oMEGACat `catalog_and_selections.fits`.
CF rows with a PM, r < 700"; App. C applied; match at offset (-0.055, -0.105)"; HST hq; k = MAD-based width of the
whitened CF - HST difference (HST error x 1.077 included), per component. Not plotted: the numbers below are
diagnostics for the plan, not results.

## Executive summary

- **Section 0 is right** [V]: I reproduce N, sigma_stat and the per-1% sensitivities. But the plan cuts at G <= 19.5,
  which is not in the table: 300-380" N 17,200, sigma_stat 0.007-0.009, 0.011-0.015 per 1% k; 380-460" N 5,361,
  0.015-0.020, 0.014-0.020.
- **My previous k = 2-4.5 was wrong** (width minus dispersion, no mean field removed). Star by star, with a 50" cell
  mean field removed, k = 1.08-1.29 at G 16-19.5 [V]. The user's position is better founded than the 12-15 verdict.
- **k falls with radius at fixed G, and has not flattened at the HST edge** [V]: G 18-19: 1.29, 1.19, 1.13, 1.15 +- 0.04
  (0-150, 150-225, 225-300, 300-380"); G 19-19.5: 1.27, 1.21, 1.13, 1.08 +- 0.04. A transfer to 380-460" at 1% from
  HST alone is not supported; 3% is realistic [E].
- **The errors are not Gaussian** [V]: rms(|z|<5)/MAD = 1.04-1.06 and 0.8% beyond 3 sigma in every bin. "k to 1%" is
  undefined until the error model has a core and a wing; a single scaled Gaussian is wrong by 4-6% depending on the
  estimator.
- **Parallax pulls work as an in-ring calibrator, partly** [V]: k_plx tracks k_pm, but k_pm/k_plx = 1.13, 1.08, 1.04
  with radius (G 18-19), not a constant. It removes about two thirds of the radial trend.
- **Best route: fit k in the ring.** With one free amplitude of k per ring, Fisher gives sigma_stat 0.011-0.014
  (300-380", G < 19.5) and 0.024-0.032 (380-460") [V], with k itself constrained to 0.7-1.3%. No transfer needed;
  HST and parallax become priors and checks.

## Q1. Forecast and the 1% requirement

1. Formulae and table numbers confirmed (e.g. 300-380" G < 19: 0.0087/0.0111 and 0.0080/0.0113) [V].
2. The assumed k = 1.3/1.6 is pessimistic: in-ring expectation is 1.08-1.15 [E]. Redo the table at G <= 19.5.
3. 1% is right for parity with AGIS at 300-380" (0.018). At 380-460" G < 19, sigma_stat 0.022-0.028 dominates and 2%
   is enough; the 0.391 vs 0.460 question is then answered at about 2 sigma at best [E].
4. Add the missing term: an unremoved spatial pattern of RMS p adds p^2 to the variance. p = 0.10 mas/yr shifts sigma
   by 0.010 at sigma 0.5 [E]: the same size as the k requirement.

## Q2. Error model (B2)

5. Replace the single Gaussian by a two-component error (core scale, wing scale, wing fraction), each a function of
   G and crowding. Use the identical mixture in the ring likelihood. Tests must quote MAD-k and likelihood-k both.
6. Match radius biases the calibration [V]: 4-11% of CF stars in the footprint match HST only at 0.04-0.15". Those
   have k_plx 1.20-1.24 (vs 1.09-1.15) and 1.6-4.7% beyond 3 sigma. In the target rings they cannot be removed.
   Calibrate on 0.15" matches with the mismatch component, or freeze a cut that exists without HST (position error,
   n_scans) and show the two populations then agree.
7. Mean field: the cell-to-cell RMS of the CF - HST mean is 0.20-0.21 mas/yr per component [V], mostly rotation that
   HST's local correction removed. The B1 gate "< 0.03" must be worded as the held-out residual about the smooth
   m(x, y), not the RMS of m. Split m into the known rotation plus a CF residual pattern; the residual RMS is the p of
   item 4 and has to be carried into the rings (fit ring means in 8 azimuth sectors; propagate the variance).
8. Add anisotropy: whiten along the major and minor axes of each star's quoted PM covariance and require equal k.
   A scan-direction error gives unequal k and would bias sigma_R against sigma_T.
9. Add the blend test: slope of d on mu_HST. A CF PM that is a flux-weighted blend of two members gives a negative
   slope and a low sigma. Measured, after the HST-noise dilution (-0.008): -0.004 +- 0.003 [V]. No effect above 1%.
   Keep it as a frozen gate (|slope| < 0.01).
10. App. C residual: fit the mean d against G within the mean-field model; require < 0.01 mas/yr per mag. CF
    parallaxes show a G-dependent zero point (median 0.39 at G 17-18 to 0.72 at G 19-19.5 mas, true 0.184) [V], so
    G-dependent biases in CF are large. Remove a per-G median before forming parallax pulls.
11. Spatial CV folds are right for the mean field. For s(G, rho) the informative fold is leave-one-radial-zone-out:
    fit r < 225", predict 225-300" and 300-380". That is the transfer, measured.

## Q3. Transfer tests

12. T1 will fail as written: k drops 14-17% from the centre to 300-380" at fixed G [V]. It is only a test if rho
    absorbs the trend, so state it that way and expect M3/M4.
13. T2 cannot reach 1%: about 1,730 hq stars at 300-380" G < 19.5 give k to 1.5% [E]. Gate on |delta| < 2 sigma_stat
    and report sigma_stat.
14. T3 as worded tests nothing: HST errors are 0.046 (hq) and 0.053 (non-hq) against CF 0.6-0.8, under 1% of the
    variance [V]. Reword: k(non-hq) = k(hq) within 2 sigma. Then use non-hq at 300-380" (1,257 more stars at G < 19).
15. Add T4, parallax. In-ring k_plx (all CF, per-G median removed): 300-380" 1.094 +- 0.012 (G 18-19), 1.061 +- 0.009
    (19-19.5); 380-460" 1.067 +- 0.027, 1.086 +- 0.015 [V]. Cluster depth adds < 0.001 mas. Model k_pm = R x k_plx
    with R(G, rho) calibrated on HST; R = 1.03-1.05 at 225-380" [V], uncertain to about 3% [E]. Field stars must be
    in the pull model.
16. Add T5, in-ring self-calibration (primary estimator): fit sigma and one amplitude of k per ring, k(G) shape fixed
    from items 5 and 15. Assumptions to test in the HST footprint: sigma independent of G over 17-19.5 (measure it
    with HST at 225-345") and no G-dependent field leakage. Pass: fitted amplitude within 2 sigma of the R x k_plx
    prediction. Disagreement stops the chain.
17. Superseded stars with AGIS solutions: 652 pass Q_DR4-like cuts, all G > 19 (previous review) [V]. No power; drop
    that idea.

## Q4. Membership, template, double counting

18. New CF sources have no colour, so there is no CMD membership. The field must be a PM-space component with its
    intrinsic (deconvolved) distribution convolved with each star's CF covariance; a template built from AGIS-error
    stars is not valid as is [A: not checked in `measure_rings`].
19. Count the field at G 19-19.5 from AGIS/CF density beyond the cluster before C2; freeze the fraction.
20. A2(i) is right. Also state that the CF and AGIS rings share no star, and count the CF stars in A2(i).

## Q5. C1

21. Not circular, but it tests transfer in azimuth, which is not the crux. Replace by: (a) same-star test, dispersion
    of matched stars from CF against HST for the identical stars, where sampling noise cancels; (b) the radial
    hold-out of item 11; pass |CF - HST| < 0.010 mas/yr and < 2 sigma.
22. C4 is circular for k by construction. Add a semi-empirical injection: draw the real d vectors from HST-matched
    stars of the same G and rho as errors. That tests the wings.

## Q6. Rules

23. M4's floor b and the B2 scales are error inflation by definition. They are allowed only as an externally
    calibrated model, with explicit user approval before C2; say so in section 8.
24. One pass only: a C1 failure must not lead to a new error model chosen after seeing dispersions. Freeze the model
    family, the CV rule and item 16's assumptions before C1.
25. Phase D: keep the probe; drop nothing else.
