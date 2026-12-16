# Plan v1: a Gaia SIF crowded-field (CF) PM dispersion profile with a calibrated error model (2026-12-16)

Supersedes the kinematics verdict of docs/PLAN_2026-12-15_sif_cf.md. User position (2026-12-15): "we should be able to
average the noise out". Correct for the statistical error; the obstacle is knowledge of the error variance, which
this plan measures instead of assuming.

## 0. Why it can work, and the requirement (numbers from local files, 2026-12-15)
sigma^2 = width^2 - <eps_true^2>. Statistical error sigma_stat(sigma) ~ (sigma^2+eps^2) sqrt(2/N) / (2 sigma); a
fractional error delta in the error scale k shifts sigma by ~ (eps^2/sigma) delta.
Fisher forecast (two components, CF G-limit, assumed k = 1.3 / 1.6, sigma 0.51/0.47/0.44):

| ring | G<19: N, sigma_stat, d sigma per 1% k | G<20: N, sigma_stat, per 1% k | AGIS adopted |
|---|---|---|---|
| 300-380" | 7,343, 0.009-0.011, 0.008-0.011 | 29,894, 0.007-0.009, 0.014-0.019 | 0.510+-0.018 |
| 380-460" | 1,383, 0.022-0.028, 0.009-0.012 | 13,973, 0.012-0.017, 0.020-0.028 | 0.391/0.460 G-split (3.1 sigma) |
| 460-600" | 521, 0.038-0.050, 0.009-0.013 | 4,522, 0.025-0.035, 0.023-0.031 | AGIS better |

Requirement: k known to <= 1% (G<19) or <= 0.5% (G<20) in the target rings. CF only competes with AGIS at
300-460"; beyond 460" it is weaker and is not a target. HST overlap of CF (G<19, matched within 0.04"):
0-150" 40,757 (33,576 hq); 150-300" 40,471 (34,328 hq); 300-380" 2,146 (889 hq); 380-470" 57; beyond 0.
So k is calibrated mostly inside 300" and must TRANSFER to lower crowding at 300-460". The transfer is the crux.

## 1. Data (Phase A)
A1. Server table vasily.ocen_cf_src = gaia_dr4.crowded_field_source within 0.25 deg (900") of the centre, columns:
    source_id, region_name, ra, dec, *_error, parallax, pmra, pmdec, all 10 correlations, pseudocolour(+error),
    is_spurious, matched, astrometric_primary_flag, astrometric_duplicate_source_id, n_scans,
    astrometric_n_obs_al, astrometric_n_good_obs_al, astrometric_gof_al, astrometric_chi2_al,
    astrometric_excess_noise, astrometric_matched_transits, visibility_periods_used, astrometric_sigma5d_max,
    matched_transits, ipd_gof_harmonic_amplitude, scan_direction_strength_k1..k4, scan_direction_mean_k1..k4,
    phot_g_mean_mag, phot_g_mean_flux_over_error, phot_g_n_obs. EXPLAIN first; download est ~600k rows, ~200 MB.
A2. Identity: CF source_id -> gaia_source rows via winning_source_id_astro (local ocen_dr4_cf.fits and agis).
    Flag (i) superseded nominal stars whose AGIS solution is in the Q_DR4 ring sample -> excluded from the CF
    kinematic sample (no double counting); (ii) astrometric_duplicate_source_id / primary_flag duplicates -> keep
    the primary only; (iii) is_spurious -> drop.
A3. App. C bias: nominal = CF + aG + b (omega Cen pmra -0.097, 1.093; pmdec -0.038, 0.453), applied per star.
    Test: CF member centre flat in G within 0.01 mas/yr per mag after correction (already seen: -3.30/-3.24/-3.24).
A4. Positions to a common epoch with HST via the pair-offset histogram peak (measured (-0.055, -0.105)").

## 2. Quality selection, frozen before any dispersion is computed (Phase A5)
No dispersion is looked at until frozen. Cuts: not spurious; primary; 6p; visibility_periods_used >= 20;
astrometric_n_good_obs_al/astrometric_n_obs_al >= 0.8; quoted 1D error <= 1.0 mas/yr; G <= 19.5 (Eddington bias
stays >= 1 mag from the limit). Thresholds on gof/chi2/excess_noise chosen from the CF-HST WHITENED-DIFFERENCE tails
(like the Q_DR4 parallax-pull rule): keep a slice if its robust whitened width <= 1.2 x the cleanest slice and the
|z|>4 fraction <= 0.5%. The whitened difference does not involve the cluster dispersion.

## 3. Error model calibrated on CF - HST (Phase B)
B1. Match CF to oMEGACat (0.04" after offset). d = (mu_CF + AppC) - mu_HST. HST PMs are relative and locally
    corrected: subtract a smooth mean field m(x, y) (2D spline, ~60" knots) fitted to d of all matched members;
    report its RMS (Codex gate: <0.03 mas/yr per component on held-out blocks).
B2. Covariance model of d: C_d = C_true,CF + C_HST, with C_true,CF = s^2(G, rho, ...) * C_quoted,CF + b^2 I (floor),
    C_HST = quoted HST (x1.077^2 for unflagged; hq only for calibration by default). rho = local crowding metric
    (neighbour flux within 1" and 2" from the combined nominal+CF catalogue, positions and G only).
    Candidate models, chosen by held-out log-likelihood (5-fold spatial CV, folds = azimuthal sectors x radius):
      M1 s = const; M2 s = s(G) (piecewise linear in G); M3 s = s(G, log rho); M4 = M3 + floor b(G).
    Likelihood: 2D Gaussian with full covariance + a broad outlier component (mismatches) of free fraction.
B3. Transfer tests (frozen pass/fail):
    T1 radius at fixed crowding: within 0-380", residual whitened width vs radius at fixed (G, rho) flat within
       1% (slope consistent with zero at 2 sigma).
    T2 extrapolation in crowding: fit on rho above the 300-380" median, predict the whitened width of the lower-rho
       stars (incl. 300-380") -> 1.00 +- 0.01 (G<19).
    T3 hq vs non-hq HST at 300-380": the non-hq widths must be explained by the 1.077 HST factor.
    If T1-T2 fail at 1% but pass at 2%, the CF profile is reported only as a cross-check, not as data.
B4. Uncertainty of k: posterior draws of the error-model parameters (bootstrap over CV folds); propagated in C3.

## 4. Dispersion measurement (Phase C)
C1. Chain validation inside HST footprint (blind to the 300-460" result): rings 150-225, 225-300" with the error
    model calibrated on the OTHER half of the azimuth sectors; compare with our HST dispersion profile at the same
    radii (independent stars' dispersions). Pass: |CF - HST| < 2 sigma_comb in every ring and mean pull within +-1.
C2. Production rings 300-380, 380-460" (and 460-600" as a low-weight check) with outer_gaia_dr4.measure_rings
    (cluster Gaussian in R/T, per-star covariance from B2, depth term, field template). The template must match
    the CF G range (to 19.5) and error ceiling; check the far-field AGIS template covers G 19-19.5, else build one.
    Field fraction at 300-460" expected small (count it).
C3. Systematics: re-run C2 over 50 error-model posterior draws -> sigma_k,syst per ring, reported separately.
C4. Injection pilot (50 realisations): stars at the real positions/G with eps_true from the adopted model and a known
    sigma(r) (adopted AGIS/HST profile); gates: |bias| < 0.3 sigma_stat, coverage >= 44/50, pull SD 0.8-1.2.
    Injection with a 1% wrong k to check the C3 sensitivity numbers.
C5. Comparison (only after C1-C4 pass): CF vs AGIS rings 300-380, 380-460"; CF G<18 vs 18-19.5 at 380-460" for the
    open sigma_T question. Overplot per-star PM distributions with the fitted model.

## 5. Phase D (feasibility only): epoch-split check without k
crowded_field_epoch_astrometry is DataLink-only (not in WSDB). Probe the ESA archive for ~100 stars: format (AL-only
1D abscissae or 2D?), columns, scan angles. If PMs can be refitted from two disjoint epoch halves, cov(mu_1, mu_2)
estimates sigma^2 with errors cancelling (if epoch errors are independent; persistent blends violate that).
Decision after the probe; no bulk download without approval.

## 6. What does not happen
No CF data in the mass-model likelihood without user approval; no error inflation that is not the B2 calibration
(the calibrated model is itself proposed to the user); no change of the adopted AGIS profile.

## 7. Code and tests
src/ocen_dm/kinematics/cf_dr4.py: load/identity/AppC, matching, error-model likelihood (M1-M4), whitening.
bin/dr4/cf_fetch.py, cf_calibrate.py, cf_rings.py, cf_inject.py.
tests/test_cf_dr4.py: AppC sign (nominal = CF + aG + b); full-covariance whitening with correlated errors
(rho=0.5) recovers unit width; error-model recovery on synthetic data (k(G) known, 1% accuracy at N=4e4);
dispersion recovery with correlated errors (Codex: existing mixture tests use zero correlation); identity
dedup unit test.
Compute: 1 core, local; WSDB: one EXPLAINed CREATE TABLE + one download.

## 8. Decision gates (frozen)
B1 mean-field RMS < 0.03; T1/T2 at 1%; C1 pass; C4 pass -> report CF rings as candidate data (user decides).
Any failure -> stop at that step, record, report.

---

# Plan v2 (2026-12-16, after docs/reviews/fable_cf_kinematics_plan_20261216.md and codex_cf_kinematics_plan_20261216.md)

What the reviews changed (both checked on the data):
- Star by star against HST hq with a local mean removed, k = 1.08-1.29 at G 16-19.5 (Fable), not 2-4.5. Bright stars
  carry an extra ~0.2 mas/yr that is at least partly a spatial bias pattern. k falls with radius at fixed G and has
  not flattened at the HST edge, so a 1% transfer from HST alone is not available (~3%).
- CF parallax pulls work in the target rings: k_plx = 1.06-1.09. But k_pm/k_plx = 1.13 -> 1.04 with radius, so
  parallax is a prior and a check (~3%), not a 1% calibrator.
- Errors are non-Gaussian (rms/MAD 1.04-1.06, 0.8% beyond 3 sigma): core + wing model, the same one in the ring fit.
- astrometric_primary_flag is false for every CF row (it means attitude/calibration participation): not used.
  Duplicates are removed with astrometric_duplicate_source_id instead.
- 1.077 is an HST dispersion ratio, not an error factor; HST errors (~0.05) are <1% of the difference variance and
  are taken as quoted.

v2 procedure (frozen before any target-ring dispersion is computed)
1. Sample: quality_mask in src/ocen_dm/kinematics/cf_dr4.py (not spurious, no duplicate id, 6p, >= 20 visibility
   periods, >= 80% good AL obs, G <= 19.5, quoted 1D error <= 1.0). No primary flag.
   Disjointness: drop every CF star within 0.15" of an AGIS star in the adopted DR4 ring sample (rings_D selection)
   -> CF and AGIS rings share no star. Count reported.
2. Error-model SHAPE from CF - HST (hq, 0.04" matches; 0.04-0.15" matches as a check of the outlier term):
   d minus a mean field of 50" cells fitted on the training stars only. Model: s(G) at nodes 16, 17, 18, 19, 19.5,
   times exp(beta log10 crowding), core + wing (fw, w) + 0.1% broad outliers. Training stars r < 225"; held out
   225-300" and 300-380". Reported: the amplitude K_HST(band) that the held-out band needs.
3. Spatial bias variance p^2: pair covariance of the mean-field-free residuals d at 2-60" separation (minus the
   white-noise term) in the HST footprint, after removing the rotation the HST local correction took out
   (smooth 50" cell mean field). p^2 enters the ring fit as a fixed variance; fits with p^2 = 0 are also reported.
4. Ring estimator (primary): per ring fit sigma_R, sigma_T, mean_R, mean_T, a free error amplitude K (multiplying
   the calibrated shape), field fraction and a free 2-D Gaussian field in absolute PM (convolved with the errors).
   K is identified by the spread of quoted errors within the ring. Cross-checks of K: K_HST transfer (step 2)
   and K_plx x R (parallax pulls in the ring times the HST-measured ratio R at 225-380").
5. Same-star validation (Fable 21a): at 225-300" and 300-380", CF rings (K free) of HST-matched stars vs our HST
   estimator on the same stars. Gate: |CF - HST| < max(0.015, 2 sigma_diff) in sigma_R and sigma_T.
6. Semi-empirical injections, 50 per target ring: true sigma from the adopted profile; errors drawn as real CF - HST
   residual vectors of stars with matching G and crowding (keeps wings, anisotropy, non-Gaussianity), rescaled by
   the star's error ratio. Gates: |bias| < 0.3 sigma_stat, coverage >= 44/50.
7. Target rings 300-380", 380-460" (460-600" low weight). Also a run with raw quoted errors (K = 1, no wing) as
   the reference. Comparison with the adopted AGIS rings, and the G < 18 vs 18-19.5 split at 380-460".
Optimiser: Nelder-Mead multistart then trust-region polish; convergence checked (gradient, Hessian positive
definite); errors from the profile likelihood.
The calibrated error model (s, beta, wing, K, p^2) is an externally calibrated error model, not an ad hoc inflation;
it is reported to the user and no CF ring enters the mass-model likelihood without approval.
