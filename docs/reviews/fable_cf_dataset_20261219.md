# Fable review (2026-12-19): bias-corrected CF inner rotation dataset (brief: correlated correction uncertainty; radial extent)
- Q1: fully correlated term right in principle; likelihood.py has no covariance path (diagonal; rotation enters as streaming2 = v^2,
  per-bin v dv/sigma error; docstring already suggests a shared nuisance) -> use an explicit nuisance offset b_T with a Gaussian
  prior. 0.006 too small: anchor is at median G 14.2, sample at G~18; transfer rests on CF-HST flat in G (faint-bright -0.006+-0.008)
  and MUSE flatness (+-6% ~ +-0.017 mas/yr). Measured budget sqrt(0.0055^2+0.008^2) ~ 0.010.
- Outer CF-AGIS rings reject a constant (chi2 14.7/4, excess ~0.006). Separate inner priors: 0-150" -0.046+-0.012,
  150-300" -0.035+-(0.006 + transfer). Do not correct mean_R (d_R -0.008+-0.004, null test); non-zero d_R would make PA check essential.
- Q2: CF rings to 460", standard DR4 from 460": 300-460" is the best-calibrated zone (6,648 loose AGIS stars, median G 18.07, same G
  as CF; -0.041+-0.003, loose = strict). DR4 300-380" ring (193 stars) is noise. 460-600" as held-out validation (corrected CF vs DR4).
  No hybrid ring (hard switch via shares_stars_with). Two calibration blocks (inner bright-anchored; 300-460" G-matched).
- Dispersions: HST inside, CF cross-check. Risk: rotation from G<18.5 subtracted from second moments of F625W 20-21 HST stars; if
  faint-bin excess (-0.022+-0.008) is real mass-dependent rotation, sigma shifts ~0.013 mas/yr (2-3%).
- Conditions: PA dependence of the bias (300-460", 460-900"); explain ring-to-ring chi2; common vs split inner offset must not move
  inclination / inner rotation slope by > 1 sigma.
