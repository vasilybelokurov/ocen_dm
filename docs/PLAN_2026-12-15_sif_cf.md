# Plan: using Gaia DR4 SIF crowded-field (CF) data for omega Cen (2026-12-15, draft for approval)

Sources: docs/reviews/fable_sif_cf_plan_20261215.md, docs/reviews/codex_sif_cf_plan_20261215.md, DPACP-204
(Gaia Collaboration, Mints, Weingrill et al. 2026). Nothing has been fitted; only local reads of
data/raw/gaia_dr4/ocen_dr4_cf.fits and ocen_dr4_agis.fits.

## Summary
- CF gives 476,849 proper motions within 2 deg, 360,182 of them for stars with no other Gaia PM; 310,599 lie inside
  300". None has been used.
- The quoted CF PM errors are too small by a factor k that depends on G and radius. Inside 150", k is about 4.5 at
  G 13-15, 2.0 at G 16-17 and 1.35 at G 18-19. The implied true error per star is 0.35-0.6 mas/yr at every G, about
  the size of the dispersion (0.5-0.7 mas/yr). (Fable estimate, checked independently by Claude: G 13-15 at r < 150"
  has quoted error 0.13 but robust width 0.88 mas/yr.)
- The App. C correction is nominal = CF + aG + b (omega Cen: pmra a = -0.097, b = 1.093; pmdec a = -0.038,
  b = 0.453). With it applied, the CF centre is flat in G at about (-3.25, -6.68), matching AGIS mu_sys
  (-3.23, -6.74). The Fig. 7 value (-2.89, -5.76) is not reproduced and should not be used.
- Where the reviewers agree: CF does not go into the likelihood now; no pooling with HST or AGIS; any error scale
  must be measured star by star and approved by the user, never forced to agree with a dispersion.
- Where they differ: Fable rejects CF kinematics outright and uses CF positions and G only (crowding, counts). Codex
  ranks an astrometric audit first and would admit CF kinematics after a held-out calibration passes strict gates.
  Fable's numbers predict that audit fails its own gates (quoted 0.25-0.43 mas/yr vs true ~0.6-0.75 at
  150-300", G 16-18).

## Proposed steps (each needs your OK)

### S1. Decisive kinematic pilot, local files only (~30 min, 1 core)
CF minus HST oMEGACat, star by star, inside 300". Match on the peak of the pair-offset histogram; apply App. C;
remove HST's local mean (HST PMs are relative); bins of G (13-15, 15-16, 16-17, 17-18, 18-19) and radius (0-150,
150-300"). Use the full 2x2 CF covariance. Plot the difference histograms over the Gaussian expected from the
quoted errors.
Measured: k = robust width of the whitened difference per bin; fraction beyond 4 sigma; spatial map of the mean
difference (blocks of ~60").
Drop CF kinematics (frozen now) if any of these hold:
 (i) k > 1.3 in any bin with quoted error < 0.3 mas/yr;
 (ii) k varies by > 10% across G or radius;
 (iii) 4-sigma tail fraction > 1%;
 (iv) the held-out RMS of the mean-difference field is > 0.03 mas/yr per component (Codex gate).
If all pass, the next step is Codex's 50-realisation injection with gates: |bias| < 0.02 mas/yr, coverage
>= 44/50, pull SD 0.8-1.2. Expected outcome (from Fable's widths): fail on (i) and (ii).

### S2. Crowding measure for AGIS stars at 300-600" (positions and G only)
This revisits the open 380-460" sigma_T G-dependence: 0.391 +- 0.013 at G < 18 vs 0.460 +- 0.018 at G 18-19.5, a
3.1 sigma difference. On 2026-12-03 you kept that ring as it is, so this is a diagnostic only.
Data: all gaia_source rows inside 700" (source_id, ra, dec, G, astrometry_origin, winning_source_id_astro). The 2p
nominal rows are not local, so this needs a 4-column pull from the existing server cone table (WSDB, seconds).
Remove duplicates: gaia_source_environment rows within 120 mas of a CF row; keep one row per
winning_source_id_astro.
Metric per Q_DR4 star: summed neighbour flux within 1.0" and 2.1" divided by the star's own flux.
Threshold frozen on parallax pulls (same rule as Q_DR4) before any dispersion is looked at.
Test: sigma_T in 380-460", G 18-19.5, clean vs crowded halves; overplot the PM distributions.
 Pass: clean half within 1.5 sigma of 0.39 and crowded half higher by >= 2.5 sigma -> propose the cut to you.
 Fail: difference < 1.5 sigma -> crowding by resolved neighbours ruled out; recorded.
A cut that is adopted also needs a 50-realisation injection: bias < 0.3 sigma_stat in rings 4-9.

### S3 (optional). Count profile from one catalogue
Deduplicated nominal + CF catalogue; completeness vs HST inside 300" by G and r. Adopt the faintest G with >= 95%
completeness that is flat within +-3% over 0-300", at least 1 mag above the CF limit (Eddington bias). If nothing
fainter than G = 17 passes, stop.
Mask spike artefacts around G < 10 stars. Overplot on the current HST + G < 17 counts and the tracer MGEs.
 Agree within errors -> validation only.
 Tie normalisation off by > 2 sigma -> propose a tracer refit.
Needs crowded_field_coverage_map (and is_spurious from crowded_field_source if used).

## Rejected (both reviewers, or Fable with Codex deferring)
- Mass segregation from a G-dependent dispersion: the App. C bias and k(G) are degenerate with the signal.
- Epoch-astrometry refit: it uses the same detections, so it adds nothing without a new blend model.
- Absolute rotation from CF mean PMs: the spatial bias (~0.15 mas/yr) is comparable to the signal (0.2-0.3).
- 300-600" bridge ring: only 81 CF stars there have error < 0.25 mas/yr, and there is no HST overlap to calibrate
  k. Codex's premise correction also holds: the AGIS solutions of superseded stars are already in the ASA pull.
  Only 20,551 of the 116,932 superseded stars have 6p solutions there, and those are poor.

## Traps to carry (from both)
- CF rows have NULL ruwe, excess noise and unreliable_astrometry, so the usual cuts do not exist.
- One CF solution can be copied to several nominal ids (~15k catalogue-wide); there are ~88k SEAPipe/CF duplicate
  pairs; ~3k CF-nominal matches are wrong.
- No colour for new CF sources (the pseudocolour must not be used as a colour), so there is no CMD membership.
- Codex: the existing HST loader assumes zero HST component correlation; mixture tests use zero measurement
  correlation. Add a correlated-error test if CF kinematics ever proceed.
