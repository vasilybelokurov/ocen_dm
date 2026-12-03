# Plan (draft for review): omega Cen members and kinematics from Gaia DR4 (2026-12-03)

Status: v2 after Codex + Fable review (docs/reviews/{codex,fable}_dr4_members_plan_20261203.md). NOT approved, nothing run.
v1 (below the v2 section) kept for the record.

## v2 (after review) -- supersedes the v1 'Plan' section below

Verified review findings that changed the plan:
- Production does not select by VB21 membership: stars pass quality + error cuts, membership is fitted inside each
  ring (outer_gaia.py:86, outer_profile.py:540). A separate global membership step would change the estimator.
- Silent failures: template falls back to unmatched if < 3000 matched stars, unflagged (field_template.py:162);
  dispersion_2d keeps its start value if all multistarts are rejected and reports a non-crossing interval as a value
  (outer_profile.py:579, :634). Means and f_field average raw and eta fits (outer_gaia.py:109).
- Builders overwrite canonical files with new timestamps: 'rebuild and assert identity' would destroy what it protects.
- DPACP-215 'x1.3' (M4) scales the COMBINED HST+Gaia error; HST errors (0.12 mas/yr) ~ residual MAD (0.13), so it is
  not a Gaia PM error factor (text l.593-607).
- likelihood.py: _FORBIDDEN_TOGETHER (l.374) and the default rotation curve (VB21 EDR3, l.339) need DR4 entries.
- Fable (stored products): ring-8-matched template has 36 stars within 0.3 mas/yr of mu_sys vs ~15 expected (cluster
  stars in the template; absorbs ~2 of 148 members); template Poisson noise ~0.25 sigma_stat, not in the errors.

Steps:
0. Protection: hash the stored EDR3 products; DR4 code in new modules writing only *_dr4 paths; any EDR3 rebuild goes
   to an isolated directory and is compared column-wise (tolerance 2e-3 mas/yr) -- originals untouched. In the DR4
   path, fail loudly on template fallback, optimiser failure and unbracketed intervals; store means/f per error model.
1. Pull (server-side): one 2.0 deg q3c cone on gaia_dr4.gaia_source -> vasily.ocen_dr4_cone, with source_id, origins
   (astrometry/photometry), all quality columns, covariance incl. PM-parallax correlations, tentative_parallax_bias;
   dr3_neighbourhood for r < 0.67 deg; crowded-field coverage for the SIF-CF footprint.
2. Bridge (attribution): the same EDR3 ring stars matched to DR4, same code, astrometry swapped only. Then change one
   thing at a time: cuts -> new stars -> template -> inner edge.
3. Quality: AGIS 5/6p with PMs, unreliable_astrometry = false; RUWE/ipd/excess thresholds from a pre-set grid judged on
   non-kinematic figures of merit in rings 2-5; frozen before ring 8 is compared with any model. Retention maps vs
   radius, PA, G, colour, density, neighbour separation; SEAPipe primaries and SIF-CF as separate diagnostics.
4. Estimator: per-ring mixture unchanged as baseline (membership inside the fit; the published DR4 member catalogue is
   an output, never a gate). Frozen pilot; scan the 0.4 error ceiling. PM+parallax with full 3x3 covariance as a
   variant only after PM-only reproduces.
5. Error calibration (report only; nothing applied without approval): epoch-propagated same-star HST-DR4 residuals and
   parallax pulls of PM-selected members; internal error-quartile splits as diagnostics only.
6. Field: same 1-1.6 deg template for the bridge; quadrants, tail-excluded sectors, 1.5-2 deg control; quantify cluster
   stars in the template; template bootstrap (reported, not added to errors).
7. Full-pipeline injections (template, systemic PM, selection, fit, nodes) in every ring with realistic field, PM
   correlations, rotation gradients, wings. Gates: |bias| < 0.3 sigma_stat, pull s.d. 0.9-1.1, 68% coverage with its
   binomial error (+-3.3 pts at 200 realisations). No monotonic-profile test.
8. Counts separately: all origins + de-duplication, own DR4 completeness (no EDR3 transfer).
9. Wiring after inspection only: DR4 datasets in likelihood.py, forbidden pairs, explicit rotation source. No refits.
Optional: PM dispersion of RV-confirmed members in rings 6-8 (no field model; may be too few stars); DR4 RV LOS profile.

## Goal
Re-detect omega Cen members in Gaia DR4 (released 2026-12-02; WSDB schema `gaia_dr4`) and remake the Gaia
kinematic measurements. All earlier data products and code paths stay intact and reproducible.

## Current EDR3 pipeline (what is being replaced, not deleted)
- Stars: Vasiliev & Baumgardt 2021 (VB21) EDR3 catalogue, `vasiliev2021_ocen_members` (228,055 stars, G < 21,
  r < 0.67 deg; per-star PM covariance; astrometric membership_prob; quality_flag bits; source_density).
  Loader `src/ocen_dm/data/vasiliev2021.py`; projection to (R,T) with exact perspective in
  `src/ocen_dm/kinematics/outer_profile.py::load_members`.
- Field: `ocen_field_template_dr3` from `gaia_dr3.gaia_source`, annulus 0.75-1.6 deg, used beyond 1 deg, 2D
  empirical density in absolute PM, selection-matched (G range, error ceiling) per ring
  (`src/ocen_dm/selection/field_template.py`).
- Product: `ocen_pm_dispersion_edr3_ours` (`src/ocen_dm/kinematics/outer_gaia.py`): 9 rings 300-2400", VB21
  quality bit 2, per-star err < 0.4 x pilot sigma, per-ring 2D mixture (cluster Gaussian in R/T + fixed-shape field),
  raw errors default (VB21 eta inflation stored as variant), depth + perspective corrections, membership-weighted
  radial nodes. Consumed by `kinematics/likelihood.py` (gaia_edr3_ours{,_radial,_tangential}), rotation field
  (`bin/fit_rotation_field.py`, mean_pmt per ring), counts/shape (`bin/build_count_profiles.py`,
  `bin/fit_shape_counts.py`: Gaia G < 17).
- Validation history: docs/PLAN_2026-11-19_gaia_tests.md; JOURNAL 2026-11-19 (ring 8 injections, parallax 3D
  mixture experiment `bin/gaia_plx_experiment.py`, parallax error scale k = 1.141 from secure members).

## DR4 facts that shape the plan (papers in the local DR4 pack)
- gaia_source is a curated best-of table: astrometry from AGIS (6p/2p), SEAPipe (81 M), SIF-CF crowded fields
  (10 M; omega Cen is one of 9 fields, 857,693 CF sources), NSS. Field `astrometry_origin`; `unreliable_astrometry`
  is the recommended flag. DPACP-215: SIF-CF parallaxes/PMs "often best avoided" (1-2 mas field-dependent biases);
  DPACP-204: CF astrometry >= 6x worse, G only, residual biases ~0.2 mas / 0.15 mas/yr.
- Errors: DPACP-215 finds PM errors underestimated by ~1.3 (M4 vs HST), up to x4 for poor fits (scale with RUWE,
  excess noise); DPACP-297 quotes 1.03-1.3.
- Parallax: subtract `tentative_parallax_bias` (AGIS only; mean ~-55 uas; not valid for SIF-CF).
- ref_epoch 2017.5; DR3/DR4 source_ids independent -> `gaia_dr4.dr3_neighbourhood` (probable_match).
- Missing values are NULL; BP/RP excess C* not tabulated (archive UDF only); no DR4 spurious-solution classifier,
  RUWE thresholds uncalibrated (DPACP-212).
- DR4 depth gain near omega Cen: 921,767 sources in 1 deg^2 (DR3 401,659); PM precision x2.6 better than DR3.
- WSDB: gaia_source 2e9 rows, indexes source_id / q3c only. gaia_source_with_rv (84 M) for RVs.

## Plan
Rule: new names everywhere (`*_dr4`); DR4 code in new modules or behind `release=` defaulting to EDR3; a regression
test rebuilds `ocen_pm_dispersion_edr3_ours` and `ocen_field_template_dr3` and asserts identity with stored files.

1. Data pull (server-side first). One EXPLAINed 1.6 deg q3c cone on gaia_dr4.gaia_source -> `vasily.ocen_dr4_cone`
   (count first; expect ~1-2 M rows). Columns: astrometry + full covariance, tentative_parallax_bias,
   astrometry_origin, unreliable_astrometry, ruwe, ipd_frac_multi_peak, astrometric_excess_noise, G/BP/RP, excess
   factor, nu_eff. Download needed columns once (~200-400 MB). The 0.75-1.6 deg annulus -> `ocen_field_template_dr4`.
   DR3 cross-match via dr3_neighbourhood for r < 0.67 deg only.
2. Quality selection (open decision): AGIS-only astrometry for kinematics; drop SIF-CF and SEAPipe; unreliable_astrometry
   = false; cuts on RUWE, ipd_frac_multi_peak, excess factor, mirroring the idea of VB21 quality bit 2. Same cuts on
   the field template (selection function).
3. Membership (new): PM + parallax mixture. Cluster: Gaussian with radially varying dispersion and member fraction,
   parallax at the cluster distance after subtracting tentative_parallax_bias. Field: the empirical DR4 template,
   normalisation free. Full per-star covariance, raw errors. Output `ocen_dr4_members` with membership_prob.
   Checks: star-by-star vs VB21 (via dr3_neighbourhood), Kuzma+2026 RV members recovered, member counts vs MGE
   (overlay plot), HST-Gaia overlap 300-360", mock injection/recovery.
4. Kinematics with the same estimator: `ocen_pm_dispersion_dr4_ours` (R, T per ring; test moving the inner edge below
   300"), mean_pmt per ring (rotation), systemic PM, Gaia G < 17 count profile. Ring-by-ring DR4 vs EDR3 comparison
   plot; T1 end-to-end injection and parallax mixture from the 2026-11-19 plan. Measure the PM error scale k(G) from
   members (as for parallax, k = 1.14); report, do not apply without approval.
5. Optional: DR4 RV line-of-sight dispersion profile from gaia_source_with_rv (G_RVS < ~16).

No dynamical refits until the DR4 profiles are inspected. Commit per finished step; journal entries; data/model/residual
plots for every fit.

## Open questions for reviewers
Q1. Is AGIS-only the right astrometry choice, or does excluding SIF-CF/SEAPipe bias the sample radially (crowding)?
Q2. Should membership be a separate global step, or kept inside the per-ring mixture as now (VB21 probabilities were
    only used for selection)? Risk of circularity between membership and dispersion?
Q3. How to set the quality cuts without a DR4 spurious-solution classifier and with uncalibrated RUWE?
Q4. Error model: how to calibrate k(G) for DR4 PMs from internal data without circularity?
Q5. Field template: same annulus? Does DR4's greater depth (G ~ 20.6-21) change the template's validity
    (tidal tails, LMC-independent)?
Q6. What else is missing (e.g. epoch 2017.5 effects, perspective, magnitude-dependent PM systematics, bright-star frame)?
