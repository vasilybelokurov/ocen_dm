# Plan (draft for adversarial review): cleaner omega Cen membership and an outer extension with Gaia DR4

Status: v3 after adversarial rounds 1-2 (docs/reviews/adversary_dr4_outer_round{1,2}_20261203.md). NOT approved.
v3 amends v2 (v2 text below stays valid where not amended); v1 kept for the record.

User decisions (2026-12-03): D1 start with the hard CMD window; D2 rings beyond 0.95 deg ALLOWED into the likelihood
(with the out-of-equilibrium flag carried); D3 approved (built: vasily.ocen_dr4_far, 2,500,041 rows); D4 keep every
product, compare and discuss; D5 DR3 far field approved (built: vasily.ocen_dr3_far, 1,386,945 rows). Any decision
that arises from the checks is discussed with the user before it is taken.

## v3 amendments (round 2)

Field
- F1 server annulus extended to 2.0-4.5 deg (one table, one download; size estimated and EXPLAINed first). 3.0-4.5 deg
  = template; 2.0-3.0 deg = test set only (tails densest there).
- Tail mask: axis measured at 3-4.5 deg from the stream track / no-DM N-body (not the near-cluster 148 deg axis),
  bipolar, half-width >= 45 deg; identical on rings and template.
- F1 cleanliness test before freeze: |dmu| radial PM profile in F1 after S1-S3, on and off the track, plus a free
  cluster-like fraction fitted in F1 and sector-by-sector counts within 0.6 mas/yr vs the template prediction.
  Pre-registered tolerance: implied contaminating stars per target ring < the number that shifts sigma by
  0.3 sigma_stat in V2 injections.
- Explicit F(mu | b): the field PM density is modelled with a latitude dependence fitted jointly on F1 and the cone's
  off-cluster PM sidebands, then evaluated at each ring's own b distribution; the template is also reweighted to the
  ring's (G, colour) distribution after S1-S3 (covers the sky-dependent ceiling G limit).
- V1 (runnable): (i) 1-2 deg cone PM sidebands and 2-3 deg F1 test set predicted by the 3-4.5 deg model;
  (ii) in-ring PM control windows at the cluster's offset from the field centroid -- the binding gate (chi^2 across
  rings, 3 sigma per ring).

Selection
- S3: dereddening with SF11 (0.86 x SFD; arXiv:1012.4804) and colour-dependent BP-RP/G coefficients (SFD map local;
  DR4 ebv is SFD, so no separate fallback). Window = ridge(G) +- N x width(G) (+ reddening spread), ridge and width
  fitted per G bin to the background-subtracted 0.45-0.67 deg CMD; N frozen; member loss measured in V2.

Estimator / validation
- f_c(r) exponent fixed from CMD-selected counts (velocity-blind), not fitted.
- V4 ladder, one change at a time: F1 template -> + b/(G,colour) reweighting -> S1 -> S2 -> S3 -> f_c(r). Delta_pred from
  V2 with the pre-registered velocity family = no-DM N-body velocities (Gaussian and winged as reported variants).
- k_PM scaling in V2 reported, not gated (bias ~0.002 under the 0.091 ceiling).
- Blinding: injections through a separate entry point with a signed marker; one pre-registered contrast window
  (|dmu| < 1 mas/yr).

Forecasts with S1 applied (referee B, measured excess within 1 mas/yr; field in window):
  2400-3000" 400+-20 (~14); 3000-3700" 161+-14 (~20); 3700-4500" 76+-11 (~29); 4500-5500" 29+-11 (~44).
  Expected: 2400-3000" and 3000-3700" robust; 3700-4500" marginal (sigma_stat ~0.02); 4500-5500" pre-registered as
  expected to be dropped. Rings beyond 0.95 deg: reported only (D2 default).

P0
- DR4 P0 with F1 (and F1 reweighted to the rings' b) is the baseline diagnostic.
- EDR3 P0 needs a gaia_dr3 3-4.5 deg far field with the EDR3 template cuts (second server table, D5); without it the
  EDR3 result is labelled indicative only.

Decisions for the user (replaces the v2 list): D1 hard CMD window (recommended); D2 rings beyond 0.95 deg reported
only (recommended); D3 server-side DR4 2.0-4.5 deg annulus (estimate ~2-2.5 M rows after cuts, ~400-500 MB; sized
before running); D4 what to do with existing products if P0 shifts > 1 sigma_stat; D5 gaia_dr3 3-4.5 deg far field for
the EDR3 P0.

## v2 (after round 1)


### What round 1 established (numbers verified by the lead author where marked)
- **The field-template annuli contain cluster/tail stars.** Q_DR4, G < 20.5, density within 1 mas/yr of the
  star-by-star systemic PM: 248+-11, 162+-8, 156+-9, 138+-8 per deg^2 at 1.0-1.3, 1.3-1.6, 1.6-1.8, 1.8-2.0 deg,
  while a control window offset by 2.5 mas/yr is flat at 63-80 (verified). Concentrated along the tail axes (PA
  90-135, 270-315 deg) but ~2x elsewhere. This affects the production EDR3 template (1.0-1.6 deg) and the approved
  DR4 PM-only profile, not only this plan.
- The 0.4 x sigma(R) error ceiling clamps to 0.091 mas/yr beyond 2400" (VB21 profile ends there): G <~ 19.2.
- Faint PM errors look underestimated (inferred sigma rises with G; k ~1.1 at G 20-20.5, ~1.0 at 19.5-20).
- The inner CMD is not the outskirt CMD (0.05-0.08 mag colour shift; blended BP/RP inside 0.25 deg; ebv 0.085-0.184
  between sectors at 1.6-2.0 deg). DR4 [M/H] unusable for members. Parallax useful only at G < 19.
- Jacobi radius: JOURNAL 2026-09-19 (AGAMA, McMillan17): 90 pc at pericentre = 0.95 deg, 185 pc at the present
  position = 1.95 deg (verified, l.2568-2569). v1's 66-164 pc came from a different mass/orbit set-up and is dropped.
- The Gaussian fit's answer depends on contrast when the velocity distribution has wings (referee A sims:
  0.208 vs 0.221 for core 0.20 + 10% at 0.50), so "same answer from both estimators" is not the right test.

### v2 plan

P0 (new, first, diagnostic for existing products). Build a clean far field (F1) and rerun the approved PM-only DR4
   estimator in rings 6-9 with it; also the EDR3 production estimator in rings 6-9 into an isolated directory.
   Report the shift per ring in sigma_stat. Nothing stored is overwritten. If shifts exceed 1 sigma_stat, the user
   decides what happens to the existing products before anything else.

F1 Far field (replaces the 1.6-2.0 deg template as default). Server-side table from all_source_astrometry, annulus
   3.0-4.5 deg (beyond r_J present = 1.95 deg by > 1 deg), Q_DR4 + G < 20.5 + 6p applied on the server, needed columns
   only (estimate ~1.4 M rows, ~280 MB; EXPLAIN and size before running; one download). Bipolar sector mask along the
   tail track (PA and width from the oCen_stream track, fixed before use), applied identically wherever a template is
   built. Full-azimuth averaging cancels linear Galactic gradients; the second-order term is tested by F-T2.
   Variant: CMD sidebands at the ring's own radius (field stars off the cluster sequence), reported only.

S  Selection (velocity-blind, frozen in E0; D1 recommendation = hard window, likelihood-CMD dropped to a later variant):
   S1 error ceiling: absolute 0.091 mas/yr in every ring beyond 2400" (= current clamp; G <~ 19.2); variant 0.13.
   S2 parallax: one-sided foreground cut, plx - bias > plx_c + 3 k sigma_plx removed (effective only at G < 19).
   S3 CMD: wide window around the cluster sequence defined WITHOUT PM: background-subtracted CMD (0.45-0.67 deg minus
      the area-scaled F1 CMD), per-star dereddening from a dust map (SFD/SF11 if available locally; else the
      sector-median DR4 ebv), width set to contain >= 99% of the background-subtracted sequence at every G.
   The same S1-S3 apply to the ring and the template.

E  Estimator: PM mixture as now (dispersion_2d untouched; new function) plus f_c(r) = f0 (r/r_med)^alpha within a ring.
   Estimand: sigma of the Gaussian core; the bias relative to the velocity second moment is measured by injections
   with realistic wings and reported, not corrected.

V  Validation (gates use 3-sigma criteria on the gate statistic plus a chi^2 across rings):
   V1 Field fidelity out of radius: build F from 3.75-4.5 deg, predict 3.0-3.75 deg and 2.0-3.0 deg (from the 2 deg
      cone where available); in every ring, PM control windows at the same offset from the field centroid as the
      cluster (selection/periphery_density.py): predicted vs observed counts, chi^2.
   V2 Injections (full pipeline, >= 500 realisations per candidate ring): cluster stars use real photometry and
      parallaxes of members from rings not used to build S3; velocities from (a) Gaussian, (b) Gaussian + 10% wing,
      (c) the no-DM N-body velocity distribution, (d) a binary population; per-star PM errors scaled by k in
      {1.0, 1.1, 1.15} while the fit uses raw errors; template resampled. Gates: bias, pull s.d., 68% coverage.
   V3 Bright/faint G split in every ring (pass/fail: 3-sigma per ring, chi^2 across rings); k_PM(G) measured from
      inner-member PM and parallax pulls and reported.
   V4 Nested comparison rings 1-9 against the PM-only profile with F1: |Delta - Delta_pred| (Delta_pred from V2 run
      through both pipelines), template resampled in the bootstrap.
   V5 PPC per ring (R, T residual histograms; parallax and CMD residuals of the selected sample).
   V6 VB21 and RV checks as v1 T8. V7 T9 (no-DM N-body) downgraded to a qualitative null.

Rings: candidates 2400-3000, 3000-3700, 3700-4500, 4500-5500" (round-1 excess with CMD+parallax: ~1000, ~430, ~160,
   ~50 stars). A ring is admitted only if V2 passes and the injection sigma_stat <= 0.03 mas/yr; otherwise merged or
   dropped. Rings beyond 0.95 deg (r_J at pericentre; ~45 Myr after pericentre, crossing time at 100 pc ~16 Myr)
   carry an out-of-equilibrium flag.

Blinding (fixes the leaks): freeze.json records S1-S3, F1 (incl. mask), ring edges, admitted rings, the template-choice
   rule (F1 unless V1 fails, then the pre-registered fallback CMD-sideband template) and the wiring rule (D2) before
   any real sigma beyond 2400" is computed; the guard sits inside the fitting function for any edge > 2400". The PM-window
   counts used for contrast forecasts are counts only; no dispersion is computed before the freeze.

Dropped from v1: [M/H] as a diagnostic beyond G 18.5; the CMD likelihood dimension as baseline; the 1.6-2.0 deg
   template; Jacobi 66-164 pc; T1 field-fraction gate.

Decisions for the user: D1 hard CMD window (recommended) vs likelihood term; D2 rings beyond 0.95 deg reported only
   (recommended) or wired; D3 server-side F1 annulus (~280 MB download); D4 what to do with existing products if P0
   finds shifts > 1 sigma_stat.

## v1 (for the record)
Parent plan: docs/PLAN_2026-12-03_dr4_members.md (v2, approved). This plan extends its step 4 (estimator) and step 6
(field) and adds rings beyond 2400". Every EDR3 product and the approved DR4 PM-only profile stay intact.

## 1. Goal

1. **Cleaner separation.** Use DR4 information that does not depend on velocity (parallax, colour-magnitude position;
   metallicity and RVs as diagnostics) to raise the cluster-to-field contrast in each ring, so that the PM dispersion
   in rings 6-9 is less dependent on the field model.
2. **Further out.** Measure sigma_R, sigma_T (and mean motions) in rings beyond 2400" (0.67 deg) for as far as an
   injection test says the measurement is unbiased, up to (not beyond) the Jacobi radius.

Out of scope: tidal tails and extratidal stars beyond the Jacobi radius (oCen_stream repository); dynamical refits
(wiring into likelihood.py only after inspection and approval); any error inflation or floor (report only).

## 2. What the data look like now (measured 2026-12-03, data/raw/gaia_dr4/ocen_dr4_agis.fits)

Q_DR4 = AGIS (astro_pipeline 3), 6p, quality_flag 0, unreliable_astrometry false, ruwe < 1.075,
ipd_frac_multi_peak <= 2 (frozen in step 3 of the parent plan).

Surface density of Q_DR4 stars with G < 20.5:

| r (deg) | N | per deg^2 |
|---|---|---|
| 0.40-0.50 | 17,967 | 63,545 |
| 0.50-0.67 | 27,756 | 44,419 |
| 0.67-0.75 | 14,545 | 40,755 |
| 0.75-1.00 | 53,650 | 39,034 |
| 1.00-1.30 | 83,364 | 38,457 |
| 1.30-1.60 | 106,403 | 38,930 |
| 1.60-2.00 | 177,142 | 39,157 |

The field is ~38.5-39.2 k/deg^2 and nearly flat; the cluster adds ~5 k/deg^2 (12 %) at 0.5-0.67 deg, ~1.7 k/deg^2
(4 %) at 0.67-0.75 deg and is not visible in raw counts beyond 0.75 deg at this precision (the 1.0-1.3 vs 1.6-2.0
difference is -0.7 k/deg^2, i.e. field gradient or noise of the same order).

PM-only DR4 mixture (variant D of the parent plan), outer rings:

| ring (") | N stars | f_field | fitted cluster stars |
|---|---|---|---|
| 1182-1497 | 10,903 | 0.41 | 6,444 |
| 1497-1900 | 9,406 | 0.70 | 2,802 |
| 1900-2400 | 10,881 | 0.90 | 1,059 |

Per-star precision in 0.4-1.0 deg (Q_DR4), medians:

| G | N | plx err (mas) | PM err (mas/yr) | BP-RP present | [M/H] present | RV present |
|---|---|---|---|---|---|---|
| 15-16 | 3,310 | 0.024 | 0.013 | 1.00 | 1.00 | 0.80 |
| 16-17 | 6,828 | 0.039 | 0.021 | 1.00 | 1.00 | 0.12 |
| 17-18 | 13,718 | 0.067 | 0.036 | 1.00 | 1.00 | 0 |
| 18-19 | 24,893 | 0.121 | 0.065 | 1.00 | 1.00 | 0 |
| 19-20 | 38,034 | 0.234 | 0.126 | 0.99 | 0.99 | 0 |
| 20-21 | 37,032 | 0.483 | 0.255 | 0.99 | 0 | 0 |

Cluster parallax ~0.19 mas (EDR3 secure members: 0.1908, error scale k = 1.141, JOURNAL 2026-11-19). Parallax
therefore rejects foreground disk stars (plx >~ 0.5 mas) at 3 sigma only for G <~ 19; at G 19-20 it is weak.
Colour is available for essentially every star; the cluster sequence (metal-poor RGB/SGB/MS, E(B-V) ~ 0.12) is
expected to be the stronger discriminant at G 18-20.5. To be measured, not assumed (T1).

Scale: D = 5.43 kpc -> 1 deg = 94.8 pc. Jacobi radius from the orbit (JOURNAL, stream scoping): 66 pc at pericentre,
164 pc at apocentre = 0.70-1.73 deg. The current field-template annulus (0.75-1.6 deg) lies inside that range.

VB21 (arXiv:2102.09568; Zenodo 10.5281/zenodo.4891252) membership is astrometric only (their readme: no photometric
or chemical information), with a catalogue limit r < 0.67 deg; their dispersion is a global isotropic spline.

## 3. Design rules (fixed before any outer-ring kinematics are looked at)

R1. **Velocity-blind selection.** Anything used to select or weight stars (quality, parallax, colour-magnitude,
    error ceiling, magnitude range) must not use PM. The PM enters only through the mixture likelihood.
R2. **Blinding of the new rings.** Ring edges beyond 2400", the outer limit, the CMD model, the parallax model and the
    field template are frozen (git commit + hash recorded in results/dr4/ext/freeze.json) using (a) non-kinematic
    figures of merit and (b) injections, before the real sigma in any ring beyond 2400" is computed. The code refuses
    to fit real outer rings unless freeze.json exists and its hash matches the configuration.
R3. **Nested comparisons.** In rings 1-9 the new estimator must agree with the approved PM-only DR4 profile within
    the bootstrap scatter of the difference (same stars, nested selections) before it is used anywhere.
R4. **Fail loudly** (as outer_gaia_dr4.py): template not matched, dispersion at bound, default multistart, unbracketed
    interval -> RingFitError.
R5. **No new systematics.** Raw DR4 errors; error-scale measurements are reported, not applied, unless approved.

## 4. Method

### 4.1 Per-star likelihood (extension of dispersion_2d)

For star i in a ring, with data d_i = (mu_R, mu_T, varpi, c_i) where c_i = (G, BP-RP):

  L_i = f_c * N2(mu | m_c, S_c + C_i^PM + depth) * P_c(varpi | mu-block) * P_c(c_i)
      + (1 - f_c) * F(mu_abs, varpi, c_i | selection of ring)

- Cluster PM: unchanged (sigma_R, sigma_T, mean_R, mean_T free; perspective removed star by star; depth term).
- Cluster parallax: N(varpi_c, k^2 sigma_varpi^2) with varpi_c and k fixed from secure inner members (rings 3-6,
  r < 900"), tentative_parallax_bias subtracted; the PM-parallax covariance terms of the 3x3 matrix are used
  (conditional parallax given PM), not dropped.
- Cluster CMD: an empirical density P_c(G, BP-RP) built from secure members in rings 4-7 (where crowding is mild and
  f_field < 0.2), KDE with bandwidth set by photometric errors; completeness differences with radius are absorbed by
  restricting to the ring's G range (as for the template). Must contain every population (metal-poor, intermediate,
  anomalous RGB-a, blue MS where resolved) -- checked in T5.
- Field: an empirical density in the joint space (mu_abs, varpi, G, BP-RP). Because the field PM depends on distance
  (disk dwarfs vs halo giants), F is NOT a product of marginals: implementation is the existing PM template evaluated
  inside cells of (G, BP-RP) and parallax-pull (varpi/sigma_varpi) bins, or a KDE in the joint space; choice frozen by T2.
- Alternative kept as a variant: CMD used as a hard cut (velocity-blind window around the cluster sequence) with the
  PM(+parallax) mixture unchanged. Simpler selection function; loses stars near the window edge.

### 4.2 Field template beyond 0.75 deg

- Baseline: 1.6-2.0 deg annulus of the existing 2 deg cone (177,142 Q_DR4 stars with G < 20.5), with the same quality
  cuts and error/G matching per ring. Masked: sectors along the tidal-tail direction (position angle from the
  oCen_stream track; +-30 deg width), to be fixed before use.
- Cluster stars in the template: fitted, not assumed zero. Fit the mixture in the template annulus itself (free f_c
  with the cluster PM/parallax/CMD model fixed) and report the cluster fraction; subtract or propagate (decision in T6).
- If T6 finds a gradient (1.3-1.6 vs 1.6-2.0 deg differ beyond Poisson) or the template contains a non-negligible
  cluster fraction: build a 2-3 deg annulus server-side (vasily.ocen_dr4_asa_ann23, q3c cone 3 deg minus 2 deg; row
  estimate ~2.3x the 1.6-2 deg count, ~400k rows after the 6p/PM filter; EXPLAIN and size first) and interpolate the
  field linearly in r across the two annuli.
- The PM-only template for rings 1-9 stays the 0.75-1.6 deg template of the approved profile (R3 comparison).

### 4.3 New rings

Candidate edges beyond 2400": 2400-3000, 3000-3700, 3700-4500, 4500-5500, 5500-6600" (0.67-1.83 deg), logarithmic
like the existing rings. Rings are merged or dropped by the injection test (T3) before the real data are fitted.
The last admissible ring must lie inside 0.70 deg x (r_J/66 pc) for the adopted Jacobi radius; given the 66-164 pc
range, rings beyond 2500" (0.70 deg) carry a flag "possibly beyond r_J at pericentre" and are reported, not wired,
until discussed.

### 4.4 Interpretation caveat (not a fit change)

Beyond ~r_J/2 a tidally limited cluster contains potential escapers (energetically unbound stars still inside r_J)
that raise the projected dispersion (e.g. Kuepper et al. 2010, MNRAS 401, 105, https://arxiv.org/abs/0909.2619;
Claydon et al. 2017, MNRAS 466, 3937, https://arxiv.org/abs/1612.03923 -- UNVERIFIED for exact numbers; check before
quoting). A flat outer profile is therefore not by itself evidence for dark matter. Test T9 measures what a no-DM
N-body cluster gives through the same pipeline.

## 5. Tests and acceptance criteria

T1 Contrast (non-kinematic, allowed before freeze). Per ring 1-9 and candidate new rings: expected cluster purity in
   the PM window |mu - mu_sys| < 1 mas/yr, from counts in the template vs the ring, for PM-only, +parallax, +CMD.
   Proceed with the extension only if the joint selection lowers the field fraction in 1900-2400" from 0.90 to < 0.6
   and gives > 300 expected cluster stars in 2400-3000".
T2 Field-model fidelity (no cluster). Split the 1.6-2.0 deg annulus into two halves (alternate sectors). Build F from
   one half, evaluate on the other: PIT histograms in each dimension and chi^2 of 2D marginals; then run the full
   estimator on the held-out half as if it were a ring: fitted f_c must be consistent with 0 and must not return a
   "cluster" with sigma < 1 mas/yr at > 2 sigma in more than 5 % of 100 sector splits (false-detection rate).
T3 Injections (full pipeline). Cluster stars drawn from the inner-ring CMD/parallax model with a known sigma_R,
   sigma_T (0.15-0.30 mas/yr), rotation and per-star errors, injected at the expected count into REAL field stars from a
   held-out annulus not used for the template. 200 realisations per ring. Gates: |bias| < 0.3 sigma_stat, pull s.d.
   0.9-1.1, 68 % coverage within +-3.3 points. A ring failing any gate is merged with its neighbour or dropped.
   Run cost to be stated (estimate: ~1 h on 8 cores) and approved before launch.
T4 Nested consistency rings 1-9: new estimator vs approved PM-only DR4 profile; paired bootstrap of the difference
   (200 resamples); accept |Delta sigma| < 1 sigma_boot in every ring, else stop and diagnose.
T5 Populations. Split secure members by CMD population (MS/SGB at G 18-20 where resolvable; RGB by colour at G < 17)
   and check (a) the CMD model includes all of them at > 95 % of their counts, (b) sigma per population in rings 3-7;
   a CMD selection that changes the population mix with radius must not change sigma beyond its error.
T6 Template variants: 1.3-1.6 vs 1.6-2.0 deg; quadrants; tail sectors in/out; cluster fraction in the template
   (fitted); Galactic latitude gradient (template split into near/far halves in b). Report sigma shifts in units of
   sigma_stat in every ring.
T7 PPC per ring and dimension: residual PM histograms (R, T), parallax-pull histogram, CMD residual map; chi^2/dof
   and visual inspection (plots under plots/dr4_ext_*).
T8 VB21 cross-check (r < 0.67 deg): our per-ring membership vs VB21 prob for common stars (confusion matrix at 0.5);
   Kuzma+2026 RV members recovered; members with Gaia RVs (G < 16) beyond 0.67 deg checked against v_sys.
T9 No-DM N-body through the pipeline: project an existing no-DM N-body snapshot (nbody tidal-tails runs) to Gaia
   observables at D, apply the DR4 error model and Q_DR4 selection, embed in the real held-out field, run the full
   estimator. Report sigma(r) beyond 2400" versus the snapshot truth and versus a bound-only (E < 0) subset.
T10 Parallax model: varpi_c and k(G) from secure members; residual zero-point vs G and colour; pull distribution in
   rings 6-9 (members only) must have s.d. within 10 % of k.

## 6. Steps and outputs

E0 Freeze infrastructure: results/dr4/ext/freeze.json, config file bin/dr4/ext/config.yaml, hash check in code.
E1 Measurements without kinematics: T1, T10, CMD model, template variants' density maps; plots.
E2 Field model: T2, T6 (densities only), decision on template annulus (server-side 2-3 deg only if needed).
E3 Estimator: extend outer_gaia_dr4 with the joint mixture (new function; dispersion_2d untouched); unit tests
   (reduces to PM-only when parallax/CMD densities are flat; reproduces the D profile exactly in that limit).
E4 Rings 1-9: T4, T5, T7. Stop if T4 fails.
E5 Injections T3 for candidate outer rings (approval for CPU); freeze edges and outer limit; commit freeze.json.
E6 Real outer rings: fit, T7, T6 sigma shifts, T8; plots; journal.
E7 T9 N-body through the pipeline (approval for CPU).
E8 Report: profile 300" -> outer limit, comparison with EDR3/VB21, member catalogue ocen_dr4_members_ext (output only).

Outputs: data/processed/dr4/ext/*, results/dr4/ext/*, plots/dr4_ext_*.png. Nothing under EDR3 names.

## 7. Decisions needed from the user (after review)

D1 CMD as a likelihood dimension (4.1) or as a hard window (variant).
D2 Whether rings beyond 0.70 deg (r_J at pericentre) may ever enter the likelihood.
D3 Server-side 2-3 deg annulus if T6 requires it.

## 8. Known risks (for the reviewers to attack)

- Field PM-colour-parallax correlations: a product-of-marginals field is wrong; the joint template has sparse cells
  at faint G.
- CMD model from inner rings: crowding (blended BP/RP photometry) and radial population gradients (He-rich/metal-rich
  populations are more centrally concentrated in omega Cen) can make the inner CMD unrepresentative of the outskirts.
- Template annulus contains cluster stars (bound outskirts or escapers) and tail stars.
- Parallax zero point varies with G/colour/position; tentative_parallax_bias is "tentative".
- Small cluster counts beyond 2400" make sigma sensitive to the field wings (non-Gaussian tails, binaries).
- Potential escapers bias sigma upward near r_J regardless of measurement quality.
