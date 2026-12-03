# Review of docs/PLAN_2026-12-03_dr4_members.md (Fable, 2026-12-03)

Read-only review. Nothing in the repo was changed, no WSDB query was run, no fit was launched.
Two short local reads of stored products were run (numbers in section 0). Labels: **[V]** verified in code,
stored products or the DR4 paper texts; **[E]** estimate derived from verified numbers; **[A]** assumed, not checked.

## Executive summary

- The plan is workable. Its largest risk is not the field template but analyst freedom on ring 8: new cuts, new
  membership, new inner edge and new template all change at once, on the one point that drives the halo gain.
  A like-for-like bridge (same stars, same code, only the catalogue swapped) and frozen choices are missing.
- In ring 8 the field under the cluster peak is small: ~5 field stars against ~148 members within 0.6 mas/yr of
  the systemic PM [E from V counts]. A 20% error in the template density at 0.6-1.0 mas/yr moves sigma by ~0.5
  sigma_stat [E]. The template is a second-order problem; the plan should say so and test it once.
- The 2026-11-19 verdict "error model irrelevant for the outer rings" does not carry over. If the ceiling
  err < 0.4 sigma_pilot is kept, DR4 admits fainter stars with the same e/sigma (rms 0.26 in ring 8 [V]); k = 1.3
  still shifts sigma by ~2.4% [E], while sigma_stat should fall from 7% to ~3% [E]. The shift becomes ~0.7 sigma_stat.
- Membership as a separate global step with a smooth sigma(R) is the VB21 construction the journal already
  criticised (JOURNAL l.2301-2305). Keep the per-ring mixture as the estimator; the membership catalogue must
  not gate stars into the dispersion fit.
- AGIS-only is right for kinematics, and almost automatic (SIF-CF errors are >= 6x larger and fail the error
  ceiling). It is wrong for the G < 17 count profile, which needs all origins plus de-duplication.
- The "x1.3" PM error factor from DPACP-215 is not a Gaia k: it comes from M4 residuals against HST PMs whose own
  median error (0.12 mas/yr) is about the size of the residual MAD (0.13 mas/yr) [V]. Do not use it as a prior.
- The regression test "assert identity with stored files" will fail as written (timestamps; cluster centre
  constant moved ~0.001 arcsec since the template was built) [V].

## 0. Numbers measured for this review (stored EDR3 products, < 1 min)

Ring 8 (1895-2400 arcsec), production selection (`outer_gaia.py:84-86`):
N = 3294, f_field = 0.955, G = 13.04-17.71, max err 0.096 mas/yr, median err 0.058, rms(e/sigma_pilot) = 0.263 [V].
Rings 6, 7: rms(e/sigma_pilot) = 0.270, 0.262 [V].

Template stars matched to ring 8 (r > 3600 arcsec, err <= 0.096, G 12.5-18.2): 35,027; within 0.3 / 0.5 / 1.0
mas/yr of mu_sys = (-3.251, -6.744): 36 / 71 / 195 [V].

| template radius (arcsec) | N matched | N within 0.3 mas/yr of mu_sys | expected from the 0.6-1.5 mas/yr annulus |
|---|---|---|---|
| 3600-4320 | 9543 | 16 | 4.7 |
| 4320-5040 | 11627 | 10 | 4.8 |
| 5040-5760 | 13668 | 10 | 5.5 |

Columns: counts of ring-8-matched template stars; "expected" assumes a locally flat field density.

Consequences [E]:
- The template contains an excess of 21 +- 6 stars at the cluster PM beyond 1 deg (36 against 15), falling
  outwards: omega Cen stars in the template. This is not in the journal (grep: no test of a cluster-PM excess in
  the template beyond 1 deg; `field_template.py:138-140` only documents the excess inside 1 deg).
- Its effect on ring 8 is small: epsilon = 21/35027 = 0.06%; the field term then carries 0.955 x 3294 x 0.0006
  = 1.9 cluster-like stars against 148 members (1.3%).
- Field stars in the ring within 0.6 mas/yr of mu_sys: ~5.4; in 0.6-1.5 mas/yr: ~28 predicted, 30 observed
  (members expected there: ~6). The mixture has little to decide in the core; the leverage is at 0.6-1.0 mas/yr.
- Template Poisson noise at 0.6-1.0 mas/yr: ~107 stars, 10% -> ~0.25 sigma_stat on sigma. Not in the error bar.

## 1. Answers to Q1-Q6

**Q1. AGIS-only?** Yes for kinematics, with three conditions.
1. Report, per ring and per G bin, the fraction of sources lost because gaia_source astrometry is not AGIS
   (SIF-CF, SEAPipe, NSS). The omega Cen SIF-CF area is 1.83 deg^2 [V, DPACP-204 Table 1], radius ~0.76 deg if
   circular [A]: all nine rings are inside it, the template (r > 1 deg) is outside it. The pipeline mix therefore
   differs between sample and template by construction.
2. If the loss exceeds ~2% in rings 5-8, take the AGIS solution from `all_source_astrometry` for the nominal
   sources whose gaia_source astrometry was superseded (source_id is kept; `winning_source_id_astro` marks them)
   [V, DPACP-204 l.236-243]. Whether WSDB holds that table: [A], not checked.
3. NULL policy stated in the SQL. `unreliable_astrometry = false` drops NULLs; "the flag being false or absent
   does not indicate the contrary" and removing large values is not the same as keeping small ones when the
   column is not provided for a pipeline [V, DPACP-215 l.390-416].
Radial bias: the lost stars are blends and close pairs, a density-dependent but PM-independent selection. It
changes the tracer mix (magnitude, mass) with radius; it does not bias sigma directly.

**Q2. Separate global membership step?** Produce the catalogue, but do not use it in the dispersion estimator.
- A P cut followed by a Gaussian fit truncates the wings with the assumed sigma; at 95% field the result is the
  assumed model. The current estimator has no cut (`outer_profile.py:485-651`); keep that.
- A global cluster model with "radially varying dispersion" is a smooth profile across rings. That is what makes
  the VB21 errors 0.5% and non-local (JOURNAL l.2303-2305). The DR4 profile must stay ring-independent.
- Circularity that remains in the current code: mu_sys from VB21 P >= 0.9 inside 600 arcsec
  (`outer_profile.py:109-117`); the error ceiling from the VB21 published profile (`outer_gaia.py:82,86`);
  `p_member` weighting the radial nodes (`outer_gaia.py:122`). All three are weak. For DR4 replace the first by
  an iterated mixture mean and state the second explicitly.
- Use the global catalogue for: counts, cross-matches (VB21, Kuzma+2026), plots, RV follow-up.

**Q3. Quality cuts without a classifier.** Choose thresholds on quantities that do not involve the dispersion,
on rings 2-5 only, then freeze them before ring 8 is fitted.
- DR4 RUWE, excess noise and gof are rescaled [V, DPACP-297 l.447-450]: 1.15 / 1.4 do not transfer. Set the RUWE
  threshold per G bin from the off-cluster field distribution (core median + n x robust width), plot it over the
  data, and adopt it only if it visibly follows the core.
- Figures of merit: parallax pull width of PM-selected members (target: flat with threshold); HST-Gaia per-star
  PM differences at 300-380 arcsec; fraction of members beyond 4 sigma in PM.
- Stability: sigma per ring against three thresholds; require a plateau (section 4, A7).
- Apply identical cuts to the template. The EDR3 pipeline does not: template RUWE < 1.4, excess noise < 1
  (`field_template.py:66-67,87-88`) against VB21 bit 2 with RUWE < 1.15, IPD and visibility cuts (JOURNAL
  l.2282-2285) [V]. A DR4-EDR3 difference will include this change.

**Q4. k(G) without circularity.**
- First reduce the need: sigma shift = 0.5 (k^2 - 1) <e^2/sigma^2>. With rms(e/sigma) = 0.263 and k = 1.3 it is
  2.4% (0.005 mas/yr; journal l.10190 measured -0.006) [V/E]. A ceiling of 0.25 instead of 0.4 gives rms ~0.16
  and 0.9% [E]. Scan err_max_frac in {0.15, 0.20, 0.25, 0.30, 0.40}: sigma flat with the ceiling means the errors
  are adequate, and the slope measures k. This is a selection choice, not an error floor.
- Internal, non-circular: parallax pulls of PM-selected members, z = (plx - plx_c)/e, per G bin and per local
  density, fitted as a two-component mixture in parallax (not MAD on a P > 0.9 sample: field contaminants widen
  it). The cluster depth is 0.002 mas, so the width is k_plx. DPACP-215 states the PM underestimation is "similar
  to the one for parallaxes" (l.576-577) [V]; the transfer k_plx -> k_PM is [A].
- External: HST-Gaia star-by-star differences at 300-380 arcsec. Var(d) = k^2 e_G^2 + e_H^2 does not contain the
  cluster dispersion. It measures k in the most crowded usable zone: an upper bound for rings 6-8.
- Do not fit k from sigma against G: mass segregation has the same sign (JOURNAL l.2255). Splits by error at
  fixed G (0.5 mag bins) are valid but have little lever arm.
- DPACP-297 says the correction may be a factor "and/or quadratic addition of a constant" [V, l.655-661]. Fit both
  forms to the parallax pulls; report; apply neither without approval. Store raw and k-scaled columns side by
  side as the eta variant is stored now.

**Q5. Field template.** Same annulus for the bridge; then test, do not assume.
- Cluster stars in the template: measured above, 1.3% of the ring-8 signal in EDR3. Repeat at DR4 depth; the
  ratio can change at G > 18 where the main sequence enters.
- Template noise: ~0.25 sigma_stat in EDR3 ring 8 [E], shared between rings 6-8 (overlapping G and error
  selections) and absent from the errors.
- The SIF-CF footprint ends near 0.76-0.8 deg [A]: confirm with `crowded_field_coverage_map` that r > 1 deg is
  outside it, and that the AGIS-only loss fraction is the same in ring and template.
- KDE bandwidth 0.15 mas/yr (`field_template.py:129`) is fine: the field has no structure on that scale apart
  from the cluster-PM excess above.
- Selection matching is a box (max error, G range +- 0.5; `outer_gaia.py:98-100`), not a distribution match. At
  DR4 depth the G distribution of members and field inside the box differ more. Test with a template reweighted
  to the ring's G histogram.
- LMC: not relevant at (l, b) = (309, +15) [A].

**Q6. What else.** See section 3. Short answers to the examples in the plan:
- Epoch 2017.5: no effect on dispersions. It matters only for cross-matches (11 mas between DR3 and DR4
  positions at 7.5 mas/yr; the HST match offset must be re-measured, JOURNAL l.2189-2192).
- Perspective: unchanged. Position projection is flat-sky (`outer_profile.py:136-137`): 1.3% error in x at
  0.67 deg [E]; pre-existing, negligible for sigma.
- Magnitude-dependent PM systematics: an offset of 0.085 mas/yr between two equal halves of a ring is needed to
  move sigma by 0.3 sigma_stat in ring 8 [E]. DR4 systematics are 3-4 uas/yr on scales > 1 deg [V, DPACP-297].
  One cheap test (A6) is enough.
- Bright-star frame: G < 13 stars are a few per cent of the sample; same test.

## 2. What is wrong or will bias silently

1. **Everything changes at once.** Catalogue, quality cuts, membership, parallax term, template, inner edge.
   A shift of ring 8 cannot then be attributed. No bridge step in the plan.
2. **Tracer population changes.** With the 0.4 ceiling, DR4 ring 8 reaches G ~ 18.5-19 [E] against 17.7 now.
   The project measured sigma(G > 19)/sigma(G < 17) = 1.08-1.14 at 460-1500 arcsec (JOURNAL l.2246-2251). A DR4
   profile is then not the same observable as the EDR3 one, and median G already runs 13.9 -> 17.5 -> 16.5 across
   the rings [V]. Stat errors of ~1-3% make this visible.
3. **Error model.** Section 1, Q4. Also all DR4 AGIS PMs are 6p [V, DPACP-215 Table 1]; the VB21 5p/6p eta
   (`vb2021_replication.py:50-59`) has no DR4 meaning and needs `source_density`, a VB21 column. The eta columns
   and `median_eta` (`outer_gaia.py:128-135`) cannot be carried over.
4. **Membership step.** Section 1, Q2. "Parallax at the cluster distance" as a fixed value imports the distance
   and the residual zero point (5-10 uas [V]); fit plx_c from the members as the experiment did
   (`bin/gaia_plx_experiment.py:102-108`).
5. **Parallax term gains less in DR4.** Parallax errors improve by 0.72, PMs by 0.38 [V]. The EDR3 gain was
   0.0155 -> 0.0133. The field parallax density was conditional on a 2 mas/yr PM window
   (`gaia_plx_experiment.py:87-99`); a PM-parallax template is not separable, and the plan does not say how it
   will be built.
6. **Mixed pipeline for counts.** The G < 17 profile uses all stars, no membership (`bin/build_count_profiles.py`
   l.18-22). In DR4: ~88,000 SEAPipe/CF duplicate pairs and ~15,000 rows sharing one CF astrometry [V]; CF and
   SEAPipe G on a different footing (SEAPipe photometry "unreliable" [V]); AGIS 2p sources without PM. An
   AGIS-only count profile would be radially incomplete; an all-origin one needs de-duplication and a check of
   G by origin. The completeness test against the HST LP fields (JOURNAL l.8039) was for the VB21 file.
7. **Rotation.** The default removes the VB21 EDR3 rotation curve (`likelihood.py:339-341`). A DR4 dispersion
   with an EDR3 rotation term is inconsistent; the plan does not state the default for the DR4 datasets.
8. **Double counting.** New DR4 dataset keys share stars with every `gaia_edr3_*` key. `_FORBIDDEN_TOGETHER`
   (`likelihood.py:374-383`) must gain those pairs, or one fit can use both.
9. **Regression test.** `built_utc` / `fetched_utc` are written into the files; the template rebuild needs WSDB
   and no longer reproduces exactly (`gaia_plx_experiment.py:63-70`: sorted-column differences up to 2e-3 mas/yr;
   profile reproduced to 2e-3, l.154). Use tolerances plus a hash of the stored files.
10. **Template metadata** still records `parallax_over_error_max: 5` although the cut was removed
    (`field_template.py:106-109`). Cosmetic; do not copy into the DR4 builder.

## 3. Missing from the plan

- Bridge: DR4 astrometry for exactly the EDR3 ring samples (via `dr3_neighbourhood`), EDR3 template, same code.
- Frozen choices before ring 8 is compared with models: edges (`DEFAULT_EDGES`), ceiling, cuts, template region.
- Template bootstrap and injection with a field not drawn from the fitting template (P4 of 2026-11-19, pending,
  JOURNAL l.10196, l.10220).
- Ring-to-ring covariance from the shared template and mu_sys.
- RV-confirmed members as a contamination-free test (section 5, item 4). The plan uses RVs only for recovery.
- Loss table by astrometry origin, by ring and G.
- De-duplication rule and G-origin check for the count profile; DR4 completeness against HST.
- Envelope / Student-t test (P2) and no-DM N-body end-to-end (P3): still pending; they matter more with smaller
  DR4 errors.
- Decision on the tracer magnitude range (fixed G range across rings, or sigma per G bin).
- DR4 rotation default, forbidden dataset pairs, replacement for the eta variant.

## 4. Tests and acceptance criteria before adopting a DR4 profile

sigma_stat = the ring's statistical error; "sd" = error of a difference between nested samples.

| id | test | pass |
|---|---|---|
| A0 | EDR3 profile and DR3 template rebuilt | values within 2e-3 mas/yr; stored files' hashes unchanged |
| A1 | Bridge: same stars, DR4 vs EDR3 astrometry, rings 2-8 | abs(delta sigma) < 0.5 sigma_stat(EDR3) per ring, or explained |
| A2 | Injection, field drawn from a template half not used in the fit, 200 per ring | abs(bias) < 0.3 sigma_stat; pull s.d. 0.9-1.1; 68% coverage 0.63-0.73 |
| A3 | Template bootstrap (100 resamples), rings 5-8 | spread < 0.3 sigma_stat; ring-ring correlation < 0.2 |
| A4 | Cluster-PM excess in the template by radius and quadrant; refit with 1.2-1.6 deg | absorbed members < 5% of N_cl; shift < 0.3 sigma_stat |
| A5 | sigma against err_max_frac (5 values); raw vs k-scaled | no trend beyond 2 sd; raw-k shift < 0.3 sigma_stat in rings 6-8 |
| A6 | G split at fixed radius (13, 16, 18 boundaries): mean PM and sigma, rings 2-6 | mean offsets < 0.03 mas/yr; sigma ratio reported with error |
| A7 | Three RUWE-type thresholds | shifts < 2 sd; thresholds set on rings 2-5 only |
| A8 | Posterior-predictive check per ring, PM and parallax | Poisson deviance p > 0.01 |
| A9 | RV-confirmed members, rings 6-8 | sigma within 1.5 combined errors of the mixture; sum of p_member within 2 sigma of the confirmed count |
| A10 | HST overlap 300-380 arcsec | Gaia/HST = 1.00 +- 0.03 with >= 500 stars (EDR3: 0.92 +- 0.07 from 51) |
| A11 | Membership vs VB21 on quality-flag stars | P flips (> 0.9 to < 0.1) < 2%, each class inspected in a plot |
| A12 | G < 17 counts: DR4 vs EDR3, vs HST | ratio flat within 2% beyond 600 arcsec; completeness not below the EDR3 value |
| A13 | Non-AGIS loss fraction, rings vs template | < 2% in rings 5-8 and equal to the template within 1% |

Every fit with a data/model/residual plot. A failed test is reported with its sign; the product is not adjusted
to pass.

## 5. What I would do differently, and the case against each

1. **Bridge first, then one change at a time** (cuts, template, depth, parallax). Each step gets a ring table.
   Against: four rebuilds instead of one, and the intermediate products are never used. If A1 passes trivially
   the step added nothing.
2. **Keep the per-ring mixture; no global membership in the estimator.** Against: per-ring free f discards the
   smooth density profile. In ring 8 the fitted N_cl (148) already agrees with tracer x selection (133-149,
   JOURNAL l.10193), so a global model would mostly shrink the error, perhaps by 10-15% [A], which is the
   quantity most wanted.
3. **Lower the error ceiling (0.25) instead of calibrating k.** Against: it removes faint stars, i.e. most of the
   DR4 gain in ring 8, and shifts the tracer towards giants. A measured k(G) from parallax pulls may be the
   better trade; the scan A5 decides.
4. **PM dispersion of RV-confirmed members in rings 6-8.** v_los = 232.6 km/s isolates members; the selection is
   independent of PM, so there is no field model and no truncation. Against: DR4 RVs reach G ~ 17 [V, NGC 3201];
   ring 8 may give < 60 stars, error ~0.02 mas/yr [E], no better than now; RV errors are underestimated by ~1.6
   in open clusters [V]; the valid-RV selection is itself magnitude- and crowding-dependent.
5. **AGIS via all_source_astrometry rather than dropping rows.** Against: superseded AGIS solutions lost to
   SIF-CF because they were worse; they will fail the quality cuts. The loss table (A13) may show < 1% and make
   this unnecessary. I would build it only if A13 fails.
6. **Do not move the inner edge in the production DR4 profile.** Against: the region inside 460 arcsec is where
   DR4 may gain most (crowding handling), and A10 needs stars there. Keep it as a named variant.
7. **Freeze choices before looking at ring 8.** Against: a first look can expose a real problem that forces a
   change anyway, and with one analyst the freeze is only as good as the journal entry recording it.

## Caveats on this review

- DR4 facts are from the local paper summaries and texts, not from the archive. WSDB table availability
  (`all_source_astrometry`, `crowded_field_coverage_map`, `dr3_neighbourhood`) was not checked.
- Expected DR4 depth and member gain in ring 8 are estimates; no DR4 row was read.
- The mass-segregation size and the k_plx -> k_PM transfer are assumptions to be tested, not results.
