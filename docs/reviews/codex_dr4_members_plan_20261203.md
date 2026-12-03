The premise is partly wrong: production dispersions do **not** select stars by VB21 membership probability. They select by quality and PM error, then infer membership within each ring. VB21 probabilities select the stars used to estimate systemic PM. A DR4 membership threshold before dispersion fitting would therefore change the estimator and risk truncating its wings. (`src/ocen_dm/kinematics/outer_gaia.py:86`, `src/ocen_dm/kinematics/outer_profile.py:112`, `src/ocen_dm/kinematics/outer_profile.py:540`.)

**I would revise the draft before adopting a DR4 profile.** The principal blockers are selection-dependent kinematics, an inadequately specified joint PM–parallax likelihood, unidentifiable internal error calibration, and unsafe regression rebuilding.

Paper citations below refer to files in the supplied `DR4_release/summaries/` directory, except where explicitly marked `text/`.

**Answers to Q1–Q6**

1. **Q1 — Start with AGIS-only kinematics, but measure what that exclusion removes.** Require finite PMs, valid covariance and `unreliable_astrometry=false`; “AGIS-only” alone includes position-only solutions. Keep SIF-CF outside the baseline: its stated precision and spatial PM biases are unsuitable for unvalidated pooling with nominal astrometry. (`DR4-DPACP-215-Catalogue-validation.md:15`, `DR4-DPACP-204_Crowded_field_image_analysis.md:23`.)

   Treat SEAPipe primaries as a separate diagnostic sample. The severe secondary-error problem does not justify treating every SEAPipe solution alike: the full paper says secondaries never win astrometry consolidation, while some matched primary solutions supersede AGIS. (`text/DR4-DPACP-283-Source_environment_analysis.txt:536`, `text/DR4-DPACP-283-Source_environment_analysis.txt:552`.)

   Map retention against **radius, position angle, G, colour, local density and neighbour separation**. Radial incompleteness alone need not bias dispersion conditional on position; it becomes dangerous when selection changes the tracer population or depends on measured motion. Matching radial nodes cannot correct those effects: existing nodes encode only membership-weighted radius. (`src/ocen_dm/kinematics/outer_gaia.py:42`, `src/ocen_dm/kinematics/outer_gaia.py:122`.) Compare both releases on identical matched stars before comparing their full selected populations.

2. **Q2 — Keep membership inside the dispersion measurement.** A global discovery catalogue is useful for initialization and publication; its PM-derived probabilities should not become fixed weights or thresholds in a second fit to the same PMs. Fit means, dispersions and contamination jointly in each ring; publish the resulting probabilities. That preserves the production estimator’s essential structure. (`src/ocen_dm/kinematics/outer_profile.py:525`, `src/ocen_dm/kinematics/outer_profile.py:540`, `src/ocen_dm/kinematics/outer_profile.py:649`.)

   Do not constrain member fractions to follow the MGE to obtain agreement with the count profile. The draft proposes an MGE overlay, which should remain an external diagnostic. (`docs/PLAN_2026-12-03_dr4_members.md:55`.) If any astrometric discovery window is retained, include its likelihood normalization and test wing recovery.

3. **Q3 — Do not declare an EDR3-style RUWE threshold valid for DR4.** Start with catalogue reliability, finite positive errors, valid correlations and positive-definite covariance. Preserve missing-value masks and record rejection reasons. Then evaluate a predefined quality grid—e.g. RUWE 1.2/1.4/1.6 plus blend diagnostics—against external residuals and recovery tests, without choosing cuts to make dispersion decline or match a dynamical model. DR4 RUWE binarity thresholds are explicitly uncalibrated. (`DR4-DPACP-212-star-clusters.md:39`.)

   Retrieve photometry origin, visibility-period information and source-environment diagnostics alongside astrometry origin. Photometry and astrometry can come from different pipelines; an astrometric origin cut does not guarantee homogeneous G or colours. (`DR4-DPACP-297-Content-and-Properties.md:10`, `DR4-DPACP-283-Source_environment_analysis.md:28`.)

4. **Q4 — Internal magnitude splits cannot uniquely calibrate PM errors.** The observable variance is approximately
   \[
   \sigma_{\rm intrinsic}^2(G,R,\mathrm{population})+k^2e^2.
   \]
   Equal dispersion between magnitude bins assumes equal intrinsic kinematics and matched spatial/population selection. The previous plan’s assertion that correct errors necessarily give equal dispersions is too strong. (`docs/PLAN_2026-11-19_gaia_tests.md:30`.)

   Use internal error quartiles within narrow G, colour and radius cells as diagnostics. Estimate calibration primarily from **same-star HST–DR4 differences**, accounting for HST errors, covariance and its local reference frame; validate the frame alignment on held-out stars. The existing HST product explicitly warns that its zero point is relative. (`src/ocen_dm/selection/hst_gaia_match.py:82`.)

   Do not equate parallax \(k=1.14\) with PM calibration: the experiment estimates a robust scale of **parallax** residuals only. (`bin/gaia_plx_experiment.py:102`.) Likewise, the published M4 factor 1.3 comes from mixed-pipeline Gaia–HST residuals and is not a calibration of this AGIS-only omega Cen sample. (`text/DR4-DPACP-215-Catalogue-validation.txt:585`, `text/DR4-DPACP-215-Catalogue-validation.txt:601`.) Report calibration evidence; apply no inflation without approval.

5. **Q5 — Retain 1–1.6° as the initial control region, not as an established valid template.** Although acquisition starts at 0.75°, production scoring uses stars beyond 1°. The code’s own documentation reports cluster contamination inside 1°. (`src/ocen_dm/selection/field_template.py:130`, `src/ocen_dm/selection/field_template.py:138`.)

   Validate quadrants, tail-excluded sectors and independent radial controls. Testing the earlier plan’s 1.5–2° control requires extending the proposed 1.6° acquisition. (`docs/PLAN_2026-11-19_gaia_tests.md:38`, `docs/PLAN_2026-12-03_dr4_members.md:44`.) Greater depth changes population and measurement-error distributions; matching broad G limits and an error ceiling is insufficient evidence of transportability.

   For PM+parallax, estimate a **joint field density**, or an explicitly conditional parallax distribution. The experiment uses \(F(\mu)\,g_f(\varpi)\), with \(g_f\) learned near the cluster PM and then applied to the whole ring. That discards field PM–parallax dependence. (`bin/gaia_plx_experiment.py:87`, `bin/gaia_plx_experiment.py:142`.) Its ratio trick is exact only under the stated factorized likelihood, not for the draft’s full-covariance model.

6. **Q6 — Specify epochs, geometry, mean motions and shared uncertainties explicitly.** Propagate positions and covariance to a common epoch for matching, including HST; preserve ambiguous and unmatched cases rather than enforcing one-to-one matches silently. DR4 uses J2017.5, 1.5 years after DR3. At the repository’s adopted systemic PM, the bulk displacement is approximately **11 mas** over that interval. (`DR4-DPACP-297-Content-and-Properties.md:21`, `src/ocen_dm/cluster.py:61`.) The existing HST matcher estimates one bulk offset and then nearest-matches within 60 mas; that is not individual epoch propagation. (`src/ocen_dm/selection/hst_gaia_match.py:56`.)

   Retain star-by-star perspective subtraction and the directional depth covariance. Those are already implemented; a second radial correction would double-correct the measurements. (`src/ocen_dm/kinematics/outer_profile.py:153`, `src/ocen_dm/kinematics/outer_profile.py:520`.) The perspective term is approximately **0.105 mas/yr at 2400″**, using the adopted velocity and distance. (`src/ocen_dm/kinematics/perspective.py:11`, `src/ocen_dm/cluster.py:58`, `src/ocen_dm/cluster.py:65`.)

   Estimate systemic PM with intrinsic scatter, measurement covariance, rotation and angular coverage accounted for. The current implementation uses componentwise inverse-measurement-variance weights, which is insufficient as the specification of a precision systemic-motion measurement. (`src/ocen_dm/kinematics/outer_profile.py:109`.)

**Additional things wrong or missing**

- **Full covariance is promised but not supplied by the proposed precedent.** Production accepts only PM covariance; the parallax experiment multiplies scalar parallax densities into it. Implement the joint covariance of \((\mu_{\alpha*},\mu_\delta,\varpi)\), including both PM–parallax correlations. Handle missing parallaxes by marginalizing to PM-only rather than silently deleting those stars. (`docs/PLAN_2026-12-03_dr4_members.md:54`, `src/ocen_dm/kinematics/outer_profile.py:508`, `bin/gaia_plx_experiment.py:143`.)

- **The cluster parallax must not be fixed as exact.** At 5.43 kpc, \(1/D=0.1842\) mas. Use the adopted distance for the baseline, but diagnose residual zero-point dependence on G, colour and position. The tentative correction leaves proximity and spatial effects; do not let a residual offset reject members through their correlated PM errors. (`src/ocen_dm/cluster.py:65`, `aa61211-26_parallax_bias_recipe.md:36`.)

- **The low-error cut is no guarantee of negligible bias.** Production cuts the **average** projected error at \(0.4\sigma_{\rm pilot}\), not each component or covariance eigenvalue. (`src/ocen_dm/kinematics/outer_gaia.py:85`.) Even if a component satisfies \(e=0.4\sigma\), a true \(k=1.3\) gives approximately **5.4%** upward dispersion bias when raw errors are deconvolved. Freeze the pilot before evaluating DR4 motions and test stricter ceilings.

- **Selection matching can silently disappear.** When fewer than 3,000 matched template stars remain, the function reverts to the unmatched template. Production does not inspect the returned matching flag. Require an explicit failure or a separately reviewed fallback. (`src/ocen_dm/selection/field_template.py:162`, `src/ocen_dm/selection/field_template.py:191`, `src/ocen_dm/kinematics/outer_gaia.py:99`.)

- **Counts need their own selection.** The existing count builder uses all finite \(G<17\) detections, including field stars, without kinematic quality or membership cuts. Reusing `ocen_dr4_members` would change that observable. (`bin/build_count_profiles.py:117`, `bin/build_count_profiles.py:124`, `bin/build_count_profiles.py:160`.) Build separate detection-completeness and astrometric-selection maps; do not transfer EDR3 completeness to DR4. The shape fitter currently reads an explicitly named existing completeness product. (`bin/fit_shape_counts.py:119`.)

- **Rotation outputs are not consistently raw-error measurements.** Current means and field fraction average raw and eta fits even though reported dispersions use raw errors. Store means and their joint uncertainties separately for each fit in the new product. (`src/ocen_dm/kinematics/outer_gaia.py:109`, `src/ocen_dm/kinematics/outer_gaia.py:128`.) The downstream component loader defaults to published EDR3 rotation, and the rotation fitter explicitly loads EDR3. Both need explicit DR4 routing. (`src/ocen_dm/kinematics/likelihood.py:308`, `bin/fit_rotation_field.py:128`.)

- **Estimator failures are not adequately exposed.** If every multistart is rejected, `dispersion_2d` can retain its default \(0.4,0.4\) mas/yr solution without triggering `at_bound`; optimizer success is not checked. Interval searches also return a value when no crossing is found. Require convergence and interval-status fields, with failures preventing publication. (`src/ocen_dm/kinematics/outer_profile.py:579`, `src/ocen_dm/kinematics/outer_profile.py:634`, `src/ocen_dm/kinematics/outer_profile.py:650`.)

- **The proposed regression rebuild can overwrite the products it protects.** Both builders overwrite canonical files and insert current timestamps, so byte identity is incompatible with an ordinary rebuild. Rebuild from frozen inputs into an isolated destination; compare scientific columns and stable metadata; assert original hashes remain unchanged. (`docs/PLAN_2026-12-03_dr4_members.md:42`, `src/ocen_dm/kinematics/outer_gaia.py:140`, `src/ocen_dm/kinematics/outer_gaia.py:148`, `src/ocen_dm/selection/field_template.py:104`, `src/ocen_dm/selection/field_template.py:117`.) Preserve source IDs, origin/winner identifiers, exact query, schema and checksums; the current field product drops source IDs and sky coordinates. (`src/ocen_dm/selection/field_template.py:89`.)

**Tests and acceptance criteria I would require**

These are proposed adoption gates, not claims that existing tests satisfy them.

| Test | Required result |
|---|---|
| EDR3 preservation | Original product hashes unchanged; isolated rebuild reproduces stable content; DR4 commands cannot write EDR3 paths. |
| Schema and consolidation | Unique adopted physical-source/winning-solution identities; explicit duplicate resolution; valid covariance; audited NULL handling; all input rows accounted for. |
| Full-pipeline injections | Inject before membership selection and repeat template construction, systemic PM, selection, fitting and radial-node calculation. Test every ring, measured contamination, anisotropy, rotation gradients, non-Gaussian wings and nonzero PM–parallax correlations. Require bias below \(0.3\sigma_{\rm stat}\), pull width 0.9–1.1 and approximately 68% coverage, with Monte Carlo uncertainty reported. |
| Independent field validation | Fit and validate on disjoint field samples; resample template uncertainty. Region, bandwidth and matching changes should move each dispersion by less than \(0.5\sigma_{\rm stat}\), or trigger investigation before adoption. |
| Selection/population validation | Compare identical matched stars, matched G/colour/radius samples, quality variants and angular sectors. Unexplained shifts above \(0.5\sigma_{\rm stat}\) block an unqualified adoption. |
| Error calibration | Held-out same-star residuals support raw errors, or demonstrate that residual calibration uncertainty affects dispersions by less than \(0.5\sigma_{\rm stat}\). Otherwise report the limitation and seek approval for a measured correction. |
| Geometry and means | Known systemic motion, perspective and rotation recover in asymmetric mock footprints; stable results under epoch propagation, centre uncertainty and distance sensitivity. |
| Fit diagnostics | No silent optimizer fallbacks or unbracketed intervals; simulated-calibrated PM/parallax residual checks in every ring and important selection stratum. Show data, fitted components and residuals. |

The earlier T1 thresholds are a reasonable starting point, but **200 realizations give roughly 3.3 percentage points of sampling uncertainty on 68% coverage**. A rigid 0.63–0.73 pass interval will sometimes reject a calibrated estimator by chance; report binomial uncertainty and extend borderline cases. (`docs/PLAN_2026-11-19_gaia_tests.md:26`.)

Existing tests do not establish these gates: the 2D recovery tests use synthetic fields and zero PM-error correlation, while the parallax injection explicitly sets correlation to zero and omits depth. (`tests/test_outer_profile.py:129`, `tests/test_outer_profile.py:151`, `bin/gaia_plx_experiment.py:189`, `bin/gaia_plx_experiment.py:193`, `bin/gaia_plx_experiment.py:196`.) Do not copy the existing test demanding a monotonically falling measured profile into DR4 acceptance criteria. (`tests/test_outer_gaia.py:42`.)

I would implement a separate DR4 measurement path, first reproduce PM-only measurements on common stars, then introduce joint parallax information, then assess the enlarged population. Produce counts independently. Leave dynamical models unchanged and inspect residuals before any adoption; never tune selection to make those models fit.

**1. Verified versus assumed**

Verified by reading: the selection rules, likelihood factorization, covariance handling, template fallback, averaging of means, count selection, downstream routing, overwrite behavior and tests cited above. I read the complete draft and all six requested paper summaries, plus relevant full-text passages.

Assumed or unmeasured: actual WSDB schema/flags and contents, DR4 local completeness, usable AGIS counts, template transportability, error scales and residual systematics. Paper statements are documentary evidence, not local calibration. I ran no database queries, fits or tests and modified nothing.

**2. Strongest argument against my recommendation**

Independent ring fits and strict origin separation can discard useful information and weaken the sparsest measurements. The earlier plan reports **95.5% field contamination** in the last ring, where global spatial/parallax regularization could materially improve identification. (`docs/PLAN_2026-11-19_gaia_tests.md:7`.) AGIS-only selection may also preferentially remove blended cluster populations. My proposed baseline could therefore be less representative and less precise than a validated joint global analysis. The decisive comparison is recovery under realistic selection and field mismatch, not a preference for independent bins.

**3. What I would still check to be sure**

- Actual origin codes, available superseded solutions, covariance definitions and duplicate identifiers.
- Epochs and reference-frame transformations for every external catalogue.
- HST residual covariance and selection; whether external RV members provide an independent validation sample.
- Spatial and population dependence of AGIS retention and \(G<17\) completeness.
- Field PM–parallax structure near the cluster locus, including tail contamination.
- Cross-release error covariance before interpreting DR4–EDR3 differences as independent.
- Joint uncertainties among systemic PM, rotation, dispersions, membership and radial nodes.
- Reproducible end-to-end recovery and unchanged EDR3 hashes.