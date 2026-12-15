[V] Two premises need correcting. The AGIS download already retrieves solutions superseded by CF, so supersession alone does **not** create a missing bridge population ([fetch_dr4_cone.py:7–19](bin/dr4/fetch_dr4_cone.py:7)). Also, 1.077 is a **dispersion ratio**, not a calibrated HST error multiplier ([JOURNAL.md:3223](JOURNAL.md:3223)). The envelope tracer is opt-in, rather than the code default ([tune_jam_to_data.py:87–100](bin/tune_jam_to_data.py:87)).

**Recommendation:** use CF first to audit astrometry and completeness. Admit CF kinematics only after a held-out calibration demonstrates a useful dispersion measurement. Do not pool it immediately with HST or AGIS.

Below, [V] means verified, [E] calculated estimate, and [A] proposed choice or assumption. “CF paper” references the local [DPACP-204 full text] (DR4 doc pack: papers/DR4_release/text/DR4-DPACP-204_Crowded_field_image_analysis.txt).

**Ranked uses**

1. **[A] Astrometric audit:** compare CF with HST and paired AGIS solutions, mapping magnitude, crowding and spatial effects. Highest immediate value; moderate interpretation risk.
2. **[A] Central detection/completeness audit:** establish where the current count tracer misses stars. Potentially valuable, but a deep catalogue is not automatically a complete, homogeneous tracer.
3. **[A] Additional 300–600″ kinematics:** worthwhile only if CF supplies usable stars rejected or absent from the existing AGIS selection.
4. **[A] Inner dispersion check:** useful as external validation; high risk as an additional likelihood dataset. Rotation needs a stricter spatial-bias test.
5. **[A] Mass segregation:** defer until magnitude-dependent measurement and selection effects are controlled. A G trend alone is insufficient.
6. **[A] Epoch refitting:** reserve for diagnosing a specific failure. Reproducing the catalogue solution cannot independently validate shared calibration errors.

**Concrete plan for the first two uses**

1. **[A] Establish identities and quality before examining dispersions.** Retrieve the actual `crowded_field_source` table: IDs, duplicate reference, `matched`, `is_spurious`, `ref_epoch`, astrometry, uncertainties and correlations, solution type, visibility periods, `n_scans`, `matched_transits`, and G flux statistics. Obtain `all_source_match`, the CF–SEAPipe match/winner table, coverage maps and image-summary scan angles. Preserve nominal and winning IDs separately; resolve many-to-one associations rather than deduplicating coordinates blindly. These products and consolidation relationships are documented in [CF paper:213–245] (DR4 doc pack: papers/DR4_release/text/DR4-DPACP-204_Crowded_field_image_analysis.txt:213) and [CF paper:638–720] (DR4 doc pack: papers/DR4_release/text/DR4-DPACP-204_Crowded_field_image_analysis.txt:638).

   [A] Initial cuts: nonspurious, unambiguous identity, finite six-parameter solution, positive-definite covariance, ≥10 detections and detection fraction ≥0.5. Start at \(16<G<18\), with largest PM-error eigenvalue’s square root ≤0.3 mas/yr. Freeze cuts before dispersion inspection; do not transplant AGIS RUWE thresholds.

2. **[A] Apply and test the published correction.** For omega Cen, add
   \[
   \Delta\mu_{\alpha*}=-0.097G+1.093,\qquad
   \Delta\mu_\delta=-0.038G+0.453
   \]
   in mas/yr. The sign is explicitly **nominal = CF + aG + b** ([CF paper:1035–1062] (DR4 doc pack: papers/DR4_release/text/DR4-DPACP-204_Crowded_field_image_analysis.txt:1035)).

   [A] Check the correction on matched stars across G and position. Estimate any additional spatial correction on training blocks; validate on untouched blocks. Require the held-out residual mean field’s 95% upper bound on RMS to be <0.03 mas/yr per component; require <0.02 for rotation work. Otherwise restrict the footprint or stop that use.

3. **[A] Calibrate against appropriate references.** Use unsaturated HST high-quality stars, matched after epoch propagation and locating the pair-offset peak. The established matching pitfall is recorded at [JOURNAL.md:10449–10452](JOURNAL.md:10449).

   Account for HST’s local mean subtraction before interpreting differences as measurement noise. The loader uses locally corrected PMs and assumes zero HST component correlation ([hst_profile.py:116–151](src/ocen_dm/kinematics/hst_profile.py:116)). A fitted constant alone is insufficient.

   [A] Compare superseded stars with their retained AGIS solutions, separating clean and rejected AGIS cases. Include both catalogues’ uncertainties and investigate shared calibration covariance. Estimate CF error scales from paired residuals, never by forcing dispersion agreement. Report any measured rescaling for user approval before applying it.

4. **[A] Test the complete two-dimensional distribution.** Use
   \(C_{\alpha\delta}=\rho\,\epsilon_\alpha\epsilon_\delta\), rotate covariance consistently, and inspect whitened residuals by scan orientation. Do not clip the X-shaped wings. Their correlation origin is documented at [CF paper:422–435] (DR4 doc pack: papers/DR4_release/text/DR4-DPACP-204_Crowded_field_image_analysis.txt:422). The existing estimator includes the covariance cross-term, but that does not validate CF’s reported covariance ([outer_profile.py:525–537](src/ocen_dm/kinematics/outer_profile.py:525)).

5. **[A] Control membership and selection.** Prefer independent HST photometric membership information, supplemented by a field mixture. Avoid a narrow CF-PM membership window; normalize any retained astrometric selection. Match comparisons in position, G and stellar population. Build separate detection and kinematic-retention maps versus G, radius, azimuth, scan coverage and neighbour brightness.

   For counts, compare a deduplicated nominal-plus-CF catalogue against completeness-characterized HST detections in fixed magnitude slices. Admit only cells with ≥90% measured recovery and ≤5% uncertainty in the completeness correction. Failure means a restricted completeness diagnostic, not a new tracer.

**Cheapest decisive kinematic pilot**

[A] After obtaining flags, use one fixed HST-quality overlap region, initially 150–300″ and \(16<G<18\), with enough independent matches to constrain the following bounds. Insufficient overlap is **inconclusive**, not evidence of failure.

[A] Run approximately 50 simulations using the observed positions, full covariances, membership selection and measured residual structure, spanning intrinsic dispersions 0.5–0.7 mas/yr. Freeze these gates:

- absolute dispersion bias <0.02 mas/yr in both components;
- mean standardized bias <0.3, pull SD 0.8–1.2;
- at least 44/50 nominal 95% intervals cover truth;
- unexplained residual-variance 95% upper bound <0.02 \((\mathrm{mas/yr})^2\);
- matched-subset dispersion differences have 95% intervals contained within ±0.02 mas/yr.

[E] That variance budget changes a 0.5 mas/yr dispersion by about 0.02 mas/yr. Fifty trials can reject gross failure; passing permits broader validation, not adoption.

[A] Drop CF kinematics for this project if no useful subset meets these bounds without unsupported covariance corrections. Retain its photometric/completeness uses. Keep computation within the stated limits.

**Likelihood entry and remaining traps**

[A] Initially use CF only for validation. Later replace overlapping observations, or rebuild profiles from disjoint stellar IDs across HST, AGIS and CF. A joint repeated-measurement likelihood is another option, requiring approval and validation. Current dataset guards address Gaia-release overlap, not a CF/HST identity partition ([likelihood.py:419–430](src/ocen_dm/kinematics/likelihood.py:419)). Plot predictions over measured profiles and average over selected-star radii, as supported by [likelihood.py:484–527](src/ocen_dm/kinematics/likelihood.py:484).

[V] The Fig. 7 caption really quotes \((-2.89,-5.76)\); it does not establish the appropriate frame transformation ([CF paper:422–426] (DR4 doc pack: papers/DR4_release/text/DR4-DPACP-204_Crowded_field_image_analysis.txt:422)). [A] Resolve it with same-star, same-selection corrected differences, not a bulk-vector substitution.

[V] PSF-spike sources can survive detection-count filtering, pseudocolour is prior-constrained, and bright-star uncertainties lack SM excess-noise calibration ([CF paper:227–245] (DR4 doc pack: papers/DR4_release/text/DR4-DPACP-204_Crowded_field_image_analysis.txt:227), [269–272] (DR4 doc pack: papers/DR4_release/text/DR4-DPACP-204_Crowded_field_image_analysis.txt:269)). [A] Never use pseudocolour as membership colour; inspect bright-star masks and scan-aligned artifacts.

**1. Verified versus assumed.** I read code, tests, journal, metadata and local papers; short read-only FITS inspections confirmed the supplied CF counts, missing quality columns and epoch 2017.5. No query, fit, tests or modifications were made. All thresholds above are proposed, not established calibrations.

**2. Strongest argument against this answer.** [V] The paper reports normalized residual widths of 1.0–1.1 ([CF paper:549–561] (DR4 doc pack: papers/DR4_release/text/DR4-DPACP-204_Crowded_field_image_analysis.txt:549)). [A] A conservative audit could delay a useful central check unnecessarily.

**3. Needed for confidence.** Verify archive schema, HST epoch/local-correction operator, usable overlap, calibration transfer to CF-only stars and completeness. Add regression coverage for identity joins, correction sign, strong correlated errors, spatial bias and overlap rejection: the inspected mixture tests use zero measurement correlation ([test_mixture_recovery.py:16–26](tests/test_mixture_recovery.py:16)).