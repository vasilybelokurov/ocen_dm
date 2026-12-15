# Gaia DR4 SIF crowded-field data for the omega Cen mass model: review and plan (Fable, 2026-12-15)

Labels: [V] verified (file or paper), [E] estimate from verified numbers, [A] assumed.
Local reads done (1 core, no WSDB, no fit): `data/raw/gaia_dr4/ocen_dr4_cf.fits`, `data/raw/gaia_dr4/ocen_dr4_agis.fits`
(joined on source_id), `data/processed/kinematics/ocen_pm_dispersion_hst_ours.ecsv`; DPACP-204 Sect. 3.4, 3.7, 4.2, App. B, C.

## Executive summary

- **Yes, CF is new PM data we have not used. No, it should not enter the likelihood.** The CF proper motions cannot
  measure a 0.5-0.7 mas/yr dispersion: the true per-star error is of the same size as the dispersion and the quoted
  errors are too small by a G-dependent factor of about 1.2 (G 19-20) to 3-4.5 (G < 16) [E, numbers below].
- Reject (a) inner profile, (b) 300-600" bridge ring, (d) mass segregation, (e) epoch-astrometry refit.
- The two uses worth doing use CF **positions and G only**: (f) a crowding measure per AGIS star to settle the open
  380-460" sigma_T G-dependence; (c) a one-catalogue count profile to test the HST/Gaia tie of the count tracer.
  (f) first; (c) only if the tracer tie is still a live systematic.
- The "frame offset" in the brief is not a frame offset: it is the App. C magnitude-dependent CF bias. After the
  Table C.1 correction the CF centre gives (-3.30, -6.73) against our AGIS mu_sys (-3.23, -6.74) [V].
- The cheap decisive pilot is a star-by-star CF minus HST comparison inside 300" (local files, about 30 min of work).
  My zeroth version of it (below) already fails the thresholds; run it only to put the number on record.

## Evidence from the local files

1. **Quoted CF errors inside 300"** [V]: median pmra_error 0.13 (G 13-15), 0.14-0.17 (15-16), 0.25-0.36 (16-17),
   0.43-0.65 (17-18), 0.66-1.2 (18-19), 1.3-2.3 (19-20) mas/yr. All 476,849 solutions are 6p; ruwe and
   astrometric_excess_noise are NULL for CF rows, so the usual Gaia quality cuts do not exist.
2. **Implied error scale** [E]: k = sqrt(robust width^2 - sigma_HST^2) / median quoted error, with sigma_HST(1D) of
   0.70 (r < 150"), 0.58 (150-300"), 0.47 (300-600") from our HST profile.

   | G | r < 150" width, k | 150-300" width, k |
   |---|---|---|
   | 13-15 | 0.91, 4.5 | 0.68, 3.1 (N 40) |
   | 15-16 | 0.84, 2.6 | 0.73, 3.1 |
   | 16-17 | 1.01, 2.0 | 0.84, 2.4 |
   | 17-18 | 1.27, 1.6 | 0.95, 1.7 |
   | 18-19 | 1.80, 1.35 | 1.14, 1.5 |
   | 19-20 | 2.93, 1.24 | 1.72, 1.3 |

   The implied true error never falls below about 0.35-0.6 mas/yr at any magnitude: a crowding floor, as DPACP-204
   Sect. 3.7 warns (SM excess noise not calibrated). Widths are IQR-based; field contamination is not removed (small in
   the centre). The paper's "normalised residuals 1.0-1.1" is consistent with the faint end only.
3. **Numbers** [V]: stars with max(pmra_error, pmdec_error) < 0.25 mas/yr: 2,300 inside 300", 81 at 300-600".
   Below 0.4: 11,745 and 811. HST has 6 x 10^5 stars inside 300" at errors of about 0.05. To get sigma to 2% from CF,
   k would have to be known to about 3% [E: variance 0.36, error variance about 0.25].
4. **AGIS cannot calibrate CF here** [V]: of 116,932 superseded stars only 20,551 have a 6p AGIS solution in our ASA
   pull, with median AGIS errors 0.27-4 mas/yr (that is why CF won); pull widths 3-4. Only 652 pass Q_DR4-like cuts,
   all G > 19, with pulls 1.1-1.26.
5. **App. C** [V]: NGC 5139, nominal = CF + aG + b with (a, b) = (-0.097, 1.093) for pmra and (-0.038, 0.453) for
   pmdec. Local CF medians inside 150" run from (-2.74, -6.54) at G 16-17 to (-2.41, -6.25) at G 19-20, i.e. 0.1
   mas/yr per mag, as tabulated. CF minus AGIS medians on matched stars (+0.6, +0.2) agree with C.1 (+0.5 to +0.7,
   +0.2). The Fig. 7 value mu_delta = -5.76 is not reproduced in any magnitude bin (-6.05 to -6.60): a typo or a
   mean over all sources including field stars [A]. Do not use it.
6. **X shape** [V]: pmra_pmdec_corr inside 300" has median +0.05 and 5-95% range -0.19 to +0.33; visibility periods
   29-30. Correlations are mild in omega Cen; they are not the limiting problem.

## Q1. Ranking

| Use | Verdict | Reason |
|---|---|---|
| (f) crowding measure for inner AGIS rings | **Do first** | open issue, positions + G only, no CF astrometry risk |
| (c) one-catalogue count profile 0-2400" | Do second, optional | tests the HST (f625w < 19) / Gaia (G < 17) tie; completeness must be measured |
| (a) PM dispersion/rotation inside 300" | Reject | k = 1.2-4.5, G- and r-dependent; if calibrated on HST it carries no independent information |
| (b) bridge ring 300-600" | Reject | 81 stars below 0.25 mas/yr; AGIS ring 300-380" already gives 0.510 +- 0.018; no HST beyond 470" to calibrate k |
| (d) mass segregation | Reject | bias of 0.1 mas/yr per mag and k(G) are degenerate with the signal |
| (e) epoch astrometry refit | Reject | same detections as the AGIS solution; no gain without a new blend model |
| absolute rotation from CF mean PMs | Reject | 0.15 mas/yr spatial bias against a 0.2-0.3 mas/yr signal |

## Q2. Plans

### (f) Crowding measure for AGIS stars at 300-600"
1. Data: all gaia_source rows (any astrometry_origin) inside 700": source_id, ra, dec, phot_g_mean_mag,
   astrometry_origin, winning_source_id_astro. Local files cover CF and 6p AGIS rows; 2p nominal rows need a
   four-column pull from the existing server cone table (ask the user first). No crowded_field_source needed.
2. Remove duplicates: drop gaia_source_environment rows within 120 mas of a CF row (about 88,000 such pairs
   catalogue-wide, Sect. 3.7); one row per winning_source_id_astro.
3. Metric per Q_DR4 star: summed neighbour flux within 1.0" and within 2.1" over the star's own flux (two apertures,
   fixed now).
4. Freeze the threshold on parallax pulls, exactly as Q_DR4 was frozen: keep metric slices with robust pull width
   <= 1.2 x cleanest slice and |pull| > 4 fraction <= 0.5%. No dispersion is looked at before this.
5. Test: ring 380-460", G 18-19.5, sigma_T in the clean versus crowded halves, and over-plot per-star PM
   distributions before any claim.
   - Pass (crowding confirmed): clean half within 1.5 sigma of the G < 18 value (0.39-0.40) and crowded half higher by
     >= 2.5 sigma. Then propose the frozen cut to the user for all rings; nothing changes without approval.
   - Fail: no dependence (difference < 1.5 sigma). Crowding by resolved neighbours is ruled out; record and stop.
6. Injection check (50-realisation pilot): the cut must not bias sigma in rings 4-9 by more than 0.3 sigma_stat.

### (c) Count profile
1. Same deduplicated catalogue plus crowded_field_coverage_map for the SIF footprint.
2. Completeness against HST inside 300" by G and radius (match with the pair-offset histogram peak; positions
   moved to a common epoch). Adopt the faintest G limit with completeness >= 95% and flat within +-3% from 0 to 300".
   If no limit fainter than G = 17 passes, stop: nothing gained over the present tracer.
3. Counts in the production bins, field level from the existing far-field products; over-plot on the present HST and
   G < 17 counts and on both tracer MGEs.
4. Decision: if the single-catalogue profile agrees with the tied profile within errors, record as a validation and
   change nothing. If the tie normalisation differs by > 2 sigma, propose a tracer refit to the user.

### Kinematics (not recommended; what it would take)
crowded_field_source (is_spurious, n_scans, matched_transits, astrometric_duplicate_source_id); cuts on n_scans,
visibility periods and error only; Table C.1 applied per star; full 2x2 PM covariance; k(G, r) measured star by star
against HST; likelihood restricted to stars without an HST PM to avoid double counting. That last condition leaves
bright saturated giants and stars beyond 345-470", where k cannot be measured. This is why it is rejected.

## Q3. Pilot and drop criteria
Star-by-star CF minus HST inside 300" (HST errors negligible), App. C applied, local means removed (HST PMs are
relative), in bins of G and radius: robust width of the difference over the quoted CF error, plus the tail fraction
beyond 4 sigma. Over-plot the difference histograms on the Gaussian expectation.
Drop CF kinematics if any of: k > 1.3 in any bin with quoted error < 0.3 mas/yr; k varies by more than 10% across G or
radius; tail fraction > 1%; fewer than 5,000 stars with k x error < 0.3 mas/yr outside the HST footprint.
My estimate gives k = 2-4.5 at G < 17 and 81 stars at 300-600": all four criteria fail.

## Q4. Traps
- CF new sources carry CF source_ids; superseded stars keep the nominal id (winning_source_id_astro differs).
  One CF solution can be copied to several nominal sources (about 15,000 catalogue-wide).
- unreliable_astrometry, ruwe and excess noise are NULL for CF rows; no standard quality filter applies.
- gaia_source contains only non-spurious CF sources; is_spurious matters only if crowded_field_source is used.
- Spurious sources cluster along two scan directions near bright stars (Sect. 3.4): mask around G < 10 stars for counts.
- CF magnitudes are SM-based and tied to G by an overlap calibration; photometry errors are large for new sources
  (Sect. 4.3), so a G limit near 20 has Eddington bias. Stay >= 1 mag brighter than the completeness limit.
- Cross-match bug: about 3,000 wrong CF-nominal matches (App. B.3); 120 mas radius misses stars with large position
  errors (B.2).
- Epoch: CF positions are at the Gaia reference epoch; a bulk shift of about 0.05-0.1" against HST is expected
  (journal 2026-12-03 peak offsets). It matters for matching only.
- The pseudocolour prior (sigma 0.085 per micron) ties PM to chromatic shifts; no colour, so no CMD membership for
  new CF sources.
