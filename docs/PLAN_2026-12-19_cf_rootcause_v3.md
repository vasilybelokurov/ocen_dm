# Plan v3 (2026-12-19): root cause of the CF vs HST / AGIS / MUSE mismatch -- revised after reviews
Status: EXECUTED 2026-12-19 (results: JOURNAL 2026-12-19; results/dr4/cf/rc_*.json).
Supersedes docs/PLAN_2026-12-18_cf_rootcause.md (v1) and the v2 draft. Reviews of v2:
docs/reviews/codex_cf_rootcause_v2_20261219.md, docs/reviews/fable_cf_rootcause_v2_20261219.md.
User request 2026-12-19: devise tests, discuss with Fable and Codex, carry out the full revised set, report.
All tests descriptive: no correction is applied to any adopted model; no error floors or jitter.

## Changes from v2 (and why)
- Estimand for F1 is the per-ring d_T(R) (and its 460-900" mean) with offsets fitted per G bin. The constant-T vs
  solid-rotation split is degenerate over 300-900" and depends on the centre (Fable, Codex): reported with its
  correlation only, never used for attribution.
- New: App. C leakage test (Codex): d_T of raw CF - AGIS, of the App. C correction vector alone, and of corrected
  CF - AGIS on identical stars and weights; per-G offsets absorb a G-dependent translation.
- New: other CF regions (Fable M1): CF - AGIS d_T(R) about the centres of 47 Tuc, NGC 4372, M4, M22 (omega Cen as
  control). Same sign/amplitude everywhere -> pipeline; scales with cluster rotation -> coupling to the real field;
  only omega Cen -> specific to this region.
- New: K without HST (Fable M3): CF error scale from CF - AGIS and CF - DR3 whitened widths, vs K_HST.
- New: error-ellipse projection (Fable M4) and one pass of instrumental regressions (T6).
- Validation (T9) expanded (Codex): mocks on the real CF-AGIS geometry, G and covariances: null, G-dependent
  translation, shear, injected vortex, injected solid rotation; false-vortex rate and coverage for 30/60/120" blocks.
- Membership, where needed, is defined on DR3 PMs (symmetric between CF and AGIS).
- Dropped: T3 AGIS/DR3-HST arms (45-212 stars; circular on same stars), T8 for members at G > 16 (regression
  dilution gives a negative slope under the null), T4 with AGIS (positive CF-AGIS error correlation biases
  eps_HST; ~50-200 bright stars), M2 FPR (no FPR schema in WSDB, checked 2026-12-19).
- T7 replaced by a same-star test: HST catalogue stars with MUSE v_LOS, matched to CF, r < 100": sigma_LOS / sigma_PM
  for CF and for HST on the identical stars.

## Tests
A. Tangential pattern (F1)
A0 Validation (T9): 50 mock realisations per case on the real matched geometry.
A1 CF - AGIS, CF - DR3, AGIS - DR3 on triples and all pairs: d_T, d_R per ring (300-380, 380-460, 460-600, 600-750,
   750-900") and per (ring, G bin) with per-G offsets; GLS and OLS; blocks 30/60/120"; raw / App. C vector / corrected;
   members vs field (DR3 membership); 2D binned vector map.
A2 Other CF regions (M1).
A3 Inside 300": CF - DR3 and CF - AGIS direct; CF - HST d_T vs G per ring (assumes rotation flat in G [A]).
A4 Error-ellipse projection; d_T vs scan_direction_strength_k2, n_scans, excess noise, crowding in G bins (one pass).
B. Dispersion gap (F2)
B1 K from CF - AGIS / CF - DR3 (no HST) vs K_HST, per G and radius.
B2 HST like-for-like: HST sigma_R, sigma_T on CF-matched stars with the same estimator and the same depth term; quoted-
   error tercile split.
B3 Same-star MUSE: r < 100", sigma_LOS / sigma_PM for CF and HST on the same stars.

## Decision rules (Fable, adopted)
- CF differs from the nominal pipeline if |d_T(AGIS - DR3)| < 0.015 mas/yr at 95% in each 460-900" ring and
  CF - DR3 agrees with CF - AGIS within 2 sigma.
- "CF at fault" additionally needs A2 (pattern in non-rotating fields, or not scaling with rotation) or a CF - HST
  G slope inside 300" > 3 sigma with the same sign as outside.
- Splits (member/field, GLS/OLS, block size) are consistent if within 2 sigma (paired).
- F2: an attribution needs B1 and B2/B3 to point the same way.
