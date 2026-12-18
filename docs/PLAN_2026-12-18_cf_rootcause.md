# Plan 2026-12-18: frames (HST relative vs CF absolute) and root cause of the CF mismatch
Reviews: docs/reviews/codex_cf_rootcause_20261218.md, docs/reviews/fable_cf_rootcause_20261218.md.
Status: PROPOSED (awaiting user OK). All steps local data, 1-5 cores, minutes each; no WSDB queries.

## Q1 answer (both reviewers, verified in arXiv:2404.03722v2 Sec. V, VIII.1)
HST PMs are relative: per-star 6-parameter transformations from the 100 nearest reference stars remove translation,
rotation, expansion (incl. perspective), both shears and gradients above the ~100-neighbour scale; *_corrected
additionally subtracts the neighbour median (50-150 stars, +-0.5 mag, 24"). Mean fields are lost; dispersions only at
second order (<~2%). CF can restore the HST mean field (CF - HST, 2D, per G bin) only once CF's own frame is shown
clean: App. C is a pure G-dependent translation and does not constrain rotation-like terms.

## Steps (ranked by information per effort)
T1. Re-estimate CF - AGIS properly (same stars, 300-900"): Cartesian fit with offset, affine terms (rotation,
    expansion, shears), ring- and G-binned constant-T; full 2x2 covariances; spatial block bootstrap; HQ cuts.
    Reproduce Fable's G trend (-0.03 at G<15 to -0.07 at G>18). 2D binned vector map.
T2. DR3 as third corner (data/raw/gaia_dr4/ocen_dr3_far.fits): same fit for CF - DR3 and AGIS - DR3.
    Pattern only in pairs containing CF -> CF. Also in AGIS - DR3 -> AGIS. (Caveat: DR3/DR4 share early data.)
T3. Inward extension and Table 10 contamination: on HST stars, mean T of (Gaia - HST corrected) in 30" rings and G
    bins, separately for CF stars and loose-AGIS G<17 stars. CF rising with G and AGIS not -> CF artefact inside
    too; gives a correction c(G, R). Both equal -> the excess is real or in HST.
T4. Three-cornered hat on CF/HST/AGIS triples (225-380"), per R/T component, errors-in-variables:
    eps_X^2 = [var(X-Y) + var(X-Z) - var(Y-Z)]/2; raw and corrected HST. Breaks the K circularity.
    eps_HST,T above quoted -> "CF sigma_T compression" is HST noise; eps_CF consistent with K_HST -> CF.
T5. HST self-consistency and like-for-like: HST sigma_R/T at fixed R and G split by epochs/baseline/quoted-error
    tercile, raw vs corrected; HST rings restricted to CF-matched stars and G range, same estimator. Calibration
    cell means re-estimated on held-out stars with a minimum cell population.
T6. Instrumental regressions: CF - AGIS and CF - HST residuals vs scan_direction_*, pseudocolour, crowding, fit
    diagnostics at fixed R, PA, G (Fable: flat to ~0.01; confirm with held-out sky blocks).
T7. MUSE like-for-like: LOS mean vs PM along the projected minor axis in identical spatial bins; D_kin only at r<100"
    (oMEGACat VI limit) and on MUSE-matched stars.
Then (if T1-T3 locate the fault): Q1 product = 2D CF - HST mean-field map per G bin, with propagated errors,
validated on held-out stars and against AGIS where they overlap.

## Outcomes -> attribution
- CF-only pattern in T1/T2, G-dependent, also inside 200" in T3: CF frame artefact; derive c(G, R) or restrict CF to
  dispersions.
- Pattern in AGIS - DR3: standard DR4 at fault; CF rotation would then be right.
- T4 eps_HST > quoted: HST errors underestimated -> HST sigma too high, consistent with MUSE D_kin (HST 4.9-5.4 kpc).
- T5 deficit vanishes like-for-like: ring-level dispersion gap is sample/K, not astrometry.
