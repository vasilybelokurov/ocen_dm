# Fable review (2026-12-18): CF vs HST/AGIS/MUSE -- frames (Q1) and root cause (Q2)
Brief: CF comparison findings (JOURNAL 2026-12-18). Reviewer ran a quick read-only check (scratch script, not in repo);
its numbers are NOT yet reproduced by us.

## Q1 (verified, arXiv:2404.03722v2 Sec. V, VIII.1)
- HST: per-exposure 6-parameter transformations to cluster reference stars, finally per star from its 100 nearest
  reference stars -> removes translation, rotation, expansion (incl. perspective), both shears, and any gradient on
  scales above the ~100-neighbour patch. Sec. V.3 *_corrected: subtracts clipped median PM of 50-150 neighbours of
  similar magnitude (+-0.5 mag) within 600 UVIS px (24"); cost 0.65/sqrt(150) = 0.053 mas/yr. Paper: "this local
  approach ... also removes any signature of rotation"; rotation recovered only as Gaia (DR3 + FPR) minus HST.
- Dispersions: second-order only (+0.4% from correction noise if not in the quoted errors; -1.5% if a star is in its
  own reference list: both unverified). HST plate scale tied to Gaia DR3 -> no 3-5% scale error.
- CF can restore the HST mean field (CF - HST in 2D, per magnitude bin; Table 10 with 2.5x more stars), but only as
  well as CF's own large-scale frame; App. C is a pure G-dependent translation.
- CF - HST d_R = -0.011..-0.016 at 180-300" (3-4 sigma) ~ perspective contraction at 300" (-0.013): check not removed
  or double-counted on one side.

## Q2 reviewer's own check (CF vs Q_DR4 AGIS, 0.15" match, 33k stars at 300-900", unweighted LSQ, 3-sigma clip)
- Linear model (terms at 600"): constant-T -0.038+-0.013, solid rotation -0.022+-0.011, expansion +0.009+-0.011,
  shear -0.005/-0.010+-0.002, offset (-0.022, -0.001).
- Constant-T by ring: -0.047, -0.056, -0.068, -0.065 at 300-460, 460-600, 600-750, 750-900".
- Constant-T by G (460-900"): -0.030 (12-15), -0.040, -0.047, -0.054, -0.072 (18-18.75), -0.070 (18.75-19.5).
- Field stars too (non-members -0.053+-0.009, members -0.067+-0.003). Flat (<~0.01) in neighbour count, quoted error,
  excess noise, gof, pseudocolour, BP-RP, scan-direction columns, visibility periods.
- AGIS member rotation at 600-900" flat in G (-0.184 to -0.193) -> G trend in CF (~2 sigma). CF bulk offset drifts
  with radius at the 0.03 level (App. C tie not spatially uniform).
- Brief's -0.04..-0.05 is error-weighted (bright-dominated); at G > 18 (most CF ring stars) it is -0.07.
- Table 10 used Gaia FPR (earlier SIF processing) and tan i = 0.947 came from Table 10/MUSE: the inner agreements are
  not independent; only the MUSE shape is.
- Ring-level sigma_R deficit vanishes on same stars (sample or K); sigma_T compression equally explained by ~0.1
  mas/yr unquoted HST tangential noise at the HST field edge.

## Tests ranked
1. DR3 as third corner (CF-DR3, AGIS-DR3 vortex + G fits; 2D vector map of CF-AGIS).
2. Inward extension / Table 10 contamination: on HST stars, tangential mean of (Gaia - HST corrected) for AGIS-loose
   G<17 vs CF stars, in G bins and 30" rings; repeat with FPR PMs.
3. Three-cornered hat on CF/HST/AGIS triples at 225-380": eps_X^2 from pairwise variances, per component.
4. HST self-consistency at field edge: sigma by epochs, baseline, quoted-error tercile; raw vs corrected.
5. Geometry of compression: CF-on-HST slopes in pmra/pmdec, along CF error ellipse, by PA sector; redo after c(G).
6. Like-for-like rings: HST rings on CF-matched stars and G range.
7. MUSE D_kin: restates the dispersion offset; check on MUSE-matched stars only.
Unverified: CF pipeline internals; HST reference-list self-inclusion; whether pmra_corrected_err includes correction noise.
