# Adversarial round 2 on docs/PLAN_2026-12-03_dr4_inj_stage2.md (v2), 2026-12-03

## Referee A
1 BLOCKER lead-author correction used the residual frame; in absolute PM at the locus b>b_c 73/19,311 vs b<b_c 42/31,474 (ratio 2.8+-0.5) -> production template ~13 % low at the locus for all-azimuth rings; build b-reweighted template. [verified: 74/19,311 vs 42/31,474]
2 MAJOR no gates / outcome meanings -> specified (admission, G slope, C n_0.3, N flag); ring 4500-5500 reported only.
3 MAJOR disjoint halves double template noise; production template noise common to all rings -> real-data template bootstrap (TB).
4 MAJOR E_crit undefined; resample to Nc; check snapshot path (exists).
5-7 MINOR D/S analytic; donors need the 0.091 cut and real positions/rotated covariances.
8 MINOR dispersion_2d drops lo/hi; frame fix not yet in code.  9 MINOR ~14,100 fits sufficient.

## Referee B
1 MAJOR N-body centre offset (-0.6,-15.2,-75.1) pc and core velocity offset ~1.5 km/s from the observed 6D -> shift before projection; project through load_members.
2 MAJOR N-body truth ambiguous (plain vs MAD s.d. differ 2-8x; kurtosis 27-350) -> posterior predictive check primary; three secondary truths.
3 MAJOR E_crit: Jacobi energy with McMillan17 tidal tensor at present position; pericentre r_J only a flag.
4 MINOR sample Nc without replacement; truth is effectively one realisation (sigma/sqrt(2N) 0.006-0.017); equal-mass particles.
5 MINOR depth 50 pc stress only; streaming delta 0.05 realistic (N-body on-off tail <v_R> -0.013..+0.041).
6 MAJOR k(G) is parallax only; measure PM k(G) from the G dependence of sigma (degenerate with equipartition); bracket k=1.3.
7 BLOCKER (physical question) nothing discriminates DM vs no-DM -> DM mock, iterated B run, or power statement; user decision.
8 MINOR ~11,700 fits sufficient.
