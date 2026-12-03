# Adversarial review, round 2: docs/PLAN_2026-12-03_dr4_outer_members.md (v2)

Same two Opus referees as round 1 (docs/reviews/adversary_dr4_outer_round1_20261203.md). [N] numerical, [R] reasoning.

## Referee A (statistics) -- verdict: not ready (spec fixes only)

Round-1 status: template contamination partly (F1 cleanliness untested; latitude replaces contamination); estimand
partly (bias vs 2nd moment reported, not corrected); ceiling resolved; normalisation mostly (f_c constant in G);
PM-selected CMD resolved; circular injections resolved; gate statistics resolved; T2 partly; blinding mostly; T1
resolved; PM-parallax conditional moot.

N1 MAJOR [N] full-azimuth averaging does not cancel the relevant latitude term. ln Sigma(b) of the field
   (Q_DR4, G<20.5, err<0.091, 0.75-2 deg, tails masked): all stars slope -0.118+-0.003 /deg, quadratic 0.043+-0.006;
   PM window 1-2.5 mas/yr from mu_sys slope -0.058+-0.018, quadratic 0.037+-0.089 (unconstrained). Residual
   (c + a^2/2)<db^2>, <db^2> = 7.3 deg^2 (3-4.5 deg) vs 0.3 (rings): linear terms ~-4 % near-cluster fraction; a 10 %
   field error at the cluster PM -> 2-8 misassigned stars at 3000-3700" -> dsigma 0.007-0.025 vs sigma_stat ~0.012.
   Fix: explicit F(mu|b) fitted on F1 + cone PM sidebands, evaluated at each ring's b distribution; in-ring PM control
   windows as the binding gate; identical masks.
N2 MAJOR F1 cleanliness assumed. Fix: PM radial profile in F1 after S1-S3 on/off track; pre-registered tolerance in
   contaminating stars per target ring (< 0.3 sigma_stat equivalent).
N3 MAJOR V1 not runnable (no 2-3 deg data; 3.75-4.5 -> 3-3.75 lever arm ~3 deg^2 vs 7 needed). Fix: cone 1-2 deg
   off-cluster PM sidebands + in-ring control windows, or fetch 2-3 deg.
N4 MAJOR S3 '99 % containment' defined on noise (~2 stars per G bin); SFD over-corrects foreground dwarfs
   differently in ring and F1. Fix: ridge + width per G bin, window ridge +- N width (+ reddening spread), N frozen,
   member loss from V2.
N5 MAJOR V4 Delta_pred unfalsifiable (0.006 Gaussian vs 0.013 winged) and five changes at once. Fix: pre-register
   the velocity family (N-body); one-change-at-a-time ladder.
N6 MAJOR P0 for EDR3 with a DR4 Q_DR4 far field = template/selection mismatch; latitude confounded. Fix: EDR3
   far field or DR4-only P0; F1 and F1 reweighted to the rings' b.
N7 MINOR blinding: guard cannot tell injections from data (signed marker / separate entry point); contrast counts in
   two window sizes leak sigma (single pre-registered window >= 1 mas/yr).
N8 MINOR f_c(r) exponent degenerate with a sigma gradient; fix alpha from CMD-selected counts.
N9 MINOR k-scaling has no decision rule; bias ~0.002 under the 0.091 ceiling; report, do not gate.
Blocking: N1, N2, N3, N6; then freeze N4 window and N5 family before any outer sigma.

## Referee B (astrophysics / data) -- verdict: ready to code after A, B, C

Round-1 status: T1 resolved; faint PM errors resolved (0.091 -> G <~ 19.1, median err crosses 0.091 at G 19.0, k ~1.0
[N]); template contamination partly; held-out field partly (2-3 deg data missing); inner CMD resolved (DR4 ebv IS SFD:
corr 0.9985, median ratio 1.000 [N]; SFD at ~/data/dustmaps/sfd; Bayestar/DECaPS do not cover); Jacobi, T9, [M/H],
parallax resolved.

A MAJOR [N] tail stars in F1: no-DM N-body at 3-4.5 deg has 154 particles within 1 mas/yr of the local cluster PM
  (140 within 0.6; median offset 0.41); bipolar lobes span +-60 deg in PA, a +-30 deg mask removes ~75 %; residual ~1
  per deg^2 before the ceiling = a few % of the S1+S3 field at the cluster PM, as a narrow peak (N-body overpredicts
  outskirts ~3x: upper bound). Fix: axis at 3-4.5 deg from N-body/stream track, mask >= +-45 deg, free cluster-like
  fraction in F1, sector-by-sector counts within 0.6 mas/yr vs template prediction.
B MAJOR [N] forecasts ignore S1. Excess within 1 mas/yr with S1+S2+S3: 1900-2400" 990+-32 (field ~9), 2400-3000"
  400+-20 (~14), 3000-3700" 161+-14 (~20), 3700-4500" 76+-11 (~29), 4500-5500" 29+-11 (~44). sigma_stat ~0.02 at
  3700-4500" (marginal), ~0.04 at 4500-5500" (fails). No-DM N-body sigma falls 5.2 -> 3.8 km/s there. Fix: restate;
  pre-register 4500-5500" as expected to be dropped.
C MAJOR EDR3 part of P0 not like-for-like (DR4 PM errors ~1.7x smaller at fixed G). Fix: gaia_dr3 3-4.5 deg far field,
  or label indicative.
D MINOR V1 needs 2-3 deg data: extend the server annulus to 2.0-4.5 deg; 2-3 deg as test set only.
E MINOR latitude/dust: annulus-averaged density 1.05-1.15x centre (absorbed by normalisation); no trend of the
  near-cluster-PM field fraction with b inside 2 deg [N]; SFD over F1 0.087-0.283 (1-99 %); use SF11 (0.86 x SFD,
  arXiv:1012.4804) with colour-dependent BP-RP coefficients; reweight template to the ring's (G, colour) after S1-S3.
F MINOR ceiling's G limit varies with sky position (fraction under 0.091 at G 18.8-19.1: 0.75-0.93 by sector) -> same
  G reweighting.
