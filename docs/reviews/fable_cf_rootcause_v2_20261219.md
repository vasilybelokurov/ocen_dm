# Fable review (2026-12-19) of plan v2 (CF root cause)
Brief: scratch brief_rootcause_v2 (plan v2 text reproduced in docs/PLAN_2026-12-19_cf_rootcause_v3.md history).
Reviewer quick checks: unweighted, 3-sigma clip, mutual nearest 0.15", Q_DR4 AGIS, DR3 propagated to 2017.5.
Reviewer's T sign is positive towards increasing PA (opposite to ours). NOT reproduced by us at the time of writing.

## Summary
- T2 already answered in quick-look form: on 32,442 CF-AGIS-DR3 triples CF differs from both nominal releases;
  AGIS and DR3 agree to <0.01 mas/yr beyond 460".
- "Constant-T vortex" not established: constT and solid rotation degenerate over 300-900"; no rule should rest on
  either coefficient. Estimand: per-ring d_T(R) and its 460-900" mean.
- AGIS/DR3 arms of T3 and T4 lack stars: only 45 Q_DR4 (191 loose) AGIS stars at 225-345" have an HST hq neighbour.
- T8 biased towards its hypothesis (regression dilution, -sig_e^2/(sig_int^2+sig_e^2)); valid only for field / G<16.
- Missing discriminator: another CF region (T2 cannot exclude an error common to both nominal releases).

## Quick-look per-ring d_T (reviewer sign), rings 300-380/380-460/460-600/600-750/750-900"
CF-AGIS  +0.025+-0.011 +0.051+-0.009 +0.056+-0.005 +0.067+-0.005 +0.064+-0.005
CF-DR3   +0.016+-0.017 +0.061+-0.014 +0.060+-0.006 +0.070+-0.005 +0.061+-0.006
AGIS-DR3  0.000+-0.012 +0.010+-0.006 +0.007+-0.004  0.000+-0.003 -0.007+-0.003
- Holds in every G bin (G 12-16: CF-AGIS +0.026..+0.045, AGIS-DR3 -0.005+-0.002).
- Affine+vortex: constT +0.042+-0.010, rot600 +0.019+-0.009 (only the sum constrained); AGIS-DR3 constT +0.020,
  rot600 -0.018 would fail a coefficient rule although d_T ~ 0. Moving centre 150" S: constT +0.016, rot600 +0.042.
- Residual translation (-0.024, 0.000) after App. C, drifting with G: fit offsets per G bin. CF G - AGIS G < 0.006.
- Positions CF-AGIS at 2017.5: no tangential pattern (constT -0.003+-0.016 mas) [non-discriminating].
- Member rotation vs G at 460-900" (G 12-16/16-17.5/17.5-18.5/18.5-19/19-19.5): CF 0.237 0.244 0.268 0.267 0.264;
  AGIS 0.209 0.193 0.205 0.203 0.189; DR3 0.212 0.198 0.206 0.200 0.180 (+-0.004-0.011): neither flat.

## Recommendations
- T2 formal rerun (GLS, full covariances); asymmetric conclusion (shared AF windows/pipeline/34 months).
- Drop T3 AGIS/DR3 arms; T3 G-slope rule is circular on same stars (= T1). Keep CF-HST d_T vs G only [rotation flat in G assumed].
- T4: CF/HST/AGIS hat underpowered (50-200 bright stars), positive CF-AGIS error correlation inflates eps_HST. AGIS and DR3 never in one hat.
- Membership on AGIS PMs favours AGIS: define on DR3 or symmetrically.
- Block bootstrap ~ naive errors; does not capture field-scale systematics (nominal ~0.02 mas/yr [A]).
- New: M1 other CF regions (47 Tuc rotating; NGC 4372 / M4 non-rotating); M2 FPR if in WSDB; M3 K from CF-AGIS
  (no HST) at matched G/crowding vs K_HST; M4 project d on CF error-ellipse axes.
- Rules: CF differs if |d_T(AGIS-DR3)| < 0.015 at 95% per 460-900" ring and CF-DR3 - CF-AGIS within 2 sigma.
  "CF at fault" needs M1 or CF-HST G slope inside 300" > 3 sigma with same sign. Member/field: consistency within 2 sigma.
  F2: same sign from M3 and CF/HST/DR3 hat.
- Rank: T2+T1 map; M1; M3; T9 (constT vs rot injections); M2; T3 CF-HST only; T5; T7; T4 CF/HST/DR3 low power; M4.
  Drop T3 AGIS/DR3 arms, T8 members G>16, T4 with AGIS, T6 beyond one pass.
