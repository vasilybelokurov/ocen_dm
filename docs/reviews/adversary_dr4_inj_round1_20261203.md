# Adversarial round 1 on docs/PLAN_2026-12-03_dr4_inj_stage2.md (v1), 2026-12-03 (two Opus referees)

## Referee A (statistics / method)
1 BLOCKER field circular (inject from template = fit template); latitude asymmetry of the tail-masked template (b-half counts 23.3 vs 9.0 in |dmu|<1 at 4500-5500" -- corrected by the lead author: shape ratio 1.09+-0.18); add contamination injections.
2 MAJOR injected stars inside bootstrap fit template (~10-15 % optimistic) -> disjoint halves.
3 MAJOR frame bug: residual relative to template-star systemic PM re-referenced to ring star (+-0.3-0.5 mas/yr smear) -> confirmed.
4 MAJOR one truth only -> truth grid + no-DM N-body.
5 MAJOR pull s.d. > 1 in all 8 cases (mean 1.07); last ring fails bias, pull and sigma_stat in R and T; symmetric intervals on skewed likelihood.
6 MAJOR 200 realisations too few for the gates; paired seeds.
7 MINOR k analytic: k=1.15 -> +0.0028 mas/yr (0.36 sigma_stat at 2400-3000").
8 MINOR donors |dmu|<1 impure (73 % at 4500-5500").  9 MINOR C1/C2 underspecified.  10 MINOR depth term absent.

## Referee B (astrophysics / Gaia)
1 BLOCKER N-body family dropped; projected A_nodm snapshot gives sigma_R/T 0.196/0.241, 0.175/0.199, 0.139/0.214, 0.159/0.167 with N ratios matching the data; most particles above E_crit; strongly non-Gaussian T.
2 MAJOR field from fitting template; E2 control-window ratios 1.51/1.24/0.79/0.92 -> held-out 2-3 deg field, x1.25/x0.8 stress.
3 MAJOR k amplitudes too low (parallax k 1.18-1.21 at G 17-19; DR4 doc x1.3 UNVERIFIED citation); analytic table (k=1.3 ~ +0.006 mas/yr).
4 MAJOR depth: N-body sigma_z 34-57 pc -> +0.003..0.007 mas/yr unmodelled.
5 MAJOR tail streaming: T vs M sigma_T 0.234 vs 0.204, 0.215 vs 0.177 -> streaming case.
6 MINOR binaries irrelevant (MC: rms PM 0.017-0.020 mas/yr among binaries, bias ~1e-4).
7 MINOR C1 ad hoc -> N-body + 2x wing stress.  8 MINOR other systematics negligible (analytic).  9 MINOR last ring fails sigma_stat; only case N there.
