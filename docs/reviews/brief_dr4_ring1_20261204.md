# Problem: first Gaia DR4 tangential PM-dispersion ring sits high against HST (omega Cen)

Repository: oCen_dm (cwd). Read-only review. Do NOT run anything longer than ~1 minute, write nothing in the repo.

## Context
We fit omega Cen dynamics (spherical Jeans, JAM) to HST PM (oMEGACat, our own measurement, quality-flagged stars,
3-360"), MUSE LOS, and our Gaia PM-dispersion rings (radial and tangential components separately, 300-2400").
We are replacing Gaia EDR3 rings by Gaia DR4 rings. DR3 and DR4 agree in all 9 rings (max 1.5 sigma), DR4 errors
~2x smaller. Figure: plots/fit_data_dr3_dr4.png (script bin/dr4/plot_fit_data_dr3_dr4.py).

## The issue (mas/yr)
| | HST 311" | HST 341" (340-360 bin) | EDR3 300-380 (r_med 357") | DR4 300-380 (r_med 361") | DR4 380-460 (427") |
| sigma_R | 0.564+-0.003 | 0.531+-0.029 | 0.510+-0.052 | 0.517+-0.026 | 0.489+-0.012 |
| sigma_T | 0.478+-0.008 | 0.465+-0.027 | 0.474+-0.049 | 0.503+-0.027 | 0.421+-0.014 |
Extrapolating HST's local sigma_T slope to 361" gives ~0.45: DR4 is +0.05 high, 1.3 sigma vs the 341" bin, ~2.0 sigma
vs the 311" point carried out. DR4 sigma_R is slightly low instead, so the 1D (R+T combined) overlap test that we ran
(DR4/HST = 1.039+-0.040, radius-matched) passed: R and T deviations cancel.

## What is known (JOURNAL.md, 2026-09-19 and 2026-12-03 entries; grep "overlap", "Step 1b", "bridge", "G split")
- Stitching method: HST extended to 360" with flagged stars; Gaia inner edge 300"; error ceiling 0.4*sigma_VB21(R)
  per star; the established test is dispersion overlap of quality-selected stars on both sides.
- Gaia quality cut and HST hq footprint are nearly disjoint; HST unflagged stars (beyond ~340") have underestimated errors.
- Bridge test: on the same 19,104 EDR3-selected stars, DR4 astrometry changes no ring by more than 0.007 mas/yr.
- DR4 ring 1 has 193 stars (EDR3: 50). The ~143 extra stars are DR4-only selections; G split shows only G<18 stars
  populate ring 1 (G<18: sigma_T 0.493+-0.028, N 153). Ring 2 (380-460) G split: G<18 sigma_T 0.391+-0.013 vs
  G18-19.5 0.460+-0.018 (3.1 sigma), user decided to keep ring 2 as is.
- Inside 0.67 deg, DR4 CF (crowded-field) astrometry supersedes AGIS for many bright stars; our sample uses AGIS
  solutions taken from all_source_astrometry. Crowding split (bin/dr4/crowding_split.py): stars dropped by the
  parallax+CMD cuts are broader at 380-582" at equal G (+1.8 to +2.8 sigma).
- A star-by-star DR4-HST comparison (213 stars) showed excess scatter x1.8 at 300-460" but mostly due to HST unflagged stars.

## Relevant code
src/ocen_dm/kinematics/outer_gaia_dr4.py (measure_rings, build_dr4_profile), src/ocen_dm/kinematics/outer_gaia.py,
src/ocen_dm/kinematics/likelihood.py (_dr4_ours_component, _edr3_ours_component), src/ocen_dm/kinematics/hst_profile.py,
bin/dr4/adopt_profile.py, bin/dr4/ext_rings_btilt.py, bin/dr4/adopted_gsplit.py, bin/dr4/crowding_split.py,
bin/dr4/hst_dr4_errors.py, results/dr4/profile_dr4.ecsv, data/processed/kinematics/ocen_pm_dispersion_{edr3,dr4}_ours.ecsv.

## Checks we propose (not run yet)
1. Old vs new stars in 300-380": fit sigma_R, sigma_T separately for stars common with EDR3 and DR4-only stars.
2. Component-wise overlap: split DR4 into 300-340 and 340-380 sub-rings, compare with HST flagged stars R and T.
3. Error-ceiling scan in ring 1 (0.3/0.4/0.5 x sigma_VB21): if sigma_T moves with the ceiling -> underestimated errors.

## Questions
a) Is the tangential excess real, statistical (~1.5 sigma), or a systematic? Which systematics could raise sigma_T and
   lower sigma_R in a crowded ring for bright stars (e.g. scan-angle-correlated errors, correlated pmra/pmdec errors
   projected onto R/T, centre offset, perspective/rotation term, membership of the mixture, AGIS vs CF selection)?
b) Critique our three checks: will they discriminate? What is missing? What outcome means what?
c) If it is a systematic, what should we do for the refit (drop ring 1, restrict to a sub-sample, inflate errors only
   with user approval — we do not add ad-hoc error floors) and how would we justify it?
Separate what you verified in the code/data from what you assume. Argue against your own conclusion.
