The outer coverage starts at **300″**, with median radius 361″, not at 360″ ([profile:49](<data/processed/kinematics/ocen_pm_dispersion_dr4_ours.ecsv:49>)). Also, the inner CF selection includes matched stars; the held-out test excludes them ([inner:42](<bin/dr4/cf_inner_rotation_rings.py:42>), [boundary:76](<bin/dr4/rc_boundary.py:76>)). [V]

**Treat this as unresolved model/data incompatibility, not a CF calibration measurement. Defer production MCMC.**

My working ranking [A], with discriminating cheap tests:

1. **Model/tracer rigidity.** One count tracer and fixed flattening determine the LOS weighting; cylindrical rotation supplies the common velocity field ([fit:71](<bin/fit_rotation_field.py:71>), [fit:84](<bin/fit_rotation_field.py:84>), [fit:102](<bin/fit_rotation_field.py:102>)). Test the existing spherical law, then fit inner/outer radial subsets and inspect LOS residual harmonics. A substantial offset shift would expose dependence on these assumptions.

2. **Calibration transfer failure.** The inner calibration’s median G is 14.2; science-ring medians approach 18 ([calibration:27](<results/dr4/cf/rc_inner_loose.json:27>), [rings:93](<results/dr4/cf/cf_inner_rotation_rings.json:93>)). Test matched/unmatched CF separately, with common G/radius/PA weights. The exterior failure does not establish the interior correction’s magnitude or sign.

3. **Estimator mismatch—test this first because it is cheapest.** Data use error-dependent weights across each annulus; predictions use a uniform azimuthal average at its median radius ([inner:24](<bin/dr4/cf_inner_rotation_rings.py:24>), [fit:192](<bin/fit_rotation_field.py:192>)). Evaluate predictions at actual CF positions with identical weights. The sector check beyond 300″ does not validate this comparison ([sectors:45](<bin/dr4/rc_boundary_sectors.py:45>)).

4. **MUSE spatial systematics.** The likelihood supplies one systemic velocity and independent stellar residuals ([fit:194](<bin/fit_rotation_field.py:194>), [fit:203](<bin/fit_rotation_field.py:203>)). Split by pointing/epoch and opposite sectors; compare overlapping measurements. A global zero point alone is absorbed by `vsys`.

A free offset is sound **as a sensitivity nuisance**, not an independently identified calibration. Negative `d_cf` means the underlying model predicts *more* rotation than observed CF ([fit:194](<bin/fit_rotation_field.py:194>)). Central regularity provides no independent calibration: the first datum is at 21″ and the inner velocity node is free ([rings:8](<results/dr4/cf/cf_inner_rotation_rings.json:8>), [fit:55](<bin/fit_rotation_field.py:55>)). Use calibration-prior sensitivity, including transfer uncertainty. Gradients remove only a constant bias; arbitrary LOS/tangential-PM ratios retain projection dependence.

Next: matched sampling, spherical-law comparison, then a distance profile with an external prior in native PM units. Constrain component flattenings from counts before freeing them; leave `i(R)` last. [A]

Separately:

1. **Verified versus assumed:** [V] citations establish implementation and saved summaries. Reported ML/profile numbers are journal records, not independently reproduced results ([JOURNAL:10833](<JOURNAL.md:10833>)). [A] Ranking and proposed interpretations remain hypotheses. Nothing was modified or executed.
2. **Strongest counterargument:** CF calibration failure could dominate even with a correct model; my ranking could reverse after matching samples.
3. **Needed for confidence:** end-to-end recovery under real footprints, correlated ring-error coverage, projection convergence, and optimizer convergence. Existing field-recovery tests exercise a different estimator ([test_rc_common.py:29](<tests/test_rc_common.py:29>)). Sector uncertainties also omit shared calibration uncertainty ([sectors:63](<bin/dr4/rc_boundary_sectors.py:63>)).