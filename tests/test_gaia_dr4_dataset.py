"""DR4 Gaia datasets in the likelihood: product schema, radial range, rotation options, forbidden combinations."""
import numpy as np
import pytest

from ocen_dm.kinematics.likelihood import KinematicData, load_profile
from ocen_dm.kinematics.outer_gaia import load_edr3_profile
from ocen_dm.kinematics.outer_gaia_dr4 import load_dr4_profile

pytest.importorskip("astropy")


def _have_product():
    try:
        load_dr4_profile(); return True
    except FileNotFoundError:
        return False


pytestmark = pytest.mark.skipif(not _have_product(), reason="DR4 product not built (results/dr4/profile_dr4.ecsv)")


def test_schema_matches_edr3_columns_used_by_the_likelihood():
    t4, t3 = load_dr4_profile(), load_edr3_profile()
    for c in ("r_lower", "r_median", "r_upper", "n_stars", "sigma_pmr", "sigma_pmr_err", "sigma_pmt", "sigma_pmt_err",
              "mean_pmr", "mean_pmt", "streaming2", "f_field", *[f"r_node{i}" for i in range(8)]):
        assert c in t4.colnames and c in t3.colnames


def test_default_range_is_the_edr3_range_and_none_takes_all():
    p = load_profile("gaia_dr4_ours_radial")
    t3 = load_edr3_profile()
    assert p.n == len(t3) and np.allclose(p.r_lower, t3["r_lower"]) and np.allclose(p.r_upper, t3["r_upper"])
    assert load_profile("gaia_dr4_ours_tangential", r_max_arcsec=None).n == len(load_dr4_profile()) == 13
    assert p.instrument == "GaiaDR4" and p.r_nodes is not None and p.r_nodes.shape == (p.n, 8)


def test_values_are_the_product_and_errors_only_grow():
    t = load_dr4_profile()[:9]
    for comp, col in (("radial", "sigma_pmr"), ("tangential", "sigma_pmt")):
        for rot in ("published", "ours"):
            p = load_profile(f"gaia_dr4_ours_{comp}", rotation=rot)
            assert np.allclose(p.value, t[col]) and np.all(p.err_lo >= np.asarray(t[col + "_err"]) - 1e-12)
    pr = load_profile("gaia_dr4_ours_radial")              # published rotation: no radial streaming
    assert np.allclose(pr.streaming2, 0.0) and np.allclose(pr.err_lo, t["sigma_pmr_err"])


def test_no_eta_model_and_bad_rotation_refused():
    with pytest.raises(ValueError):
        load_profile("gaia_dr4_ours_radial", error_model="eta")
    with pytest.raises(ValueError):
        load_profile("gaia_dr4_ours_radial", rotation="other")


@pytest.mark.parametrize("edr3", ["gaia_edr3_ours_radial", "gaia_edr3_ours_tangential", "gaia_edr3_pm"])
def test_never_combined_with_edr3(edr3):
    with pytest.raises(ValueError):
        KinematicData.load(["gaia_dr4_ours_radial", edr3])


def test_dr4_pair_with_hst_and_muse_loads():
    d = KinematicData.load(["hst_pm_radial_ours", "hst_pm_tangential_ours", "muse_los_dispersion",
                            "gaia_dr4_ours_radial", "gaia_dr4_ours_tangential"])
    assert sum(p.n for p in d.profiles if p.instrument == "GaiaDR4") == 18
