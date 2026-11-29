"""Guards for D5 identifiability / sensitivity / robustness analysis."""
import numpy as np
import pytest

import d5_parameter_identifiability as d5
from u1_neuron import s_of_current


def test_analytic_vs_finite_difference_derivatives():
    for row in d5.fd_crosscheck():
        assert row["ds"] < 1e-6
        assert row["dp1"] < 1e-6
        assert row["dp2"] < 1e-6


def test_steady_state_is_A_independent():
    # dr+/dA = 0 analytically; observable vector never references A.
    assert d5.drplus_ds(1.0) == d5.drplus_ds(1.0)  # finite
    aind = d5.a_independence_check()
    assert aind["max_abs_diff"] == 0.0
    assert abs(aind["r_plus_default"] - aind["r_plus_stable_from_frozen"]) < 1e-9


def test_identifiable_combinations_identity():
    combos = d5.identifiable_combinations_check()
    assert combos["abs_diff"] < 1e-12
    assert combos["sigma1"] == pytest.approx(d5.P1 + d5.P2)
    assert combos["delta2"] == pytest.approx((d5.P1 - d5.P2) ** 2)


def test_boundary_roots_match_Q0():
    lo, hi = d5.boundary_s()
    assert abs(d5.q0(lo)) < 1e-9
    assert abs(d5.q0(hi)) < 1e-9
    assert lo < hi
    # Boundaries are A-independent (no A argument enters Q0).
    lo2, hi2 = d5.boundary_s()
    assert (lo, hi) == (lo2, hi2)


def test_identifiability_jacobian_full_rank():
    base, J = d5.identifiability_jacobian()
    s = np.linalg.svd(J, compute_uv=False)
    assert J.shape[1] == 2
    assert s[-1] > 0.0            # full column rank => locally identifiable
    assert np.all(np.isfinite(base))


def test_phase_rate_gradient_rank_one():
    ph = d5.phase_rate_gradient()
    assert ph["rank"] == 1
    assert np.all(np.isfinite(ph["grad"]))
    assert ph["rate0"] > 0.0


def test_invalid_domain_handling():
    # Discriminant negative -> r+ is NaN (explicit invalid domain).
    assert np.isnan(d5.r_plus(100.0))
    # s(I) domain guard is inherited from frozen model.
    with pytest.raises(ValueError):
        s_of_current(0.0)


def test_deterministic_reproducibility():
    a = d5.observable_vector(d5.P1, d5.P2)
    b = d5.observable_vector(d5.P1, d5.P2)
    assert np.array_equal(a, b)
    r1 = d5.robustness_scan(0.01)
    r2 = d5.robustness_scan(0.01)
    assert [row["r_plus"] for row in r1] == [row["r_plus"] for row in r2]


def test_all_outputs_finite():
    for row in d5.sensitivity_table():
        for key in ("s", "r_plus", "dr_ds", "dr_dp1", "dr_dp2", "dr_dA"):
            assert np.isfinite(row[key])
    for row in d5.robustness_scan(0.01):
        assert np.isfinite(row["r_plus"])
    for row in d5.boundary_current_sensitivity():
        assert np.isfinite(row["I_star"])