"""Guards for D6 transient dynamics / dynamical identifiability."""
import numpy as np
import pytest

import d6_transient_dynamics as d6
import d5_parameter_identifiability as d5


def test_A_recovered_exactly_from_transient():
    T = 4.0 * d6.tau_rel(d6.I0)
    t, r = d6.simulate_radial(d6.I0, d6.A, d6.P1, d6.P2, 10.0, T, 0.01)
    A_rec = d6.A_from_transient(t, r, d6.I0, d6.P1, d6.P2)
    assert abs(A_rec - d6.A) / abs(d6.A) < 1e-6


def test_relaxation_rate_matches_eigenvalue():
    I = d6.I0
    rp, rm = d6.fixed_points(I)
    lam = d6.relaxation_rate(I)
    assert np.isfinite(lam) and lam < 0.0
    assert abs(lam - d6.A * rp * (rp - rm)) < 1e-12
    assert d6.tau_rel(I) > 0.0


def test_tau_rel_varies_with_operating_point():
    taus = [d6.tau_rel(I) for I in (15.0, 26.28, 46.3)]
    assert all(np.isfinite(x) and x > 0 for x in taus)
    assert max(taus) - min(taus) > 1e-3


def test_trajectory_jacobian_full_rank_but_ill_conditioned():
    _t, _base, J = d6.trajectory_jacobian(d6.I0)
    assert J.shape[1] == 3
    assert np.linalg.matrix_rank(J) == 3
    sv = np.linalg.svd(J, compute_uv=False)
    assert sv[-1] > 0.0
    # Strong A-(p1,p2) coupling: correlations near 1 (scale-invariant evidence).
    C = np.abs(d6.param_correlation(J))
    assert C[0, 1] > 0.9 and C[0, 2] > 0.9


def test_non_exponential_discrimination():
    ne = d6.non_exponentiality(d6.I0)
    assert np.isfinite(ne["r2_log"])
    assert ne["r2_log"] < 1.0            # not a pure exponential
    assert ne["inst_rate_cv"] > 0.0      # rate varies along trajectory


def test_noise_recovery_finite_and_deterministic():
    a = d6.noise_recovery(0.5, 0.02, seed=0)
    b = d6.noise_recovery(0.5, 0.02, seed=0)
    assert np.isfinite(a["rel_err"])
    assert a["rel_err"] == b["rel_err"]


def test_all_outputs_finite():
    for I in (15.0, 26.28, 46.3):
        assert np.isfinite(d6.tau_rel(I))
    for sigma in (0.1, 0.5, 1.0):
        row = d6.noise_recovery(sigma, 0.05)
        assert np.isfinite(row["rel_err"])


def test_invalid_domain_handling():
    # p1<=p2 violates the model domain; joint fit must not crash.
    row = d6.joint_fit_noise(0.1, 0.02)
    assert np.isfinite(row["A_rel"])
    # H antiderivative returns NaN where the discriminant is negative (no real
    # fixed points), e.g. a high current beyond the upper boundary.
    assert np.isnan(d6.H_antideriv(10.0, 300.0))