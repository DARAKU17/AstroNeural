"""Guards for D7 cross-model discrimination."""
import numpy as np
import pytest

import d7_cross_model_discrimination as d7
import d6_transient_dynamics as d6


def test_trajectory_metrics_finite():
    t, v, _ = d7.sim_fhn(0.5, T=50.0)
    m = d7.trajectory_metrics(t, v)
    for key in ("ptp", "peak", "trough", "mean"):
        assert np.isfinite(m[key])
    assert m["ptp"] > 0.0


def test_non_exponentiality_range():
    t, v, _ = d7.sim_fhn(0.5, T=50.0)
    ne = d7.non_exponentiality(t, v, v[0])
    assert np.isfinite(ne)


def test_phase_aligned_rmse_le_raw():
    rng = np.random.default_rng(0)
    n = 200
    t = np.linspace(0, 10, n)
    base = np.sin(t)
    shifted = np.sin(t + 0.3)          # phase-shifted copy
    raw = d7.raw_rmse(base, shifted)
    algn = d7.phase_aligned_rmse(t, base, shifted)
    assert algn <= raw + 1e-9


def test_equilibria_eigenvalues_stable():
    xh, evh = d7.hh_equilibrium_eigs(5.0)
    assert np.all(evh.real < 0.0)       # rest stable
    xf, evf = d7.fhn_fixed_eigs(0.0)
    assert np.all(evf.real < 0.0)
    xm, evm = d7.ml_fixed_eigs(0.0)
    assert np.all(evm.real < 0.0)


def test_multi_trajectory_A_consistency():
    mt = d7.multi_trajectory_A()
    assert mt["spread"] < 1e-6           # A global across currents
    assert mt["heldout_rel_err"] < 1e-6  # held-out prediction accurate


def test_all_outputs_finite():
    for I in (30.0, 35.0):
        rp, rm = d6.fixed_points(I)
        assert np.isfinite(rp) and np.isfinite(d6.relaxation_rate(I))
    t, v, _ = d7.sim_ml(100.0, T=60.0)
    assert np.all(np.isfinite(v))


def test_deterministic_reproducibility():
    t1, v1, _ = d7.sim_fhn(0.5, T=30.0)
    t2, v2, _ = d7.sim_fhn(0.5, T=30.0)
    assert np.array_equal(v1, v2)


def test_invalid_domain_handling():
    # H antiderivative NaN where discriminant negative (no real fixed points).
    assert np.isnan(d6.H_antideriv(10.0, 300.0))
    # FHN/ML fixed-point solvers return finite values at valid params.
    xf, _ = d7.fhn_fixed_eigs(0.0)
    assert np.all(np.isfinite(xf))