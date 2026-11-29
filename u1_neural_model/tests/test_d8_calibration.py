"""Guards for D8 matched-calibration harness (fast; no full calibration)."""
import numpy as np
import pytest
from scipy.optimize import least_squares

import d8_matched_calibration as d8


def test_obs_rate_ptp():
    t = np.arange(0, 100, 0.05)
    V = 50.0 * np.sin(2 * np.pi * 0.1 * t)   # 100 Hz (t in ms -> 0.1/ms)
    r, p = d8.obs(V)
    assert p > 0.0
    assert r > 0.0


def test_residual_finite_and_length():
    m = d8.MODELS["FHN"]
    r = d8.residual(m["x0"], m, d8.TRAIN)
    assert np.all(np.isfinite(r))
    per = len(d8.hh_ref(d8.TRAIN[0])[d8.POST][::d8.FIT_STRIDE]) + 2
    assert r.size == per * len(d8.TRAIN)


def test_invalid_params_return_none():
    # U(1) requires A<0 and p1>p2>0.
    assert d8.sim_u1([1.0, 53.0, 26.0, 0.0], 30.0) is None      # A>0
    assert d8.sim_u1([-7e-4, 20.0, 30.0, 0.0], 30.0) is None    # p1<p2


def test_sims_finite_on_grid():
    for name in ("FHN", "Morris-Lecar"):
        m = d8.MODELS[name]
        V = m["sim"](m["x0"], 30.0)
        assert V is not None and np.all(np.isfinite(V))
        assert V.size == d8.T_GRID.size
    # AdEx nominal params are known to explode -> must return None, not crash.
    V = d8.MODELS["AdEx"]["sim"](d8.MODELS["AdEx"]["x0"], 30.0)
    assert V is None or np.all(np.isfinite(V))


def test_determinism():
    m = d8.MODELS["Morris-Lecar"]
    a = m["sim"](m["x0"], 30.0)
    b = m["sim"](m["x0"], 30.0)
    assert np.array_equal(a, b)


def test_bounds_enforced():
    m = d8.MODELS["FHN"]
    lb, ub = np.array(m["lb"]), np.array(m["ub"])
    sol = least_squares(d8.residual, m["x0"], args=(m, d8.TRAIN),
                        bounds=(lb, ub), method="trf", max_nfev=2)
    assert np.all(sol.x >= lb - 1e-9) and np.all(sol.x <= ub + 1e-9)


def test_complexity_formula():
    n, k, rss = 100, 4, 2.0
    aic = n * np.log(rss / n) + 2 * k
    bic = n * np.log(rss / n) + k * np.log(n)
    assert np.isfinite(aic) and np.isfinite(bic)
    assert bic > aic  # BIC penalty k*ln(n) exceeds AIC's 2k for these n,k