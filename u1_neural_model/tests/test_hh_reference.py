"""T5: HH reference equilibrium residual and basic sanity."""
import numpy as np
import pytest

from hh_reference import (
    equilibrium_state,
    gate_rates,
    ionic_current,
    simulate_hh,
    steady_gates,
)


def test_equilibrium_residual_small():
    for I in (9.78, 15.0, 26.28, 46.3):
        y0 = equilibrium_state(I)
        v, m, h, n = y0
        residual = I - ionic_current(v, m, h, n)
        assert abs(residual) < 1e-6, (I, residual)


def test_equilibrium_gates_match_steady_state():
    I = 26.28
    v, m, h, n = equilibrium_state(I)
    sm, sh, sn = steady_gates(v)
    assert m == pytest.approx(sm)
    assert h == pytest.approx(sh)
    assert n == pytest.approx(sn)


def test_gate_rates_positive():
    for v in (-80.0, -40.0, 0.0, 40.0):
        am, bm, ah, bh, an, bn = gate_rates(v)
        for rate in (am, bm, ah, bh, an, bn):
            assert rate > 0.0


def test_simulate_hh_fires_at_suprathreshold_current():
    res = simulate_hh(26.28, duration_ms=300.0, dt_ms=0.02, transient_ms=100.0)
    assert res["rate_hz"] is not None and res["rate_hz"] > 0
    assert res["voltage_max_mv_after_transient"] > 0.0