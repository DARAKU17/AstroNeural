"""T3, T4: phase coefficient/velocity sanity and period consistency."""
import numpy as np
import pytest

from u1_neuron import (
    U1Parameters,
    phase_coefficients,
    angular_velocity,
    firing_period_ms,
    simulate,
    radial_fixed_points,
)


def test_phase_coefficients_finite_over_range():
    for I in (15.0, 26.28, 46.3):
        c = phase_coefficients(I)
        assert np.isfinite(c.omega_per_ms)
        assert np.isfinite(c.c1) and np.isfinite(c.c2)


def test_angular_velocity_shape_and_finiteness():
    params = U1Parameters()
    r = radial_fixed_points(26.28, params)["stable_cycle"]
    grid = np.linspace(0.0, 2.0 * np.pi, 257)
    for order in (1, 2):
        w = angular_velocity(grid, r, 26.28, params, max_order=order)
        assert w.shape == grid.shape
        assert np.all(np.isfinite(w))


def test_angular_velocity_rejects_unsupported_order():
    params = U1Parameters()
    with pytest.raises(ValueError):
        angular_velocity(0.0, 10.0, 26.28, params, max_order=3)


def test_firing_period_matches_simulated_period():
    params = U1Parameters()
    I = 26.28
    T = firing_period_ms(I, params=params)
    assert T > 0
    trace = simulate(I, duration_ms=5.0 * T, dt_ms=0.005, params=params)
    phi = np.unwrap(trace["phi_rad"])
    # Total unwrapped phase advance over the simulated span.
    total = phi[-1] - phi[0]
    T_sim = 5.0 * T * (2.0 * np.pi) / total
    assert T_sim == pytest.approx(T, rel=2e-3)


def test_simulate_rejects_bad_time_args():
    with pytest.raises(ValueError):
        simulate(26.28, duration_ms=0.0)
    with pytest.raises(ValueError):
        simulate(26.28, dt_ms=0.0)