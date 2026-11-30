"""Guards for D10 phase generalisation (fast; no heavy HH/oracle sims).

Covers: Fourier identities, coefficient interpolation, phase wrapping, invalid
angular velocities, radial invariance, deterministic execution.
"""
import numpy as np
import pytest

import d10_phase_generalisation as d10
from u1_neuron import U1Parameters, radial_fixed_points
from hh_phase_fit import load_phase_fit_table, interpolate_phase_fit


def test_frozen_params_unchanged():
    P = d10.PARAMS
    assert abs(P.A - (-7.103021384112289e-04)) < 1e-15
    assert P.p1_mv == 53.0632 and P.p2_mv == 26.5316
    assert P.phase_amplitude_scale_mv == 53.0632


def test_current_sets_disjoint():
    calib = set(d10.CALIB); d9 = set(d10.D9_HELDOUT); new = set(d10.NEW_HELDOUT)
    assert calib.isdisjoint(d9)
    assert calib.isdisjoint(new)
    assert d9.isdisjoint(new)
    assert all(15.0 <= I <= 46.3 for I in new)


def test_fourier_identity_constant_and_orthogonality():
    # single-harmonic reconstruction: direct sum matches fit.angular_velocity
    I = 30.0
    fit = interpolate_phase_fit(d10.TABLE, I)
    grid = np.linspace(0.0, 2.0 * np.pi, 512)
    r = (fit.phase_reference_radius_mv if fit.phase_reference_radius_mv is not None
         else fit.hh_radius_mv)   # rho = r/reference = 1
    direct = fit.angular_velocity(grid, r)
    # manual Fourier sum at rho=1
    om = np.full_like(grid, fit.omega_per_ms)
    for n, (a, b) in enumerate(zip(fit.cosine_coefficients, fit.sine_coefficients), 1):
        om = om + a * np.cos(n * grid) + b * np.sin(n * grid)
    assert np.allclose(direct, om)


def test_truncation_changes_order_and_rate():
    I = 30.0
    rates = {}
    for N in (1, 2, 6, 7):
        m = d10.make_candidate(I, N)
        assert len(m.fit.cosine_coefficients) == N
        rates[N] = d10.analytic_rate(m, I)
    # lower orders must differ from N=7 (order matters)
    assert abs(rates[1] - rates[7]) > 1.0
    assert rates[7] > 0


def test_invalid_angular_velocity_detected():
    # N=3 at I=30 has negative min Omega (no winding) -> analytic rate inf/nan.
    m = d10.make_candidate(30.0, 3)
    assert d10.min_omega(m, 30.0) < 0.0
    r = d10.analytic_rate(m, 30.0)
    assert not np.isfinite(r) or r <= 0


def test_interpolation_linear_vs_pchip_differ():
    # linear and PCHIP must differ (the key D10 finding) at a mid current.
    I = 33.0
    pchip = interpolate_phase_fit(d10.TABLE, I).omega_per_ms
    lin = d10._interp_linear(d10.TABLE, I).omega_per_ms
    assert abs(pchip - lin) > 1e-6


def test_amp_angle_interpolation_finite_and_order():
    I = 33.0
    f = d10._interp_amp_angle(d10.TABLE, I)
    assert len(f.cosine_coefficients) == 7
    assert np.isfinite(f.omega_per_ms)
    assert all(np.isfinite(x) for x in f.cosine_coefficients + f.sine_coefficients)


def test_phase_wrapping_no_2pi_discontinuity():
    # Cartesian coefficients vary smoothly (no 2*pi jumps) across adjacent nodes.
    fits = sorted(d10.TABLE, key=lambda f: f.current_uA_cm2)
    for a, b in zip(fits[:-1], fits[1:]):
        for n in range(7):
            da = abs(a.cosine_coefficients[n] - b.cosine_coefficients[n])
            assert da < 1.0  # no wrap-scale jump in Cartesian space


def test_radial_invariance_bitwise():
    I = 30.0
    r_ss = d10.r_plus(I)
    r_sol, t_eval = d10.radial_solution(I, r0=0.4 * r_ss, duration=40.0, dt=0.05)
    r_ref = None
    for N in range(1, 8):
        m = d10.make_candidate(I, N)
        r, phi, V = d10.simulate_phase(m, I, r_sol, t_eval)
        if r_ref is None:
            r_ref = r
        else:
            assert np.array_equal(r, r_ref)


def test_deterministic_execution():
    I = 30.0
    r_sol, t_eval = d10.radial_solution(I, duration=40.0, dt=0.05)
    m = d10.make_candidate(I, 7)
    a = d10.simulate_phase(m, I, r_sol, t_eval)
    b = d10.simulate_phase(m, I, r_sol, t_eval)
    assert np.array_equal(a[1], b[1]) and np.array_equal(a[2], b[2])


def test_out_of_range_interpolation_raises():
    with pytest.raises(ValueError):
        d10.make_candidate(10.0, 7)
    with pytest.raises(ValueError):
        d10.make_candidate(50.0, 7)