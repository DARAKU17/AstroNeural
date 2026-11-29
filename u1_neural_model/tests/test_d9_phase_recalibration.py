"""Guards for D9 phase-only recalibration (fast; no heavy HH/oracle sims)."""
import numpy as np
import pytest

import d9_phase_recalibration as d9
from u1_neuron import U1Parameters, angular_velocity, radial_fixed_points
from hh_phase_fit import interpolate_phase_fit


def test_frozen_params_unchanged():
    P = d9.PARAMS
    assert abs(P.A - (-7.103021384112289e-04)) < 1e-15
    assert P.p1_mv == 53.0632 and P.p2_mv == 26.5316
    assert P.phase_amplitude_scale_mv == 53.0632


def test_fourier_design_conditioning_orthogonal():
    # Fourier basis is orthogonal on a uniform grid -> cond ~ sqrt(2) for both.
    c2 = d9.fourier_design_cond(2)
    c7 = d9.fourier_design_cond(7)
    assert abs(c2 - 1.4148) < 1e-2
    assert abs(c7 - c2) < 1e-4  # order does not change the (orthogonal) design


def test_truncate_fit_reduces_order():
    f7 = interpolate_phase_fit(d9.TABLE, 30.0)
    f2 = d9.truncate_fit(f7, 2)
    assert f7.order == 7 and f2.order == 2
    assert f2.cosine_coefficients == f7.cosine_coefficients[:2]
    assert f2.sine_coefficients == f7.sine_coefficients[:2]


def test_candidate_models_present_and_orders():
    models = d9.candidate_models(30.0)
    assert set(models) == {"P", "H7", "H2"}
    assert models["P"].order == 2
    assert models["H7"].order == 7
    assert models["H2"].order == 2


def test_published_omega_matches_core():
    I, r = 30.0, radial_fixed_points(30.0, d9.PARAMS)["stable_cycle"]
    m = d9.PublishedPhase()
    phi = np.linspace(0.0, 2.0 * np.pi, 50)
    got = m.omega(phi, r, I)
    ref = angular_velocity(phi, r, I, d9.PARAMS, max_order=2)
    assert np.allclose(got, ref)
    # scalar path returns a scalar
    assert np.isscalar(m.omega(0.3, r, I)) or np.ndim(m.omega(0.3, r, I)) == 0


def test_hh_omega_matches_fit():
    f7 = interpolate_phase_fit(d9.TABLE, 30.0)
    m = d9.HHCalibratedPhase(f7, 7)
    phi = np.linspace(0.0, 2.0 * np.pi, 50)
    r = f7.hh_radius_mv
    assert np.allclose(m.omega(phi, r, 30.0), f7.angular_velocity(phi, r))


def test_radial_bitwise_and_ptp_identical_short():
    # Short run with enough cycles that ptp(V)=2 r+ is attained by every candidate.
    I = 30.0
    saved = d9.TRANSIENT
    d9.TRANSIENT = 20.0  # short window: keep post-transient non-empty for a 60 ms run
    try:
        r_ss = radial_fixed_points(I, d9.PARAMS)["stable_cycle"]
        r_sol, t_eval = d9.radial_solution(I, r0=0.4 * r_ss, duration=60.0, dt=0.02)
        models = d9.candidate_models(I)
        r_ref, ptp_ref = None, None
        for name, model in models.items():
            r, phi, V = d9.simulate_phase(model, I, r_sol, t_eval)
            assert np.all(np.isfinite(V))
            if r_ref is None:
                r_ref, ptp_ref = r, d9.ptp(V, t_eval)
            else:
                # radial r(t) is the bit-for-bit guarantee (shared r_sol object)
                assert np.array_equal(r, r_ref)
                # ptp(V)=2 r+ in the continuum; finite sampling differs ~1e-3
                assert abs(d9.ptp(V, t_eval) - ptp_ref) < 0.05
        # amplitude envelope set purely by the frozen radial fixed point
        assert abs(ptp_ref - 2.0 * r_ss) < 0.5
    finally:
        d9.TRANSIENT = saved


def test_simulate_phase_grid_and_finite():
    I = 30.0
    r_sol, t_eval = d9.radial_solution(I, duration=40.0, dt=0.02)
    m = d9.candidate_models(I)["H7"]
    r, phi, V = d9.simulate_phase(m, I, r_sol, t_eval)
    assert V.size == t_eval.size
    assert np.all(np.isfinite(V)) and np.all(np.isfinite(phi))


def test_empirical_rate_and_nrmse_synthetic():
    t = np.arange(0, 200, 0.01)
    V = 50.0 * np.sin(2 * np.pi * 0.1 * t)  # 100 Hz
    assert abs(d9.empirical_rate(V, t) - 100.0) < 1.0
    # identical waveforms -> zero nRMSE
    assert d9.waveform_nrmse(V, V, t) < 1e-12
    assert d9.ptp(V, t) > 0.0


def test_analytic_rate_positive_for_published():
    r = radial_fixed_points(30.0, d9.PARAMS)["stable_cycle"]
    rate = d9.analytic_rate(d9.PublishedPhase(), 30.0)
    assert np.isfinite(rate) and rate > 0.0


def test_out_of_range_interpolation_raises():
    with pytest.raises(ValueError):
        d9.candidate_models(100.0)  # outside [15, 46.3]