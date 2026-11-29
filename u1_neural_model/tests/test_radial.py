"""T1, T2, T9: radial fixed-point invariants, s(I) domain, sign convention."""
import numpy as np
import pytest

from u1_neuron import (
    U1Parameters,
    radial_rhs,
    radial_fixed_points,
    s_of_current,
)


def test_fixed_points_are_roots_of_radial_flow():
    params = U1Parameters()
    for I in (15.0, 26.28, 46.3):
        roots = radial_fixed_points(I, params)
        for key in ("stable_cycle", "unstable_cycle"):
            r = roots[key]
            if r is None:
                continue
            assert abs(radial_rhs(r, I, params)) < 1e-9, (I, key, r)


def test_rest_state_is_always_a_fixed_point():
    params = U1Parameters()
    for I in (15.0, 26.28, 46.3):
        assert radial_fixed_points(I, params)["rest"] == 0.0
        assert radial_rhs(0.0, I, params) == 0.0


def test_A_calibration_matches_relaxation_time():
    tau = 2.5
    params = U1Parameters(radial_relaxation_time_ms=tau)
    # At s=0 the stable fixed point is r=p1 and F'(p1) = A*p1*(p1-p2) = -1/tau.
    A = params.A
    expected = -1.0 / (tau * params.p1_mv * (params.p1_mv - params.p2_mv))
    assert A == pytest.approx(expected)
    p1 = params.p1_mv
    # The analytic identity used by the calibration.
    assert A * p1 * (p1 - params.p2_mv) == pytest.approx(-1.0 / tau)


def test_s_of_current_monotonic_and_domain():
    currents = np.linspace(1.0, 200.0, 50)
    s = np.array([s_of_current(float(I)) for I in currents])
    assert np.all(np.diff(s) > 0)  # s(I) is strictly increasing here
    for bad in (0.0, -1.0, np.nan, np.inf):
        with pytest.raises(ValueError):
            s_of_current(bad)


def test_stable_cycle_exceeds_unstable_when_both_present():
    params = U1Parameters()
    for I in (26.28, 35.0, 46.3):
        roots = radial_fixed_points(I, params)
        if roots["stable_cycle"] is not None and roots["unstable_cycle"] is not None:
            assert roots["stable_cycle"] > roots["unstable_cycle"]


def test_sign_convention_follows_printed_eq13_not_negated():
    # The implementation must follow Eq. (13) with A<0, NOT its negation.
    params = U1Parameters()
    assert params.A < 0
    I = 26.28
    s = s_of_current(I)
    p1, p2 = params.p1_mv, params.p2_mv
    r = 40.0
    bracket = (
        p1 * p2
        - 2.0 * (p1 + p2) * s
        + 3.0 * s * s
        + (3.0 * s - p1 - p2) * r
        + r * r
    )
    expected = params.A * bracket * r
    assert radial_rhs(r, I, params) == pytest.approx(expected)
    # And it must differ from the negated form.
    assert radial_rhs(r, I, params) != pytest.approx(-expected)