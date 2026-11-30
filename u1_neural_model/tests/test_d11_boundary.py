"""Guards for D11 low-current boundary investigation (fast, deterministic).

Covers: domain validation, radial bistability structure, phase rotation vs
quiescence, branch selection, regression against frozen baselines, numerical
stability. No heavy HH/oracle sims except short reference checks.
"""
import numpy as np
import pytest

import d11_low_current_boundary as d11
from u1_neuron import (
    U1Parameters, radial_fixed_points, radial_rhs, angular_velocity,
    s_of_current, simulate as u1_simulate,
)


def test_frozen_params_unchanged():
    P = d11.PARAMS
    assert abs(P.A - (-7.103021384112289e-04)) < 1e-15
    assert P.p1_mv == 53.0632 and P.p2_mv == 26.5316
    assert P.phase_amplitude_scale_mv == 53.0632


def test_radial_bistable_at_low_current():
    # I=15: r=0 and r+ both stable, r- separates them.
    c = d11.classify_radial(15.0)
    assert c["rest_stable"] is True
    assert c["cycle_stable"] is True
    assert c["bistable"] is True
    assert c["r_unstable"] is not None and c["r_unstable"] > 0.0
    assert c["Fp0"] < 0.0 and c["Fpr"] < 0.0


def test_radial_no_onset_bifurcation_rplus_stable_everywhere():
    # r+ exists and is stable across the whole modelled domain (no birth/death).
    for I in (10.0, 15.0, 20.0, 30.0, 46.3):
        c = d11.classify_radial(I)
        assert c["r_stable"] is not None and c["r_stable"] > 0.0
        assert c["cycle_stable"] is True


def test_separatrix_leaves_domain_near_28p5():
    zc = d11.separatrix_zero_crossing()
    assert zc is not None
    assert 27.0 <= zc <= 30.0   # r- crosses 0 near I~28.5


def test_phase_rotational_at_zero_and_cycle():
    p = d11.phase_classify(15.0)
    assert p["rotational_r0"] is True       # Omega=omega>0 at r=0
    assert p["rotational_rp"] is True       # Omega>0 at r+
    assert p["V_amp_r0"] == 0.0             # but V=0 at r=0 (quiescence)
    assert p["V_amp_rp"] > 0.0


def test_quiescent_branch_recovers_rest():
    # Start below separatrix -> decays to r=0 with V=0 (quiescence reproduced).
    b = d11.branch_summary(15.0)
    assert b["quiesc_r_end"] == pytest.approx(0.0, abs=1e-6)
    assert b["quiesc_ptp"] == pytest.approx(0.0, abs=1e-6)


def test_firing_branch_stays_on_cycle():
    b = d11.branch_summary(20.0)
    assert b["fire_r_end"] > 0.0
    assert b["fire_ptp"] > 0.0


def test_domain_validation_s_of_current():
    # s(I) requires I>0 (frozen); the model is only defined for I>0.
    with pytest.raises(ValueError):
        s_of_current(0.0)
    with pytest.raises(ValueError):
        s_of_current(-1.0)
    assert np.isfinite(s_of_current(15.0))


def test_regression_frozen_h7_min_omega_positive():
    # Frozen H7 on the D10 grid: min Omega > 0 (D10 regression).
    rg = d11.regression_guard()
    assert len(rg) == len(d11.D10_HELDOUT)
    mo = np.array([r["min_omega"] for r in rg])
    assert np.all(mo > 0.0)
    assert mo.min() == pytest.approx(0.0714, abs=5e-3)   # D10 value


def test_numerical_stability_rk4_finite():
    # Radial integration is stable and finite across the low-current boundary.
    for I in (15.0, 16.0, 17.0):
        r0 = 0.5 * (radial_fixed_points(I, d11.PARAMS)["unstable_cycle"] or 1.0)
        res = u1_simulate(I, duration_ms=60.0, dt_ms=0.05, initial_r_mv=r0, params=d11.PARAMS)
        assert np.all(np.isfinite(res["r_mv"]))
        assert np.all(res["r_mv"] >= 0.0)


def test_candidate_remedies_not_adopted():
    # The investigation derives remedies but adopts none (frozen H7 preserved).
    remedies = d11.candidate_remedies()
    assert len(remedies) >= 4
    ids = {r["id"] for r in remedies}
    assert {"R1-phase-gating", "R2-radial-bifurcation", "R3-coupled", "R4-branch-selection"} <= ids
    # R4 (branch selection) is the only zero-parameter option.
    r4 = next(r for r in remedies if r["id"] == "R4-branch-selection")
    assert r4["params"].strip().startswith("0")


def test_deterministic_classify():
    a = d11.classify_radial(16.0)
    b = d11.classify_radial(16.0)
    assert a == b