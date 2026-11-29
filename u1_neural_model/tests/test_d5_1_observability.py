"""Guards for D5.1 waveform observability / scaling-aware identifiability."""
import numpy as np
import pytest

import d5_1_waveform_observability as d51
import d5_parameter_identifiability as d5


def test_phase_jacobian_ranks():
    _th, _r, J_rate, J_speed, J_wave = d51.phase_jacobians(d51.I0)
    assert J_rate.shape == (1, 5)
    assert np.linalg.matrix_rank(J_rate) == 1
    assert J_speed.shape[1] == 5
    assert np.linalg.matrix_rank(J_speed) == 5
    assert np.linalg.matrix_rank(J_wave) == 5


def test_phase_speed_well_conditioned_waveform_not():
    _th, _r, _Jr, J_speed, J_wave = d51.phase_jacobians(d51.I0)
    cond_speed = np.linalg.cond(J_speed)
    cond_wave = np.linalg.cond(J_wave)
    assert cond_speed < 10.0            # phase-speed is well-conditioned
    assert cond_wave > 1e4              # waveform is ill-conditioned (not claimed)


def test_rate_only_indistinguishable_but_phase_speed_sees_it():
    pair = d51.rate_indistinguishable_pair(d51.I0)
    # A visible phase-speed change ...
    assert pair["phase_speed_rms_change"] > 1e-3
    # ... with a negligible rate change (practical indistinguishability).
    assert pair["rel_rate_change"] < 1e-3
    assert np.all(np.isfinite(pair["theta2"]))


def test_phase_speed_map_injective():
    inj = d51.phase_speed_injective(d51.I0)
    assert inj["rank"] == 5
    assert inj["min_sigma"] > 0.0


def test_radial_jacobian_rank_invariant_under_scaling():
    _base, J_raw, J_norm = d51.radial_jacobians()
    assert np.linalg.matrix_rank(J_raw) == 2
    assert np.linalg.matrix_rank(J_norm) == 2
    # Rank stays 2 under every column rescaling; condition number varies.
    conds = [row["cond"] for row in d51.scaling_sensitivity()]
    assert all(np.isfinite(c) and c > 0 for c in conds)
    assert max(conds) / min(conds) > 10.0   # numeric cond is scale-dependent


def test_radial_identity_exact():
    combos = d5.identifiable_combinations_check()
    assert combos["abs_diff"] < 1e-12


def test_all_outputs_finite():
    _th, _r, J_rate, J_speed, J_wave = d51.phase_jacobians(d51.I0)
    for J in (J_rate, J_speed, J_wave):
        assert np.all(np.isfinite(J))
    _b, J_raw, J_norm = d51.radial_jacobians()
    assert np.all(np.isfinite(J_raw)) and np.all(np.isfinite(J_norm))


def test_deterministic_reproducibility():
    a = d51.phase_speed_obs(d51.theta0(), 46.7884, d51.SCALE)
    b = d51.phase_speed_obs(d51.theta0(), 46.7884, d51.SCALE)
    assert np.array_equal(a, b)
    p1 = d51.rate_indistinguishable_pair(d51.I0)
    p2 = d51.rate_indistinguishable_pair(d51.I0)
    assert p1["rel_rate_change"] == p2["rel_rate_change"]


def test_waveform_uses_existing_convention_scale():
    # scale = p1 is preserved (not removed); rho = r/scale.
    assert d51.SCALE == d51.P1
    th = d51.theta0()
    r = 46.7884
    # omega offset must survive: constant part equals omega.
    sp = d51.phase_speed_obs(th, r, d51.SCALE)
    assert abs(np.mean(sp) - th[0]) < 1.0  # mean near omega (bounded modulation)