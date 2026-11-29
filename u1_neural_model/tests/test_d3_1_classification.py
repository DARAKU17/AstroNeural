"""Light guards for D3.1 complex-system classification."""
import numpy as np

from d3_1_complex_bifurcation_classification import (
    hopf_crossings,
    smoothness_report,
    normal_form_report,
    Q0,
)


def test_hopf_crossings_have_nonzero_omega_and_transversality():
    rows = hopf_crossings()
    assert len(rows) == 2
    for r in rows:
        assert abs(r["Re_at_star"]) < 1e-9
        assert r["omega"] != 0.0
        assert abs(r["dRe_ds"]) > 0.0


def test_field_not_c1_at_origin():
    for row in smoothness_report():
        assert row["C1_at_origin"] is False
        assert row["b"] != 0.0


def test_lower_hard_upper_soft():
    normal = normal_form_report()
    lower = min(normal, key=lambda r: r["s_star"])
    upper = max(normal, key=lambda r: r["s_star"])
    assert lower["r_plus"] > 0.0   # hard
    assert upper["r_plus"] <= 0.0  # soft


def test_q0_roots_match_crossings():
    roots = sorted(float(x) for x in np.roots([3.0, -2.0 * (53.0632 + 26.5316), 53.0632 * 26.5316]))
    got = sorted(r["s_star"] for r in hopf_crossings())
    assert np.allclose(roots, got, atol=1e-6)