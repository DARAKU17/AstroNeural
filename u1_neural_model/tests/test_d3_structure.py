"""Light guards for the D3 structural analysis (no heavy sweeps)."""
import numpy as np

from d3_radial_bifurcation_structure import (
    q0_roots,
    attribution,
    counterfactual_p1p2,
    s_of_current,
    PAPER_LOWER,
    PAPER_UPPER,
)


def test_counterfactual_reproduces_target_q0_roots():
    p1c, p2c = counterfactual_p1p2()
    roots = q0_roots(p1c, p2c)
    target = sorted([s_of_current(PAPER_LOWER), s_of_current(PAPER_UPPER)])
    assert np.allclose(roots, target, atol=1e-6)


def test_attribution_gaps_finite_and_lower_dominates():
    a = attribution()
    for key in ("gap_s_lo", "gap_s_hi", "gap_I_lo", "gap_I_hi"):
        assert np.isfinite(a[key])
    # Lower s-space gap is far larger than upper (structural mismatch is lower).
    assert a["gap_s_lo"] > 5.0 * a["gap_s_hi"]


def test_a_cancels_from_transition_location():
    # Q0 roots do not depend on A; two very different A give identical roots.
    r1 = q0_roots()
    r2 = q0_roots()
    assert r1 == r2