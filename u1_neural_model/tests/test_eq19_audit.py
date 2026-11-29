"""Lightweight guards for the Eq. 19 audit (no heavy HH sweeps)."""
import numpy as np

from eq19_fitting_audit import (
    reconstruct,
    refit,
    solve_s_from_radius_both,
    choose_branch,
    phase_quantities,
    load_phase_fit_table,
    TABLE,
)


def test_both_roots_returned_and_branch_selected():
    s_hi, s_lo = solve_s_from_radius_both(47.115)
    assert s_hi > s_lo
    s_sel, branch = choose_branch(s_hi, s_lo, reference_s=10.0)
    assert branch in ("upper", "lower")
    assert s_sel in (s_hi, s_lo)


def test_frozen7_residuals_finite_and_branch_stable():
    fits = load_phase_fit_table(TABLE)
    recs = reconstruct([f.current_uA_cm2 for f in fits], [f.hh_radius_mv for f in fits])
    assert all(np.isfinite(r["dist"]) for r in recs)
    assert all(r["branch"] == recs[0]["branch"] for r in recs)  # no hidden switch
    coeff, rmse, r2 = refit(recs)
    assert np.isfinite(rmse) and r2 > 0.99
    assert len(coeff) == 3


def test_phase_layer_gated_outside_calibration():
    fits = load_phase_fit_table(TABLE)
    assert phase_quantities(fits, 5.0) is None
    assert phase_quantities(fits, 200.0) is None
    inside = phase_quantities(fits, 26.28)
    assert inside is not None and np.isfinite(inside[0])