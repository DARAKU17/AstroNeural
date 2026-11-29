"""Light guards for D4 regularity / normal-form / local-equivalence analysis."""
import numpy as np

from d4_regularity_normal_form import (
    decomp_residual,
    regularity_check,
    poly_removal_residual,
    c1_removal,
)


def test_decomposition_is_exact_to_machine_precision():
    assert decomp_residual() < 1e-12


def test_field_is_c1_but_not_c2():
    reg = regularity_check()
    # First order continuous (Jacobian -> L): small deviation.
    assert reg["first_order_max_dev"] < 1e-3
    # Second order direction-dependent: not C^2.
    assert reg["second_order_diff"] > 1e-2


def test_polynomial_t2_cannot_cancel_nonsmooth_term():
    # |z|z is orthogonal to homogeneous quadratics.
    assert poly_removal_residual() > 0.99


def test_only_real_cancellation_removes_ww_term():
    c_correct, alphas = c1_removal()
    # Correct choice is real: c = A b / Re(L).
    assert abs(c_correct.imag) < 1e-12
    # Its residual is orders of magnitude smaller than every other choice.
    assert abs(alphas["c=Ab/ReL"]) < 1e-3
    for name in ("c=0", "c=-Ab/L", "c=+Ab/L"):
        assert abs(alphas[name]) > 1e-2