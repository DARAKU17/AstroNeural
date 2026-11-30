"""Tests for D14 multi-branch coupling, local-to-global, reduction audit.

Read-only behavioural checks with tolerances (illustrative model, not fitted):
coupling-matrix scaling, local-to-global additivity (weak coupling) and its
growth with coupling, reduction-error growth with electrotonic length, D12/D13
frozen dependencies, and rest conservation.
"""
from __future__ import annotations

import numpy as np

import d12_cable_foundations as d12
import d13_branch_nonlinearity as d13
import d14_branch_coupling as d14


def test_d12_d13_frozen_dependencies():
    p = d12.CableParams()
    assert abs(p.lam * 1e4 - 500.0) < 1e-6
    assert abs(p.tau * 1e3 - 10.0) < 1e-6
    # D13 synapse constants reused verbatim
    assert d14.NMDA is d13.NMDA and d14.AMPA is d13.AMPA
    assert d14.V_REST == d13.V_REST


def test_no_input_stays_at_rest():
    mb = d14.MultiBranch(m=3)
    t = np.arange(0.0, 0.120, 5e-5)
    y = d14.simulate_multi(mb, [], t, g_c=[1e-9] * 3)
    assert float(np.max(y[mb.m * mb.n]) - d14.V_REST) < 1e-9


def test_coupling_matrix_scales_as_gc_squared():
    p = d12.CableParams()
    mb = d14.MultiBranch(m=3)
    _dx, _x, _g_ax, g_m, _c = mb.conductances()
    g_soma = g_m * 10.0
    G = d14.coupling_matrix([2e-9, 2e-9, 2e-9], g_soma)
    expected_off = (2e-9 * 2e-9) / g_soma
    assert abs(G[0, 1] - expected_off) / expected_off < 1e-9   # g_c^2/g_soma
    assert np.allclose(G, G.T)                                  # symmetric
    # off-diagonal grows with g_c
    G_small = d14.coupling_matrix([1e-9] * 3, g_soma)
    assert G[0, 1] > G_small[0, 1]


def test_local_to_global_additive_weak_coupling():
    """At weak coupling C ~ 0 (additive); C grows with coupling."""
    mb = d14.MultiBranch(m=3)
    t = np.arange(0.0, 0.120, 5e-5)
    syn = [(b, mb.n // 2, d14.NMDA, 0.0) for b in range(3)]
    Yg_w, _Yi_w, C_w = d14.local_to_global(mb, syn, t, [1e-10] * 3)
    Yg_s, _Yi_s, C_s = d14.local_to_global(mb, syn, t, [1e-8] * 3)
    assert abs(C_w) / Yg_w < 1e-2          # ~additive at weak coupling
    assert C_s > C_w                        # interaction grows with coupling
    assert Yg_s > 0.0 and Yg_w > 0.0


def test_reduction_error_grows_with_length():
    """Single-compartment reduction error increases with L/lambda."""
    p = d12.CableParams()
    t = np.arange(0.0, 0.120, 5e-5)
    errs = {}
    for L_um in (100.0, 1000.0):
        mb = d14.MultiBranch(m=1, n=20, L_um=L_um)
        g_c = [1e-9]
        syn = [(0, mb.n // 2, d14.NMDA, 0.0)]
        yf = d14.simulate_multi(mb, syn, t, g_c)
        yr = d14.reduction_single_compartment(mb, syn, t, g_c)
        Yf = d14.somatic_amp(yf, mb)
        Yr = float(np.max(yr[1]) - d14.V_REST)
        errs[L_um] = abs(Yf - Yr) / abs(Yf)
    assert errs[100.0] < 1e-2               # compact: accurate
    assert errs[1000.0] > 1e-1              # extended: inaccurate
    assert errs[1000.0] > errs[100.0]       # grows with length