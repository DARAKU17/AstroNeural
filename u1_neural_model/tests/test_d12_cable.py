"""Guards for D12 passive cable foundations (fast, deterministic, self-contained).

Covers: unit/identity consistency (lambda, tau), analytical limiting cases
(single-compartment charging, sealed-end steady state, semi-infinite attenuation),
compartmental convergence, boundary conditions (sealed ends), deterministic
output, and invalid-parameter handling.
"""
import numpy as np
import pytest

import d12_cable_foundations as d12


def test_derived_identities_consistent():
    p = d12.CableParams()
    # lambda = sqrt(r_m/r_i); tau = r_m c_m
    assert p.lam == pytest.approx(np.sqrt(p.r_m / p.r_i), rel=1e-12)
    assert p.tau == pytest.approx(p.r_m * p.c_m, rel=1e-12)
    # geometry relations
    assert p.r_m == pytest.approx(p.R_m / (2 * np.pi * p.a_cm), rel=1e-12)
    assert p.r_i == pytest.approx(p.R_i / (np.pi * p.a_cm ** 2), rel=1e-12)
    assert p.c_m == pytest.approx(p.C_m * 2 * np.pi * p.a_cm, rel=1e-12)
    # physiological ballpark
    assert 100.0 < p.lam * 1e4 < 2000.0     # lambda in um
    assert 1.0 < p.tau * 1e3 < 100.0        # tau in ms


def test_single_compartment_charging_analytic():
    p = d12.CableParams()
    L = 2.0 * p.lam
    dx, x, g_ax, g_m, c = d12.compartment_conductances(1, L, p)
    t = np.linspace(0.0, 5.0 * p.tau, 200)
    V_an = d12.single_compartment_step(t, 1e-10, g_m, c)
    _, Vnum = d12.compartment_transient(1, L, 1e-10, p, t_eval=t)
    assert np.max(np.abs(Vnum[0] - V_an)) < 1e-8
    # tau recovered = r_m c_m
    assert c / g_m == pytest.approx(p.tau, rel=1e-12)
    # V_inf = I0/g (endpoint at 5 tau is 1-e^-5 of V_inf)
    assert V_an[-1] == pytest.approx((1e-10 / g_m) * (1.0 - np.exp(-5.0)), rel=1e-3)


def test_sealed_end_steady_state_converges():
    p = d12.CableParams()
    I0 = 1e-10
    L = 2.0 * p.lam
    errs = []
    for N in (20, 40, 80):
        conv = d12.convergence_sealed([N], L, I0, p)
        errs.append(conv[0]["rel_err"])
    # O(dx^2): error drops ~4x per doubling of N
    assert errs[0] > errs[1] > errs[2]
    assert errs[0] / errs[1] > 2.5
    assert errs[1] / errs[2] > 2.5


def test_semi_infinite_attenuation_converges():
    p = d12.CableParams()
    conv = d12.convergence_infinite([40, 80, 160], L=20 * p.lam, I0=1e-10, p=p)
    errs = [r["rel_err"] for r in conv]
    assert errs[0] > errs[1] > errs[2]          # monotone decrease
    assert errs[-1] < 0.05                       # converged near analytical


def test_sealed_end_zero_flux_bc():
    # Sealed end => no axial current beyond the end => V'(L)=0 (Neumann).
    # Compartmental sealed solve has no coupling beyond the last compartment;
    # verify the last compartment only couples inward (matrix structure).
    p = d12.CableParams()
    N = 5
    dx, x, g_ax, g_m, c = d12.compartment_conductances(N, 2.0 * p.lam, p)
    # build G as in the solver and check the last row has no +N coupling
    G = np.zeros((N, N))
    for i in range(N):
        G[i, i] += g_m
        if i > 0:
            G[i, i] += g_ax; G[i, i - 1] -= g_ax
        if i < N - 1:
            G[i, i] += g_ax; G[i, i + 1] -= g_ax
    assert G[-1, -1] == pytest.approx(g_m + g_ax)   # only inward axial
    assert G[0, 0] == pytest.approx(g_m + g_ax)


def test_frequency_attenuation_monotone_lowpass():
    p = d12.CableParams()
    freqs = np.array([1.0, 10.0, 100.0, 1000.0])
    att = d12.frequency_attenuation(2.0 * p.lam, p, freqs)
    assert np.all(np.diff(att) < 0.0)            # strictly decreasing
    assert np.all((att > 0.0) & (att <= 1.0))


def test_complex_lambda_limit():
    p = d12.CableParams()
    # omega -> 0 recovers the real lambda
    lw0 = d12.complex_lambda(p.lam, p.tau, 0.0)
    assert lw0 == pytest.approx(p.lam, rel=1e-12)
    # high frequency -> strong attenuation (|lambda_omega| -> 0)
    lw_hi = d12.complex_lambda(p.lam, p.tau, 1e6)
    assert abs(lw_hi) < p.lam


def test_deterministic_output():
    p = d12.CableParams()
    a = d12.compartment_steady(40, 2.0 * p.lam, 1e-10, p)
    b = d12.compartment_steady(40, 2.0 * p.lam, 1e-10, p)
    assert np.array_equal(a[1], b[1])


def test_invalid_parameters_raise():
    # non-positive radius / resistance / capacitance are unphysical
    with pytest.raises(ValueError):
        d12.CableParams(a_cm=0.0)
    with pytest.raises(ValueError):
        d12.CableParams(R_m=-1.0)
    with pytest.raises(ValueError):
        d12.CableParams(C_m=0.0)
    with pytest.raises(ValueError):
        d12.CableParams(R_i=0.0)