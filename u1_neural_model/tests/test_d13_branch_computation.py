"""Tests for D13 branch-level nonlinear computation (read-only).

Qualitative/behavioural checks with tolerances (the model is illustrative, not
fitted): sign contrast AMPA<sub>NMDA, coincidence decay, threshold growth +
saturation, coupling-monotonic independence, D12 frozen dependency, and
rest-conservation with no input.
"""
from __future__ import annotations

import numpy as np
import pytest

import d12_cable_foundations as d12
import d13_branch_nonlinearity as d13


def test_d12_frozen_dependency_unchanged():
    """D12 cable constants must be intact (frozen dependency)."""
    p = d12.CableParams()
    assert abs(p.lam * 1e4 - 500.0) < 1e-6      # lambda = 500 um
    assert abs(p.tau * 1e3 - 10.0) < 1e-6       # tau = 10 ms
    # D12 compartmental conductances are reused verbatim by D13
    b = d13.Branch()
    _dx, _x, g_ax, g_m, c = b.conductances()
    assert g_ax > 0.0 and g_m > 0.0 and c > 0.0


def test_no_input_stays_at_rest():
    """With no synapses the branch remains at rest (zero EPSP amplitude)."""
    b = d13.Branch()
    t = np.arange(0.0, 0.120, 5e-5)
    V = d13.simulate_branch(b, [], t)
    amp = float(np.max(V[0]) - d13.V_REST)
    assert amp < 1e-9


def test_ampa_sublinear_nmda_supralinear():
    """Passive AMPA interaction is sublinear; active NMDA is supralinear."""
    b = d13.Branch()
    comp = b.n // 2
    n_ampa, _, _ = d13.experiment_pair(d13.AMPA, comp, comp, dt_s=0.0, branch=b)
    n_nmda, _, _ = d13.experiment_pair(d13.NMDA, comp, comp, dt_s=0.0, branch=b)
    assert n_ampa < 0.0            # shunting / sublinear
    assert n_nmda > 0.0            # regenerative / supralinear
    assert n_nmda > n_ampa         # sign contrast


def test_coincidence_window_decays():
    """NMDA interaction N decreases with input onset separation dt."""
    b = d13.Branch()
    comp = b.n // 2
    ns = [d13.experiment_pair(d13.NMDA, comp, comp, dt_s=dt * 1e-3, branch=b)[0]
          for dt in (0.0, 20.0, 100.0)]
    assert ns[0] > ns[1] > ns[2]   # monotonic decay with dt
    assert ns[0] > 0.0 and ns[2] < 0.0   # crosses zero (coincidence -> anti)


def test_threshold_growth_then_saturation():
    """NMDA N grows with strength then falls (driving-force saturation)."""
    b = d13.Branch()
    comp = b.n // 2
    ns = {gs: d13.experiment_pair(d13.NMDA, comp, comp, dt_s=0.0, branch=b,
                                  g_scale=gs)[0] for gs in (0.5, 1.0, 2.0, 4.0)}
    assert ns[0.5] < ns[1.0] < ns[2.0]     # growth
    assert ns[4.0] < ns[2.0]               # saturation / fall


def test_location_invariance_of_fractional_interaction():
    """Fractional N is ~location-invariant; absolute amplitude attenuates distally."""
    b = d13.Branch()
    n_prox, lin_prox, _ = d13.experiment_pair(d13.NMDA, 2, 2, dt_s=0.0, branch=b)
    n_dist, lin_dist, _ = d13.experiment_pair(d13.NMDA, b.n - 3, b.n - 3,
                                              dt_s=0.0, branch=b)
    assert abs(n_prox - n_dist) < 5e-3      # same local computation
    assert lin_prox > lin_dist              # distal attenuated


def test_coupling_independence_monotonic():
    """Two-branch interaction C_ij grows monotonically with coupling g_parent."""
    b = d13.Branch()
    t = np.arange(0.0, 0.120, 5e-5)
    syn = (b.n // 2, d13.NMDA, 0.0)
    cs = []
    for gp in (1e-12, 1e-10, 1e-8, 1e-7):
        _Yij, _Yi, _Yj, C = d13.two_branch_interaction(b, syn, syn, t, g_parent=gp)
        cs.append(C)
    assert all(cs[i] <= cs[i + 1] + 1e-12 for i in range(len(cs) - 1))  # non-decreasing
    assert cs[-1] > cs[0]                   # coupling increases interaction
    assert abs(cs[0]) < 1e-6                # ~independent at weakest coupling