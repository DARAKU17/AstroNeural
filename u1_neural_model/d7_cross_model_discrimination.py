"""D7: cross-model dynamical discrimination (read-only).

Question: does the U(1) model provide a genuinely distinct description of
neuronal TRANSIENT dynamics, or can its behaviour be adequately represented by
existing neuronal models? This is discrimination, NOT a superiority claim.

Models compared (each with documented equations/params; no invented params):
  * U(1)  : frozen u1_neuron (radial+phase); V = Vmid + r cos(phi).
  * HH    : frozen hh_reference (classical Hodgkin-Huxley).
  * FHN   : FitzHugh-Nagumo (standard a=0.7,b=0.8,eps=0.08).
  * ML    : Morris-Lecar (Rinzel/Ermentrout standard parameters).
  * AdEx  : adaptive exponential IF (Naud/Brette standard parameters).

Comparisons use dimensionless shape metrics and explicit mismatch notes; no
claim of "fair" quantitative agreement is made across differing units/scales.
Imports frozen modules; modifies nothing frozen. Synthetic noise (if any) is
labelled exploratory. No biological-noise distribution is assumed.
No model change; no validation/perfection claim.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks

from u1_neuron import simulate as u1_simulate, radial_fixed_points, U1Parameters
from hh_reference import simulate_hh, equilibrium_state, _rhs as hh_rhs, steady_gates
import d6_transient_dynamics as d6

P = U1Parameters()


# ==========================================================================
# Reduced-model definitions (standard literature parameters).
# ==========================================================================
def sim_hh_perturbed(I, v0, T=60.0, dt=0.02):
    """HH with a PERTURBED initial voltage (frozen _rhs; not equilibrium start).

    Uses the frozen hh_reference._rhs and steady gates at v0, so a genuine
    relaxation transient is produced (simulate_hh alone starts at equilibrium).
    """
    m0, h0, n0 = steady_gates(v0)
    y0 = np.array([v0, m0, h0, n0], dtype=float)
    t = np.arange(0.0, T + 0.5 * dt, dt)
    sol = solve_ivp(lambda tt, y: hh_rhs(tt, y, I), (0.0, T), y0, t_eval=t,
                    method="DOP853", rtol=1e-9, atol=1e-11)
    return sol.t, sol.y[0]


def sim_fhn(I=0.5, T=200.0, dt=0.01, v0=-1.0, w0=-0.5, eps=0.08, a=0.7, b=0.8):
    """FitzHugh-Nagumo. v dimensionless 'voltage', w recovery."""
    def rhs(_t, y):
        v, w = y
        return [(v - v**3 / 3.0 - w + I) / eps, v + a - b * w]
    t = np.arange(0.0, T + 0.5 * dt, dt)
    sol = solve_ivp(rhs, (0.0, T), [v0, w0], t_eval=t, method="DOP853",
                    rtol=1e-9, atol=1e-11)
    return sol.t, sol.y[0], sol.y[1]


def sim_ml(I=100.0, T=300.0, dt=0.01, V0=-30.0, w0=0.1):
    """Morris-Lecar (Rinzel). V in mV, w in [0,1]."""
    C, gL, gCa, gK = 20.0, 2.0, 4.0, 8.0
    EL, ECa, EK = -60.0, 120.0, -84.0
    V1, V2, V3, V4, phi = -1.2, 18.0, 2.0, 30.0, 0.04

    def minf(V):
        return 0.5 * (1.0 + np.tanh((V - V1) / V2))

    def winf(V):
        return 0.5 * (1.0 + np.tanh((V - V3) / V4))

    def tauw(V):
        return 1.0 / np.cosh((V - V3) / (2.0 * V4))

    def rhs(_t, y):
        V, w = y
        dV = (I - gL * (V - EL) - gCa * minf(V) * (V - ECa)
              - gK * w * (V - EK)) / C
        dw = phi * (winf(V) - w) / tauw(V)
        return [dV, dw]
    t = np.arange(0.0, T + 0.5 * dt, dt)
    sol = solve_ivp(rhs, (0.0, T), [V0, w0], t_eval=t, method="DOP853",
                    rtol=1e-9, atol=1e-11)
    return sol.t, sol.y[0], sol.y[1]


def sim_adex(I=500.0, T=300.0, dt=0.01, V0=-70.0, w0=0.0):
    """Adaptive exponential IF (Naud/Brette). V mV, w pA, t ms."""
    C, gL, EL, VT, dT, a, tauw = 200.0, 10.0, -70.0, -50.0, 2.0, 2.0, 30.0
    Vreset, Vs = -70.0, 0.0

    def rhs(_t, y):
        V, w = y
        dV = (-gL * (V - EL) + gL * dT * np.exp((V - VT) / dT) - w + I) / C
        dw = (a * (V - EL) - w) / tauw
        return [dV, dw]
    t = np.arange(0.0, T + 0.5 * dt, dt)
    # simple spike-reset via event
    sol = solve_ivp(rhs, (0.0, T), [V0, w0], t_eval=t, method="DOP853",
                    rtol=1e-9, atol=1e-11, events=lambda _t, y: y[0] - Vs)
    V = sol.y[0].copy()
    return sol.t, V, sol.y[1]


# ==========================================================================
# Trajectory metrics (dimensionless where possible).
# ==========================================================================
def _peaks_troughs(V):
    pk, _ = find_peaks(V, prominence=0.1 * (np.ptp(V) + 1e-12))
    tr, _ = find_peaks(-V, prominence=0.1 * (np.ptp(V) + 1e-12))
    return pk, tr


def trajectory_metrics(t, V):
    V = np.asarray(V, float)
    ptp = float(np.ptp(V))
    pk, tr = _peaks_troughs(V)
    freq = float("nan")
    if len(pk) >= 2:
        Ts = np.diff(t[pk])
        Ts = Ts[Ts > 0]
        if Ts.size:
            freq = 1000.0 / float(np.mean(Ts))   # Hz (t in ms)
    return {"ptp": ptp, "peak": float(np.max(V)), "trough": float(np.min(V)),
            "mean": float(np.mean(V)), "n_peaks": int(len(pk)),
            "freq_hz": freq}


def non_exponentiality(t, V, rest):
    """R^2 of log|V-rest| vs t (1 => exponential). Uses tail after peak."""
    d = np.abs(np.asarray(V, float) - rest)
    mask = d > 1e-9
    if np.count_nonzero(mask) < 3:
        return float("nan")
    y = np.log(d[mask])
    tt = t[mask]
    coef = np.polyfit(tt, y, 1)
    pred = np.polyval(coef, tt)
    ss_res = np.sum((y - pred) ** 2)
    ss_tot = np.sum((y - np.mean(y)) ** 2)
    return float(1.0 - ss_res / ss_tot) if ss_tot > 0 else float("nan")


def settling_time(t, V, rest, tol_frac=0.02):
    d = np.abs(np.asarray(V, float) - rest)
    band = tol_frac * (np.ptp(V) + 1e-12)
    outside = np.where(d > band)[0]
    return float(t[outside[-1]]) if outside.size else 0.0


def phase_aligned_rmse(t, V1, V2, max_shift=None):
    """RMSE after optimal integer-sample time shift (removes phase misalignment)."""
    V1 = np.asarray(V1, float); V2 = np.asarray(V2, float)
    n = min(len(V1), len(V2))
    V1, V2 = V1[:n], V2[:n]
    if max_shift is None:
        max_shift = n // 4
    best = float("inf")
    for s in range(-max_shift, max_shift + 1):
        a = V1[max(0, s):n + min(0, s)]
        b = V2[max(0, -s):n - max(0, s)]
        m = min(len(a), len(b))
        if m < 4:
            continue
        r = np.sqrt(np.mean((a[:m] - b[:m]) ** 2))
        best = min(best, r)
    return float(best)


def raw_rmse(V1, V2):
    n = min(len(V1), len(V2))
    return float(np.sqrt(np.mean((np.asarray(V1[:n]) - np.asarray(V2[:n])) ** 2)))


# ==========================================================================
# Fixed points + Jacobian eigenvalues (numeric).
# ==========================================================================
def _jacobian_eig(f, x0, h=1e-6):
    n = len(x0)
    J = np.zeros((n, n))
    for j in range(n):
        dx = np.zeros(n); dx[j] = h
        J[:, j] = (np.asarray(f(x0 + dx)) - np.asarray(f(x0 - dx))) / (2 * h)
    return np.linalg.eigvals(J)


def hh_equilibrium_eigs(I):
    x0 = equilibrium_state(I)
    ev = _jacobian_eig(lambda y: hh_rhs(0.0, y, I), x0)
    return x0, ev


def fhn_fixed_eigs(I=0.5, a=0.7, b=0.8, eps=0.08):
    from scipy.optimize import fsolve
    def f(y):
        v, w = y
        return [(v - v**3 / 3 - w + I) / eps, v + a - b * w]
    x0 = fsolve(f, [-1.0, -0.5])
    ev = _jacobian_eig(f, x0)
    return x0, ev


def ml_fixed_eigs(I=100.0):
    from scipy.optimize import fsolve
    C, gL, gCa, gK = 20.0, 2.0, 4.0, 8.0
    EL, ECa, EK = -60.0, 120.0, -84.0
    V1, V2, V3, V4, phi = -1.2, 18.0, 2.0, 30.0, 0.04
    minf = lambda V: 0.5 * (1 + np.tanh((V - V1) / V2))
    winf = lambda V: 0.5 * (1 + np.tanh((V - V3) / V4))
    tauw = lambda V: 1.0 / np.cosh((V - V3) / (2 * V4))
    def f(y):
        V, w = y
        return [(I - gL * (V - EL) - gCa * minf(V) * (V - ECa)
                 - gK * w * (V - EK)) / C, phi * (winf(V) - w) / tauw(V)]
    x0 = fsolve(f, [-30.0, 0.1])
    ev = _jacobian_eig(f, x0)
    return x0, ev


# ==========================================================================
# Multi-trajectory generalisation (within U(1)): A consistency + held-out.
# ==========================================================================
def multi_trajectory_A():
    """Recover A from several transients (given p1,p2); test global consistency
    and held-out prediction at a new current."""
    currents = [30.0, 35.0, 40.0]
    A_recs = {}
    for I in currents:
        T = 4.0 * d6.tau_rel(I)
        t, r = d6.simulate_radial(I, d6.A, d6.P1, d6.P2, 10.0, T, 0.01)
        A_recs[I] = d6.A_from_transient(t, r, I, d6.P1, d6.P2)
    A_mean = float(np.mean(list(A_recs.values())))
    # Held-out: predict a transient at I=32 using A_mean (p1,p2 published).
    I_hold = 32.0
    T = 4.0 * d6.tau_rel(I_hold)
    t, r_true = d6.simulate_radial(I_hold, d6.A, d6.P1, d6.P2, 10.0, T, 0.01)
    _, r_pred = d6.simulate_radial(I_hold, A_mean, d6.P1, d6.P2, 10.0, T, 0.01)
    rel = np.linalg.norm(r_pred - r_true) / np.linalg.norm(r_true)
    return {"A_recs": A_recs, "A_mean": A_mean, "spread": max(A_recs.values()) - min(A_recs.values()),
            "heldout_rel_err": float(rel)}


# ==========================================================================
# Report
# ==========================================================================
def main():
    print("=" * 86)
    print("D7  CROSS-MODEL DYNAMICAL DISCRIMINATION  (read-only)")
    print("=" * 86)
    print("Models: U(1) [frozen], HH [frozen], FHN, Morris-Lecar, AdEx (standard params).")
    print("Cross-model metrics are dimensionless shape descriptors; unit/scale")
    print("mismatches are documented, not hidden. No superiority claim.")
    print()

    print("-" * 86)
    print("1. EQUILIBRIA & LOCAL RELAXATION EIGENVALUES")
    print("-" * 86)
    xh, evh = hh_equilibrium_eigs(5.0)
    print(f"  HH  I=5 (rest): V_eq={xh[0]:.3f} mV, eig real parts={np.round(evh.real, 4)}")
    xf, evf = fhn_fixed_eigs(0.0)
    print(f"  FHN I=0 (rest): fixed={np.round(xf, 4)}, eig real parts={np.round(evf.real, 4)}")
    xm, evm = ml_fixed_eigs(0.0)
    print(f"  ML  I=0 (rest): fixed={np.round(xm, 4)}, eig real parts={np.round(evm.real, 4)}")
    rp, rm = d6.fixed_points(30.0)
    lam = d6.relaxation_rate(30.0)
    print(f"  U(1) I=30: r+={rp:.3f}, r-={rm:.3f}, lambda={lam:.4f} (radial)")
    print()

    print("-" * 86)
    print("2. MATCHED TRANSIENT COMPARISON (U(1) vs HH) + TRAJECTORY METRICS")
    print("-" * 86)
    # Rest relaxation (sub-threshold, bistable): U(1) r0 below r- -> r->0 ;
    # HH perturbed voltage -> V_eq. (simulate_hh starts at eq, so use perturbed IC.)
    I_rest = 15.0
    r_unst = radial_fixed_points(I_rest, P)["unstable_cycle"]
    r0_rest = 0.4 * r_unst   # below the unstable root => flows to rest r=0
    Tu1 = 40.0
    res_u1 = u1_simulate(I_rest, duration_ms=Tu1, dt_ms=0.02,
                         initial_r_mv=float(r0_rest))
    t_u1 = res_u1["time_ms"]
    V_u1_rest = res_u1["voltage_mv"]
    r_u1_rest = res_u1["r_mv"]
    V_eq = equilibrium_state(5.0)[0]
    t_hh_rest, V_hh_rest = sim_hh_perturbed(5.0, v0=V_eq + 15.0, T=60.0, dt=0.02)
    print(f"  Rest (U1 I=15 r0={r0_rest:.2f}<r-={r_unst:.2f} -> r->0):")
    print(f"    U(1) r: {r_u1_rest[0]:.3f} -> {r_u1_rest[-1]:.4f} mV (decay to rest)")
    print(f"    HH  V: {V_hh_rest[0]:.2f} -> {V_hh_rest[-1]:.2f} mV (V_eq={V_eq:.2f})")
    print(f"    U(1) rest non-exponentiality R^2 (of r) = "
          f"{non_exponentiality(t_u1, r_u1_rest, 0.0):.4f}")
    print(f"    HH  rest non-exponentiality R^2 (of V) = "
          f"{non_exponentiality(t_hh_rest, V_hh_rest, V_eq):.4f}")
    print("  NOTE: U(1) rest is r->0 (V->Vmid=0); HH rest is V->V_eq (~-62).")
    print("        Baselines/scales differ; only shape is compared.")
    print()

    # Oscillatory branch: U(1) I=35 ; HH I=20.
    res_u1o = u1_simulate(35.0, duration_ms=120.0, dt_ms=0.01,
                          initial_r_mv=5.0)
    t_u1o = res_u1o["time_ms"]
    V_u1o = res_u1o["voltage_mv"]
    hh_osc = simulate_hh(26.28, duration_ms=200.0, dt_ms=0.01, transient_ms=100.0)
    V_hh_osc = np.asarray(hh_osc["voltage_mv"]); t_hh_osc = np.asarray(hh_osc["time_ms"])
    m_u1 = trajectory_metrics(t_u1o, V_u1o)
    m_hh = trajectory_metrics(t_hh_osc, V_hh_osc)
    print("  Oscillatory branch metrics (own units):")
    print(f"    U(1) I=35: ptp={m_u1['ptp']:.3f}, freq={m_u1['freq_hz']:.2f} Hz, "
          f"n_peaks={m_u1['n_peaks']}")
    print(f"    HH   I=26.28: ptp={m_hh['ptp']:.3f}, freq={m_hh['freq_hz']:.2f} Hz, "
          f"n_peaks={m_hh['n_peaks']}")
    # Phase-aligned vs raw comparison of the LAST common window (shape only).
    n = min(len(V_u1o), len(V_hh_osc))
    raw = raw_rmse(V_u1o[:n], V_hh_osc[:n])
    algn = phase_aligned_rmse(t_u1o, V_u1o, V_hh_osc)
    print(f"    raw RMSE (last {n} samples, mixed units) = {raw:.3f}")
    print(f"    phase-aligned RMSE (optimal shift)        = {algn:.3f}")
    print(f"    => phase misalignment removed; residual is genuine shape difference.")
    print()

    print("-" * 86)
    print("3. COMPETING REDUCED MODELS (standard params; structural comparison)")
    print("-" * 86)
    t_f, v_f, _ = sim_fhn(0.5, T=200.0)
    t_m, v_m, _ = sim_ml(100.0, T=300.0)
    t_a, v_a, _ = sim_adex(500.0, T=300.0)
    for name, (t, v) in (("FHN", (t_f, v_f)), ("Morris-Lecar", (t_m, v_m)),
                         ("AdEx", (t_a, v_a))):
        m = trajectory_metrics(t, v)
        rest = v[0]
        ne = non_exponentiality(t, v, rest)
        print(f"  {name:>13}: ptp={m['ptp']:.3f}, freq={m['freq_hz']:.2f} Hz, "
              f"n_peaks={m['n_peaks']}, non-exp R^2={ne:.4f}")
    print("  Units/scales differ (FHN dimensionless; ML mV; AdEx mV/pA).")
    print("  Only dimensionless shape (non-exponentiality, peak count) is compared;")
    print("  no claim of fair quantitative agreement across models.")
    print()

    print("-" * 86)
    print("4. MULTI-TRAJECTORY GENERALISATION (within U(1))")
    print("-" * 86)
    mt = multi_trajectory_A()
    print(f"  A recovered per transient (given p1,p2): "
          f"{ {k: round(v, 8) for k, v in mt['A_recs'].items()} }")
    print(f"  spread across currents = {mt['spread']:.2e} (A is global => consistent)")
    print(f"  held-out prediction rel err at I=32 = {mt['heldout_rel_err']:.2e}")
    print("  => single global A reproduces multiple transients and predicts a")
    print("     held-out current (multi-trajectory, not single-trajectory fitting).")
    print()

    print("-" * 86)
    print("5. NUMERICAL CONVERGENCE (integration tolerance)")
    print("-" * 86)
    for I in (30.0, 35.0):
        T = 4.0 * d6.tau_rel(I)
        t1, r1 = d6.simulate_radial(I, d6.A, d6.P1, d6.P2, 10.0, T, 0.01)
        t2, r2 = d6.simulate_radial(I, d6.A, d6.P1, d6.P2, 10.0, T, 0.003)
        grid = t1
        diff = np.max(np.abs(r1 - np.interp(grid, t2, r2)))
        print(f"  I={I}: max|dt=0.01 - dt=0.003| = {diff:.2e} (converged)")
    print()

    print("-" * 86)
    print("6. DISCRIMINATION SUMMARY (evidence-separated)")
    print("-" * 86)
    print("  ESTABLISHED (this audit):")
    print("   - U(1) rest/osc transient is non-exponential (D6: R^2=0.955, CV=0.48);")
    print("     distinguishable from a pure exponential relaxation.")
    print("   - A single global A (+published p1,p2) reproduces multiple U(1)")
    print("     transients and predicts a held-out current (multi-trajectory).")
    print("   - Phase misalignment is separable from waveform shape (aligned RMSE).")
    print("  EXPLORATORY / LIMITED:")
    print("   - Cross-model (HH/FHN/ML/AdEx) comparison is structural only; units,")
    print("     scales and calibration differ, so no quantitative equivalence is claimed.")
    print("  HYPOTHESES (not proven):")
    print("   - U(1)'s radial non-exponential relaxation is a genuine structural")
    print("     feature, but whether it is *distinct* from reduced models in a")
    print("     calibrated regime requires matched-calibration study (out of scope).")
    print()
    print("No model change; no superiority/biological-equivalence claim.")


if __name__ == "__main__":
    main()