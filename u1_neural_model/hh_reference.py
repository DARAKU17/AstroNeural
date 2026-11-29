"""Classical Hodgkin-Huxley single-compartment reference implementation.

This is an independent reference for validation, not code from the U(1) paper.
It uses the standard squid giant-axon parameters and voltage convention:
V in mV relative to the usual -65 mV resting reference, t in ms,
I in microampere/cm^2, conductance in mS/cm^2.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

FloatArray = NDArray[np.float64]


def _vtrap(x: float, y: float) -> float:
    """Stable evaluation of x / (exp(x/y) - 1)."""
    q = x / y
    if abs(q) < 1e-7:
        return y * (1.0 - q/2.0 + q*q/12.0)
    return x / np.expm1(q)


def gate_rates(v_mv: float) -> tuple[float, float, float, float, float, float]:
    """Return alpha_m, beta_m, alpha_h, beta_h, alpha_n, beta_n (per ms)."""
    am = 0.1 * _vtrap(-(v_mv + 40.0), 10.0)
    bm = 4.0 * np.exp(-(v_mv + 65.0) / 18.0)
    ah = 0.07 * np.exp(-(v_mv + 65.0) / 20.0)
    bh = 1.0 / (np.exp(-(v_mv + 35.0) / 10.0) + 1.0)
    an = 0.01 * _vtrap(-(v_mv + 55.0), 10.0)
    bn = 0.125 * np.exp(-(v_mv + 65.0) / 80.0)
    return am, bm, ah, bh, an, bn


def steady_gates(v_mv: float) -> tuple[float, float, float]:
    am, bm, ah, bh, an, bn = gate_rates(v_mv)
    return am/(am+bm), ah/(ah+bh), an/(an+bn)


def ionic_current(v_mv: float, m: float, h: float, n: float) -> float:
    ina = 120.0 * m**3 * h * (v_mv - 50.0)
    ik = 36.0 * n**4 * (v_mv + 77.0)
    il = 0.3 * (v_mv + 54.4)
    return ina + ik + il


def equilibrium_state(current_uA_cm2: float) -> FloatArray:
    """Find a stationary membrane state for a constant current."""
    def balance(v: float) -> float:
        m, h, n = steady_gates(v)
        return current_uA_cm2 - ionic_current(v, m, h, n)

    # The biologically relevant resting branch is close to -65 mV.
    v_eq = brentq(balance, -100.0, 20.0)
    m_eq, h_eq, n_eq = steady_gates(v_eq)
    return np.array([v_eq, m_eq, h_eq, n_eq], dtype=float)


def _rhs(_t: float, y: FloatArray, current_uA_cm2: float) -> FloatArray:
    v, m, h, n = y
    am, bm, ah, bh, an, bn = gate_rates(v)
    d_v = current_uA_cm2 - ionic_current(v, m, h, n)  # C_m = 1 uF/cm^2
    return np.array([
        d_v,
        am*(1.0-m) - bm*m,
        ah*(1.0-h) - bh*h,
        an*(1.0-n) - bn*n,
    ], dtype=float)


def simulate_hh(current_uA_cm2: float, duration_ms: float = 300.0,
                dt_ms: float = 0.02, transient_ms: float = 100.0) -> dict[str, FloatArray | float | None]:
    """Simulate HH from its current-specific equilibrium and estimate firing."""
    if duration_ms <= transient_ms or dt_ms <= 0:
        raise ValueError("Require duration_ms > transient_ms and dt_ms > 0.")
    y0 = equilibrium_state(current_uA_cm2)
    n_steps = int(np.floor(duration_ms / dt_ms))
    t_eval = np.arange(n_steps + 1, dtype=float) * dt_ms
    sol = solve_ivp(
        lambda t, y: _rhs(t, y, current_uA_cm2),
        (0.0, duration_ms), y0, t_eval=t_eval,
        method="DOP853", rtol=1e-8, atol=1e-10,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    t = sol.t
    v = sol.y[0]
    mask = t >= transient_ms
    tt, vv = t[mask], v[mask]
    crossings = np.where((vv[1:] >= 0.0) & (vv[:-1] < 0.0))[0]
    # Linear interpolation improves the crossing-time estimate.
    spike_times = []
    for j in crossings:
        t0, t1 = tt[j], tt[j+1]
        v0, v1 = vv[j], vv[j+1]
        spike_times.append(t0 + (0.0-v0)*(t1-t0)/(v1-v0))
    spike_times = np.asarray(spike_times, dtype=float)
    if len(spike_times) >= 3:
        period_ms = float(np.mean(np.diff(spike_times)))
        rate_hz = 1000.0 / period_ms
    else:
        period_ms = None
        rate_hz = 0.0 if len(spike_times) == 0 else None
    return {
        "time_ms": t,
        "voltage_mv": v,
        "spike_times_ms": spike_times,
        "period_ms": period_ms,
        "rate_hz": rate_hz,
        "voltage_min_mv_after_transient": float(np.min(vv)),
        "voltage_max_mv_after_transient": float(np.max(vv)),
        "equilibrium_voltage_mv": float(y0[0]),
    }


if __name__ == "__main__":
    for I in (9.78, 26.28, 46.3):
        result = simulate_hh(I)
        print(I, {
            "V_eq": result["equilibrium_voltage_mv"],
            "rate_hz": result["rate_hz"],
            "V_min": result["voltage_min_mv_after_transient"],
            "V_max": result["voltage_max_mv_after_transient"],
        })
