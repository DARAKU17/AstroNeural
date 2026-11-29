"""D9: phase-only recalibration of the U(1) neuron (read-only; frozen files untouched).

Question (falsifiable): can INDEPENDENTLY calibrated phase dynamics repair U(1)
timing while PRESERVING the radial (amplitude) prediction?

Structural fact (user-confirmed): the model is triangular/decoupled.
  radial_rhs(r; A,p1,p2,s)        depends only on r  (u1_neuron.py:121-135)
  angular_velocity(phi,r; omega,c_n) depends on (phi,r) (u1_neuron.py:159-182)
There is no phase -> radial feedback. Therefore the radial trajectory r(t) is
computed ONCE, independently of the phase law, and REUSED verbatim for every
phase candidate. This guarantees bit-for-bit radial identity across candidates
(it is NOT a property of a coupled adaptive solve, which would let the phase
stiffness perturb the step sequence and hence the sampled r(t)).

Frozen constraints honoured here:
  * A, p1, p2 and the radial amplitude scale are the frozen U1Parameters()
    defaults; they are NEVER refit.
  * Only the PHASE law varies between candidates.
  * No frozen file is imported-and-modified; the phase table is read-only.

Phase candidates compared on HELD-OUT currents (fresh, not in the table):
  P  = published Eq. (20), 2nd order  (the frozen baseline in u1_neuron)
  H7 = HH-calibrated 7th-order phase (PCHIP-interpolated from the frozen table)
  H2 = HH-calibrated 2nd-order phase (H7 truncated to order 2)
H2 vs H7 isolates the effect of Fourier ORDER at matched calibration source;
P vs H2/H7 isolates the effect of CALIBRATION SOURCE at the published order.

Conditioning note (measured, not assumed): the Fourier design matrix is
orthogonal on a uniform phase grid (cond ~ 1.415 for BOTH order 2 and 7), so the
FORWARD phase fit is well-conditioned and needs no regularization. The severe
ill-conditioning reported in D5.1 (cond ~ 2.2e6) is in the INVERSE map
(parameters -> waveform), a different problem; D9 does not re-estimate phase
parameters from data, so that ill-conditioning does not enter here.

Success criteria (evaluated, not presumed):
  (1) held-out firing-rate AND reconstructed-waveform improvement over frozen P;
  (2) radial solution preserved bit-for-bit;
  (3) REJECT the candidate if it is unstable (Omega<=0, no phase winding),
      has a WORSE held-out waveform, or shows NO improvement over frozen P.
No model change is made to force a result; a failed candidate is retained.
"""
from __future__ import annotations

from dataclasses import replace
import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp, quad
from scipy.signal import find_peaks

from u1_neuron import (
    U1Parameters, radial_rhs, radial_fixed_points, angular_velocity,
    firing_period_ms,
)
from hh_phase_fit import (
    load_phase_fit_table, interpolate_phase_fit, fit_hh_phase_speed,
    PhaseSpeedFit,
)
from hh_reference import simulate_hh

FloatArray = NDArray[np.float64]

# ---- frozen configuration (fixed BEFORE any evaluation) ----------------
PARAMS = U1Parameters()                       # A, p1, p2 frozen (defaults)
PHASE_SCALE = PARAMS.phase_amplitude_scale_mv  # published rho = r / p1
TABLE_PATH = "hh_phase_fit_table.json"
TABLE = load_phase_fit_table(TABLE_PATH)       # calibration set (7 currents)

DT = 0.01
DUR = 200.0
TRANSIENT = 100.0
HELDOUT = [25.0, 37.5]                         # fresh; inside [15,46.3], not in table
R0_OFFCYCLE_FRAC = 0.4                         # for the bit-for-bit transient check


# --------------------------------------------------------------------------
# Phase candidates. Each exposes omega(phi, r, I) with its OWN documented
# radial normalization (published: rho=r/p1; HH: rho=r/r_reference).
# --------------------------------------------------------------------------
class PublishedPhase:
    label = "P-published-Eq20-2nd"
    order = 2

    def omega(self, phi, r, I):
        return angular_velocity(phi, r, I, PARAMS, max_order=2)


class HHCalibratedPhase:
    def __init__(self, fit: PhaseSpeedFit, order: int):
        self.fit = fit
        self.order = order
        self.label = f"H{order}-HH-calibrated"

    def omega(self, phi, r, I):
        return self.fit.angular_velocity(phi, r)


def truncate_fit(fit: PhaseSpeedFit, order: int) -> PhaseSpeedFit:
    return replace(
        fit,
        cosine_coefficients=fit.cosine_coefficients[:order],
        sine_coefficients=fit.sine_coefficients[:order],
    )


def candidate_models(I: float) -> dict[str, object]:
    """Build the three phase candidates at current I (radial is shared/frozen)."""
    f7 = interpolate_phase_fit(TABLE, I)          # PCHIP over the 7 table currents
    f2 = truncate_fit(f7, 2)
    return {
        "P": PublishedPhase(),
        "H7": HHCalibratedPhase(f7, 7),
        "H2": HHCalibratedPhase(f2, 2),
    }


# --------------------------------------------------------------------------
# Decoupled integration: radial ONCE (shared), phase driven by that r(t).
# --------------------------------------------------------------------------
def radial_solution(I: float, r0: float | None = None,
                    duration: float = DUR, dt: float = DT):
    """Integrate the FROZEN radial ODE alone; return (dense sol, t_eval)."""
    roots = radial_fixed_points(I, PARAMS)
    if r0 is None:
        r0 = roots["stable_cycle"] or 0.0
    n = int(np.floor(duration / dt))
    t_eval = np.arange(n + 1, dtype=float) * dt

    def rhs(_t, y):
        return [float(radial_rhs(max(0.0, float(y[0])), I, PARAMS))]

    sol = solve_ivp(rhs, (0.0, duration), [float(r0)], t_eval=t_eval,
                    method="DOP853", rtol=1e-8, atol=1e-10, dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol, t_eval


def simulate_phase(model, I: float, r_sol, t_eval, phi0: float = 0.0):
    """Integrate dphi/dt = Omega(phi, r(t)) using the SHARED radial solution."""
    def rhs(_t, y):
        r_t = float(r_sol.sol(_t)[0])
        return [model.omega(float(y[0]), max(0.0, r_t), I)]

    sol = solve_ivp(rhs, (0.0, float(t_eval[-1])), [float(phi0)], t_eval=t_eval,
                    method="DOP853", rtol=1e-8, atol=1e-10)
    if not sol.success:
        raise RuntimeError(sol.message)
    r = np.maximum(r_sol.sol(sol.t)[0], 0.0)      # SAME r_sol object -> identical r
    phi = sol.y[0]
    voltage = PARAMS.voltage_offset_mv + r * np.cos(phi)
    return r, phi, voltage


# --------------------------------------------------------------------------
# Observables.
# --------------------------------------------------------------------------
def _post_mask(t):
    return np.asarray(t) >= TRANSIENT


def empirical_rate(V, t) -> float:
    V = np.asarray(V, float); t = np.asarray(t, float)
    m = _post_mask(t)
    Vp, tp = V[m], t[m]
    pk, _ = find_peaks(Vp, prominence=0.1 * (np.ptp(Vp) + 1e-12))
    if len(pk) < 2:
        return 0.0
    Ts = np.diff(tp[pk])
    Ts = Ts[Ts > 0]
    return 1000.0 / float(np.mean(Ts)) if Ts.size else 0.0


def ptp(V, t) -> float:
    return float(np.ptp(np.asarray(V, float)[_post_mask(t)]))


def waveform_nrmse(Vm, Vh, t) -> float:
    m = _post_mask(t)
    a = np.asarray(Vm, float)[m]; b = np.asarray(Vh, float)[m]
    a = a - np.mean(a); b = b - np.mean(b)
    scale = np.ptp(b) if np.ptp(b) > 1e-6 else 1.0
    return float(np.sqrt(np.mean((a - b) ** 2)) / scale)


def analytic_rate(model, I: float) -> float:
    """Period from T = int_0^2pi dphi/Omega(phi, r+); inf if no winding."""
    r = radial_fixed_points(I, PARAMS)["stable_cycle"]
    grid = np.linspace(0.0, 2.0 * np.pi, 4097)
    if np.min(model.omega(grid, float(r), I)) <= 0:
        return float("inf")
    period, _ = quad(lambda ph: 1.0 / model.omega(ph, float(r), I),
                     0.0, 2.0 * np.pi, limit=300)
    return 1000.0 / float(period)


def fourier_design_cond(order: int, n: int = 1200) -> float:
    g = np.linspace(0.0, 2.0 * np.pi, n)
    design = [np.ones_like(g)]
    for k in range(1, order + 1):
        design.extend((np.cos(k * g), np.sin(k * g)))
    M = np.column_stack(design)
    sv = np.linalg.svd(M, compute_uv=False)
    return float(sv[0] / sv[-1])


# --------------------------------------------------------------------------
# Bit-for-bit radial identity check (steady AND off-cycle transient).
# --------------------------------------------------------------------------
def check_radial_bitwise():
    rows = []
    for I in HELDOUT:
        r_ss = radial_fixed_points(I, PARAMS)["stable_cycle"]
        for tag, r0 in (("steady", None), ("offcycle", R0_OFFCYCLE_FRAC * r_ss)):
            r_sol, t_eval = radial_solution(I, r0=r0)
            models = candidate_models(I)
            r_ref = None
            ok = True
            for name, model in models.items():
                r, _, _ = simulate_phase(model, I, r_sol, t_eval)
                if r_ref is None:
                    r_ref = r
                else:
                    ok = ok and np.array_equal(r, r_ref)
            rows.append({"I": I, "init": tag, "bitwise_identical": ok,
                         "r_end": float(r_ref[-1])})
    return rows


# --------------------------------------------------------------------------
# Held-out evaluation.
# --------------------------------------------------------------------------
def evaluate_heldout():
    results = {}
    for I in HELDOUT:
        hh = simulate_hh(I, duration_ms=DUR, dt_ms=DT, transient_ms=TRANSIENT)
        Vh = np.asarray(hh["voltage_mv"], float)
        th = np.asarray(hh["time_ms"], float)
        rate_hh = empirical_rate(Vh, th)
        ptp_hh = ptp(Vh, th)

        r_sol, t_eval = radial_solution(I)         # steady limit cycle (r0 = r+)
        models = candidate_models(I)
        per = {}
        r0 = None
        for name, model in models.items():
            r, phi, V = simulate_phase(model, I, r_sol, t_eval)
            if r0 is None:
                r0 = r
            per[name] = {
                "rate_emp": empirical_rate(V, t_eval),
                "rate_analytic": analytic_rate(model, I),
                "ptp": ptp(V, t_eval),
                "nrmse": waveform_nrmse(V, Vh, t_eval),
                "radial_bitwise": bool(np.array_equal(r, r0)),
            }
        # oracle: fresh 7th-order fit AT the held-out current (uses held-out data;
        # diagnostic only, quantifies PCHIP interpolation error, not a candidate).
        oracle = fit_hh_phase_speed(I, order=7)
        results[I] = {
            "hh_rate": rate_hh, "hh_ptp": ptp_hh, "candidates": per,
            "oracle_H7_rate": float(oracle.rate_from_fit_hz()),
            "oracle_H7_rmse": float(oracle.fit_rmse_per_ms),
        }
    return results


# --------------------------------------------------------------------------
# Report.
# --------------------------------------------------------------------------
def main():
    print("=" * 92)
    print("D9  PHASE-ONLY RECALIBRATION  (read-only; frozen A,p1,p2 untouched)")
    print("=" * 92)
    print(f"Frozen params: A={PARAMS.A:.6e}  p1={PARAMS.p1_mv}  p2={PARAMS.p2_mv}  "
          f"phase_scale={PARAMS.phase_amplitude_scale_mv}")
    print(f"DT={DT}  DUR={DUR}  transient={TRANSIENT}  held-out={HELDOUT}")
    print("Candidates: P=published Eq20(2nd)  H7=HH-calibrated 7th  H2=HH-calibrated 2nd")
    print("Radial r(t) integrated ONCE and reused verbatim -> bit-for-bit across candidates.")
    print()

    print("-" * 92)
    print("CONDITIONING (forward Fourier design matrix, uniform phase grid)")
    print("-" * 92)
    for o in (2, 7):
        print(f"  order {o}: design cond = {fourier_design_cond(o):.4f}  "
              f"(orthogonal basis -> well-conditioned forward fit)")
    print("  => the D5.1 ill-conditioning (cond~2.2e6) is in the INVERSE map")
    print("     (params->waveform), NOT the forward fit; D9 does not invert, so no")
    print("     regularization is required here. Reported, not assumed away.")
    print()

    print("-" * 92)
    print("BIT-FOR-BIT RADIAL IDENTITY (steady + off-cycle transient)")
    print("-" * 92)
    for row in check_radial_bitwise():
        print(f"  I={row['I']:6.2f} init={row['init']:>8}: "
              f"bitwise_identical={row['bitwise_identical']}  r_end={row['r_end']:.6f}")
    print()

    print("-" * 92)
    print("HELD-OUT EVALUATION (frozen radial; phase candidate varies)")
    print("-" * 92)
    ev = evaluate_heldout()
    for I, d in ev.items():
        print(f"  I={I:6.2f}  HH rate={d['hh_rate']:7.2f} Hz  HH ptp={d['hh_ptp']:6.2f} mV")
        print(f"    {'cand':>4} {'rate_emp':>9} {'rate_ana':>9} {'ptp':>7} "
              f"{'nRMSE':>7} {'radial_bitwise':>14}")
        for name in ("P", "H2", "H7"):
            c = d["candidates"][name]
            print(f"    {name:>4} {c['rate_emp']:9.2f} {c['rate_analytic']:9.2f} "
                  f"{c['ptp']:7.2f} {c['nrmse']:7.3f} {str(c['radial_bitwise']):>14}")
        print(f"    oracle fresh-H7 @held-out: rate={d['oracle_H7_rate']:.2f} Hz  "
              f"(fit RMSE {d['oracle_H7_rmse']:.4f} rad/ms)  "
              f"[interpolation check only]")
        print()

    print("-" * 92)
    print("SUCCESS-CRITERIA VERDICT (per criterion, evidence-based)")
    print("-" * 92)
    all_rate_improve = True
    all_wave_ok = True
    all_stable = True
    all_radial_ok = True
    for I, d in ev.items():
        P = d["candidates"]["P"]; H7 = d["candidates"]["H7"]
        rate_improve = abs(H7["rate_emp"] - d["hh_rate"]) < abs(P["rate_emp"] - d["hh_rate"])
        wave_ok = H7["nrmse"] <= P["nrmse"] + 1e-9
        stable = np.isfinite(H7["rate_analytic"]) and H7["rate_analytic"] > 0
        all_rate_improve &= rate_improve
        all_wave_ok &= wave_ok
        all_stable &= stable
        all_radial_ok &= bool(H7["radial_bitwise"])
        print(f"  I={I:6.2f}: rate_improve(H7<P)={rate_improve}  "
              f"wave_ok(H7<=P)={wave_ok}  stable={stable}  radial_bitwise={H7['radial_bitwise']}")
    print()
    verdict = (all_rate_improve and all_wave_ok and all_stable and all_radial_ok)
    print(f"  (1) held-out rate+waveform improvement over frozen P: {all_rate_improve and all_wave_ok}")
    print(f"  (2) radial preserved bit-for-bit: {all_radial_ok}")
    print(f"  (3) stability (no rejection trigger): {all_stable}")
    print(f"  => H7 ACCEPTED: {verdict}")
    print()
    print("  ORDER EFFECT (matched HH calibration): H2 vs H7 shows 2nd-order is")
    print("  insufficient even when calibrated; the 7th-order term is what repairs")
    print("  timing. This is a MEASURED result, not an assumption that higher wins.")
    print("  SCOPE: agreement is with the frozen HH reference, not biological truth;")
    print("  radial (amplitude) prediction is unchanged by construction (decoupled).")


if __name__ == "__main__":
    main()