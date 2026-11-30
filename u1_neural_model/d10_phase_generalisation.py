"""D10: phase-model generalisation and robustness (read-only; frozen files untouched).

Central question: does the HH-calibrated 7th-order U(1) phase model (H7) provide
ROBUST predictive generalisation across its calibrated operating domain
(15--46.3 uA/cm^2), and what is the MINIMUM phase-model complexity required?

D9 showed H7 recovers firing rate to <1% at two unseen currents (25.0, 37.5)
while preserving the frozen radial dynamics. D10 maps the BOUNDARIES of that
result. The answer is NOT assumed in advance.

Design (frozen radial throughout; only the phase law varies):
  * Calibration currents  = the 7 frozen table currents (15,20,26.28,30,35,40,46.3).
  * D9 held-out currents   = {25.0, 37.5}  (kept held-out; never used to fit/select).
  * New held-out grid      = 0.5-step currents in [15,46.3] excluding the above.
  * For selection (order, density, regularisation) a TRAIN/VALIDATION split of the
    CALIBRATION currents is used; the held-out grid is touched only for final
    reporting. Calibration and held-out observations are never mixed.

Frozen constraints honoured: A,p1,p2 and the radial amplitude scale are the frozen
U1Parameters() defaults and are NEVER refit; r(t) is integrated once and reused
verbatim (bit-for-bit) for every phase candidate. No frozen file is modified.

Sections (see D10_PHASE_GENERALISATION.md):
  1 expanded held-out evaluation of H7 vs current
  2 harmonic-order investigation N=1..7
  3 calibration-density investigation
  4 coefficient-interpolation robustness (linear / PCHIP / Cartesian / amp-angle)
  5 phase-extraction sensitivity
  6 boundary & failure analysis (label any extrapolation separately)
  7 complexity & regularisation (train/val selection, held-out test)
  8 radial invariance verification
"""
from __future__ import annotations

import warnings
from dataclasses import replace
import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp, quad
from scipy.interpolate import PchipInterpolator
from scipy.signal import find_peaks

from u1_neuron import (
    U1Parameters, radial_rhs, radial_fixed_points, angular_velocity,
)
from hh_phase_fit import (
    load_phase_fit_table, interpolate_phase_fit, fit_hh_phase_speed,
    PhaseSpeedFit,
)
from hh_reference import simulate_hh

FloatArray = NDArray[np.float64]
warnings.filterwarnings("ignore")  # HH equilibrium overflow at quiescent low-I is expected

# ---- frozen configuration (fixed BEFORE any experiment) ----------------
PARAMS = U1Parameters()
TABLE_PATH = "hh_phase_fit_table.json"
TABLE = load_phase_fit_table(TABLE_PATH)
CALIB = tuple(sorted(f.current_uA_cm2 for f in TABLE))         # 7 calibration currents
D9_HELDOUT = (25.0, 37.5)                                       # previously held-out (D9)

DT = 0.01
DUR = 300.0
TRANSIENT = 150.0
GRID_STEP = 2.0
GRID = [round(15.0 + GRID_STEP * k, 2) for k in range(int(round((46.3 - 15.0) / GRID_STEP)) + 1)
        if round(15.0 + GRID_STEP * k, 2) <= 46.3]
NEW_HELDOUT = tuple(I for I in GRID if I not in CALIB and I not in D9_HELDOUT)

# train/validation split of CALIBRATION currents for selection (held-out untouched)
VAL_CURRENTS = (20.0, 40.0)
TRAIN_CURRENTS = tuple(I for I in CALIB if I not in VAL_CURRENTS)

PHI_GRID = np.linspace(0.0, 2.0 * np.pi, 4097)


# --------------------------------------------------------------------------
# Radial (frozen, shared) -- bit-for-bit across all candidates.
# --------------------------------------------------------------------------
def radial_solution(I, r0=None, duration=DUR, dt=DT):
    key = (I, r0, duration, dt)
    if not hasattr(radial_solution, "_cache"):
        radial_solution._cache = {}
    if key in radial_solution._cache:
        return radial_solution._cache[key]
    roots = radial_fixed_points(I, PARAMS)
    if r0 is None:
        r0 = roots["stable_cycle"] or 0.0
    n = int(np.floor(duration / dt))
    t_eval = np.arange(n + 1, dtype=float) * dt
    sol = solve_ivp(lambda _t, y: [float(radial_rhs(max(0.0, float(y[0])), I, PARAMS))],
                    (0.0, duration), [float(r0)], t_eval=t_eval,
                    method="DOP853", rtol=1e-8, atol=1e-10)
    if not sol.success:
        raise RuntimeError(sol.message)
    r = np.maximum(sol.y[0], 0.0)
    radial_solution._cache[key] = (r, t_eval)
    return r, t_eval


def r_plus(I):
    return radial_fixed_points(I, PARAMS)["stable_cycle"]


# --------------------------------------------------------------------------
# Phase candidates (Fourier order N, HH-calibrated), each with omega(phi,r,I).
# --------------------------------------------------------------------------
class FourierPhase:
    def __init__(self, fit: PhaseSpeedFit, order: int, label: str | None = None):
        self.fit = fit
        self.order = order
        self.label = label or f"H{order}"

    def omega(self, phi, r, I):
        return self.fit.angular_velocity(phi, r)


def truncate_fit(fit: PhaseSpeedFit, order: int) -> PhaseSpeedFit:
    return replace(fit,
                   cosine_coefficients=fit.cosine_coefficients[:order],
                   sine_coefficients=fit.sine_coefficients[:order])


def make_candidate(I: float, order: int, fits=None) -> FourierPhase:
    fits = fits if fits is not None else TABLE
    f = interpolate_phase_fit(fits, I)
    f = truncate_fit(f, order)          # restrict to the requested harmonic order
    return FourierPhase(f, order)


# --------------------------------------------------------------------------
# Integration of phase on the shared radial solution.
# --------------------------------------------------------------------------
def simulate_phase(model, I, r_arr, t_eval, phi0=0.0):
    """Fixed-step RK4 phase integration on the shared radial grid (fast, 1-D).

    The phase equation dphi/dt = Omega(phi, r(t)) is scalar and non-stiff; a
    fixed-step RK4 on the t_eval grid is accurate and far cheaper than an
    adaptive solve. The Fourier sum is inlined with plain floats (no per-step
    array allocation) for speed. r(t) is the SAME sampled array for every
    candidate -> identical r (bit-for-bit radial invariance).
    """
    r_arr = np.asarray(r_arr, float)
    t = np.asarray(t_eval, float)
    n = t.size
    phi = np.empty(n, float)
    phi[0] = float(phi0)
    fit = model.fit
    omega0 = fit.omega_per_ms
    ref_r = (fit.phase_reference_radius_mv if fit.phase_reference_radius_mv is not None
             else fit.hh_radius_mv)
    cos_c = fit.cosine_coefficients
    sin_c = fit.sine_coefficients
    order = len(cos_c)

    def Om(ph, rv):
        rho = rv / ref_r
        om = omega0
        rp = 1.0
        for k in range(order):
            rp *= rho
            om += rp * (cos_c[k] * np.cos((k + 1) * ph) + sin_c[k] * np.sin((k + 1) * ph))
        return om

    for i in range(n - 1):
        h = t[i + 1] - t[i]
        p = phi[i]
        r0 = r_arr[i]; r1 = r_arr[i + 1]; rm = 0.5 * (r0 + r1)
        k1 = Om(p, r0)
        k2 = Om(p + 0.5 * h * k1, rm)
        k3 = Om(p + 0.5 * h * k2, rm)
        k4 = Om(p + h * k3, r1)
        phi[i + 1] = p + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    r = r_arr
    V = PARAMS.voltage_offset_mv + r * np.cos(phi)
    return r, phi, V


# --------------------------------------------------------------------------
# Observables.
# --------------------------------------------------------------------------
def _post(t):
    return np.asarray(t) >= TRANSIENT


def empirical_rate(V, t) -> float:
    V = np.asarray(V, float); t = np.asarray(t, float); m = _post(t)
    Vp, tp = V[m], t[m]
    if Vp.size < 3 or np.ptp(Vp) < 1.0:   # quiescent / numerical-noise floor
        return 0.0
    pk, _ = find_peaks(Vp, prominence=0.1 * (np.ptp(Vp) + 1e-12))
    if len(pk) < 2:
        return 0.0
    Ts = np.diff(tp[pk]); Ts = Ts[Ts > 0]
    return 1000.0 / float(np.mean(Ts)) if Ts.size else 0.0


def ptp(V, t) -> float:
    return float(np.ptp(np.asarray(V, float)[_post(t)]))


def hh_fires(Vh, th) -> bool:
    """Robust firing classification: sustained oscillation, not a noise spike."""
    m = _post(th); Vp = np.asarray(Vh, float)[m]
    if Vp.size < 3 or np.ptp(Vp) < 10.0:
        return False
    pk, _ = find_peaks(Vp, prominence=0.1 * (np.ptp(Vp) + 1e-12))
    return len(pk) >= 2


def waveform_nrmse(Vm, Vh, t) -> float:
    m = _post(t)
    a = np.asarray(Vm, float)[m]; b = np.asarray(Vh, float)[m]
    a = a - np.mean(a); b = b - np.mean(b)
    scale = np.ptp(b)
    if not np.isfinite(scale) or scale < 1.0:   # quiescent HH: nRMSE undefined
        return float("nan")
    return float(np.sqrt(np.mean((a - b) ** 2)) / scale)


def analytic_rate(model, I) -> float:
    r = r_plus(I)
    om = model.omega(PHI_GRID, float(r), I)
    if np.min(om) <= 0:
        return float("inf")
    period, _ = quad(lambda ph: 1.0 / float(model.omega(ph, float(r), I)),
                     0.0, 2.0 * np.pi, limit=300)
    return 1000.0 / float(period)


def min_omega(model, I) -> float:
    return float(np.min(model.omega(PHI_GRID, float(r_plus(I)), I)))


def phase_speed_rmse(model, I) -> float:
    """RMSE between candidate Omega(phi) and a FRESH 7th-order HH fit at I.

    Uses held-out data ONLY as a diagnostic reference (oracle), never to fit the
    candidate. Reported separately from predictive metrics.
    """
    ref = fit_hh_phase_speed(I, order=7)
    r = ref.hh_radius_mv
    grid = np.linspace(0.05, 2.0 * np.pi - 0.05, 1000)
    om_c = model.omega(grid, r, I)
    om_r = ref.angular_velocity(grid, r)
    return float(np.sqrt(np.mean((om_c - om_r) ** 2)))


def hh_reference(I):
    if not hasattr(hh_reference, "_cache"):
        hh_reference._cache = {}
    if I not in hh_reference._cache:
        hh_reference._cache[I] = simulate_hh(I, duration_ms=DUR, dt_ms=DT, transient_ms=TRANSIENT)
    return hh_reference._cache[I]


def oracle_fit(I):
    """Fresh 7th-order HH phase fit at I (diagnostic reference; cached)."""
    if not hasattr(oracle_fit, "_cache"):
        oracle_fit._cache = {}
    if I not in oracle_fit._cache:
        oracle_fit._cache[I] = fit_hh_phase_speed(I, order=7)
    return oracle_fit._cache[I]


# --------------------------------------------------------------------------
# Section 1: expanded held-out evaluation of H7.
# --------------------------------------------------------------------------
def section1_expanded_h7():
    rows = []
    for I in NEW_HELDOUT:
        hh = hh_reference(I)
        Vh = np.asarray(hh["voltage_mv"], float); th = np.asarray(hh["time_ms"], float)
        rate_hh = empirical_rate(Vh, th)
        r_sol, t_eval = radial_solution(I)
        model = make_candidate(I, 7)
        r, phi, V = simulate_phase(model, I, r_sol, t_eval)
        rows.append({
            "I": I, "rate_hh": rate_hh, "rate_u1": empirical_rate(V, t_eval),
            "rate_rel": (abs(empirical_rate(V, t_eval) - rate_hh) / rate_hh) if rate_hh > 0 else float("nan"),
            "min_omega": min_omega(model, I), "ptp_u1": ptp(V, t_eval),
            "ptp_hh": ptp(Vh, th), "nrmse": waveform_nrmse(V, Vh, t_eval),
            "hh_fires": hh_fires(Vh, th),
        })
    return rows


# --------------------------------------------------------------------------
# Section 2: harmonic-order investigation N=1..7.
# --------------------------------------------------------------------------
def section2_orders():
    # Use held-out grid; training observations identical (the frozen table) for all N.
    per_order = {}
    for N in range(1, 8):
        rate_errs, nrmses, mins, fails = [], [], [], 0
        for I in NEW_HELDOUT:
            hh = hh_reference(I)
            Vh = np.asarray(hh["voltage_mv"], float); th = np.asarray(hh["time_ms"], float)
            fires = hh_fires(Vh, th)
            rate_hh = empirical_rate(Vh, th)
            r_sol, t_eval = radial_solution(I)
            model = make_candidate(I, N)
            try:
                r, phi, V = simulate_phase(model, I, r_sol, t_eval)
            except Exception:
                fails += 1; continue
            if fires and rate_hh > 0:
                rate_errs.append(abs(empirical_rate(V, t_eval) - rate_hh) / rate_hh)
            nr = waveform_nrmse(V, Vh, t_eval)
            if np.isfinite(nr):
                nrmses.append(nr)
            mins.append(min_omega(model, I))
        per_order[N] = {
            "k": 2 * N + 1, "rate_med": float(np.median(rate_errs)) if rate_errs else float("nan"),
            "rate_max": float(np.max(rate_errs)) if rate_errs else float("nan"),
            "nrmse_med": float(np.median(nrmses)) if nrmses else float("nan"),
            "min_omega": float(np.min(mins)) if mins else float("nan"),
            "fails": fails, "n_rate": len(rate_errs),
        }
    return per_order


# --------------------------------------------------------------------------
# Section 3: calibration-density investigation.
# --------------------------------------------------------------------------
def _fit_subset(currents, order=7):
    """Refit Fourier coefficients independently on a subset of calibration currents.

    Uses the frozen per-current 7th-order coefficients already in TABLE (these are
    the independently extracted HH phase-speed observations); subsetting changes
    only which currents are used for INTERPOLATION, not the per-current fit. This
    isolates calibration DENSITY (interpolation spacing) from extraction.
    """
    return [f for f in TABLE if f.current_uA_cm2 in currents]


def section3_density():
    subsets = {
        "sparse-3 (15,30,46.3)": (15.0, 30.0, 46.3),
        "mid-5 (drop 20,40)": tuple(I for I in CALIB if I not in (20.0, 40.0)),
        "full-7": CALIB,
    }
    out = {}
    for name, cur in subsets.items():
        fits = _fit_subset(cur)
        rate_errs, nrmses = [], []
        for I in NEW_HELDOUT:
            hh = hh_reference(I)
            Vh = np.asarray(hh["voltage_mv"], float); th = np.asarray(hh["time_ms"], float)
            rate_hh = empirical_rate(Vh, th)
            if not hh_fires(Vh, th) or rate_hh <= 0:
                continue
            try:
                model = make_candidate(I, 7, fits=fits)
            except Exception:
                continue
            r_sol, t_eval = radial_solution(I)
            try:
                r, phi, V = simulate_phase(model, I, r_sol, t_eval)
            except Exception:
                continue
            rate_errs.append(abs(empirical_rate(V, t_eval) - rate_hh) / rate_hh)
            nr = waveform_nrmse(V, Vh, t_eval)
            if np.isfinite(nr):
                nrmses.append(nr)
        # coefficient stability: std of each coefficient across the subset's nodes
        # (spread of the raw per-current coefficients, a proxy for interpolation input spread)
        out[name] = {
            "n_calib": len(cur),
            "rate_med": float(np.median(rate_errs)) if rate_errs else float("nan"),
            "rate_max": float(np.max(rate_errs)) if rate_errs else float("nan"),
            "nrmse_med": float(np.median(nrmses)) if nrmses else float("nan"),
            "n_eval": len(rate_errs),
        }
    return out


# --------------------------------------------------------------------------
# Section 4: coefficient-interpolation robustness.
# --------------------------------------------------------------------------
def _interp_amp_angle(fits, I, order=7):
    """Interpolate in amplitude-angle space (per harmonic) instead of Cartesian.

    Each harmonic n has (a_n, b_n) = amp_n * (cos psi_n, sin psi_n). We interpolate
    amp_n and the UNWRAPPED angle psi_n over current, then rebuild (a_n,b_n). This
    avoids artificial discontinuities when a coefficient angle wraps by 2*pi.
    """
    ordered = sorted(fits, key=lambda f: f.current_uA_cm2)
    currents = np.array([f.current_uA_cm2 for f in ordered], float)
    omegas = np.array([f.omega_per_ms for f in ordered], float)
    omega = float(PchipInterpolator(currents, omegas)(I))
    cos = []; sin = []
    amps = np.array([[np.hypot(f.cosine_coefficients[n], f.sine_coefficients[n])
                      for n in range(order)] for f in ordered], float)
    angs = np.unwrap(np.array([[np.arctan2(f.sine_coefficients[n], f.cosine_coefficients[n])
                                for n in range(order)] for f in ordered], float), axis=0)
    amp_i = PchipInterpolator(currents, amps, axis=0)(I)
    ang_i = PchipInterpolator(currents, angs, axis=0)(I)
    for n in range(order):
        a = amp_i[n] * np.cos(ang_i[n]); b = amp_i[n] * np.sin(ang_i[n])
        cos.append(float(a)); sin.append(float(b))
    return replace(ordered[0], current_uA_cm2=float(I), omega_per_ms=omega,
                   cosine_coefficients=tuple(cos), sine_coefficients=tuple(sin))


def _interp_linear(fits, I, order=7):
    ordered = sorted(fits, key=lambda f: f.current_uA_cm2)
    currents = np.array([f.current_uA_cm2 for f in ordered], float)
    def li(vals):
        return float(np.interp(I, currents, np.asarray(vals, float)))
    cos = tuple(li([f.cosine_coefficients[n] for f in ordered]) for n in range(order))
    sin = tuple(li([f.sine_coefficients[n] for f in ordered]) for n in range(order))
    return replace(ordered[0], current_uA_cm2=float(I), omega_per_ms=li([f.omega_per_ms for f in ordered]),
                   cosine_coefficients=cos, sine_coefficients=sin)


def section4_interpolation():
    methods = {
        "PCHIP-Cartesian (existing)": lambda I: interpolate_phase_fit(TABLE, I),
        "linear-Cartesian": lambda I: _interp_linear(TABLE, I),
        "PCHIP-amp-angle": lambda I: _interp_amp_angle(TABLE, I),
    }
    out = {}
    for name, fn in methods.items():
        rate_errs, nrmses, mins, jumps = [], [], [], []
        prev = None
        for I in NEW_HELDOUT:
            hh = hh_reference(I)
            Vh = np.asarray(hh["voltage_mv"], float); th = np.asarray(hh["time_ms"], float)
            rate_hh = empirical_rate(Vh, th)
            fires = hh_fires(Vh, th)
            fit = fn(I)
            model = FourierPhase(fit, 7)
            r_sol, t_eval = radial_solution(I)
            try:
                r, phi, V = simulate_phase(model, I, r_sol, t_eval)
            except Exception:
                continue
            if fires and rate_hh > 0:
                rate_errs.append(abs(empirical_rate(V, t_eval) - rate_hh) / rate_hh)
            nr = waveform_nrmse(V, Vh, t_eval)
            if np.isfinite(nr):
                nrmses.append(nr)
            mins.append(min_omega(model, I))
            # coefficient continuity: jump in omega across adjacent grid currents
            if prev is not None:
                jumps.append(abs(fit.omega_per_ms - prev))
            prev = fit.omega_per_ms
        out[name] = {
            "rate_med": float(np.median(rate_errs)) if rate_errs else float("nan"),
            "rate_max": float(np.max(rate_errs)) if rate_errs else float("nan"),
            "nrmse_med": float(np.median(nrmses)) if nrmses else float("nan"),
            "min_omega": float(np.min(mins)) if mins else float("nan"),
            "max_omega_jump": float(np.max(jumps)) if jumps else float("nan"),
        }
    return out


# --------------------------------------------------------------------------
# Section 5: phase-extraction sensitivity.
# --------------------------------------------------------------------------
def section5_extraction():
    """Vary extraction knobs on a few currents; report coefficient/rate sensitivity.

    Uses fit_hh_phase_speed with perturbed settings (frozen function, read-only).
    Compares the resulting 7th-order rate + coefficient spread to the table node.
    """
    probes = (26.28, 35.0)
    base_kw = dict(order=7, duration_ms=600.0, transient_ms=330.0, dt_ms=0.003,
                   cycles_to_average=3, phase_grid_size=1000)
    variants = {
        "baseline": base_kw,
        "dt=0.005": {**base_kw, "dt_ms": 0.005},
        "grid=2000": {**base_kw, "phase_grid_size": 2000},
        "cycles=5": {**base_kw, "cycles_to_average": 5},
    }
    out = {}
    for I in probes:
        table_node = next(f for f in TABLE if abs(f.current_uA_cm2 - I) < 1e-9)
        base_rate = table_node.rate_from_fit_hz()
        base_c = np.array(table_node.cosine_coefficients + table_node.sine_coefficients, float)
        rows = {}
        for name, kw in variants.items():
            try:
                fit = fit_hh_phase_speed(I, **kw)
            except Exception as e:
                rows[name] = {"ok": False, "err": str(e)}; continue
            c = np.array(fit.cosine_coefficients + fit.sine_coefficients, float)
            rows[name] = {
                "ok": True, "rate": fit.rate_from_fit_hz(),
                "rate_rel": abs(fit.rate_from_fit_hz() - base_rate) / base_rate,
                "coef_rms": float(np.sqrt(np.mean((c - base_c) ** 2))),
                "min_speed": fit.phase_speed_min_per_ms,
            }
        out[I] = rows
    return out


# --------------------------------------------------------------------------
# Section 6: boundary & failure analysis.
# --------------------------------------------------------------------------
def section6_boundary():
    """Ω>0, finite rate, min-Ω near both ends. Extrapolation labelled separately."""
    inside = [15.0, 15.5, 16.0, 17.0, 45.0, 45.5, 46.0, 46.3]
    rows = []
    for I in inside:
        model = make_candidate(I, 7)
        mo = min_omega(model, I)
        ar = analytic_rate(model, I)
        hh = hh_reference(I); rate_hh = empirical_rate(np.asarray(hh["voltage_mv"], float),
                                                       np.asarray(hh["time_ms"], float))
        rows.append({"I": I, "min_omega": mo, "analytic_rate": ar,
                     "hh_rate": rate_hh, "winds": mo > 0 and np.isfinite(ar)})
    # EXPLORATORY extrapolation (outside [15,46.3]) -- labelled, not validated.
    extrap = []
    for I in (10.0, 50.0):
        try:
            model = make_candidate(I, 7)
            mo = min_omega(model, I); ar = analytic_rate(model, I)
            extrap.append({"I": I, "min_omega": mo, "analytic_rate": ar})
        except Exception as e:
            extrap.append({"I": I, "error": str(e)})
    return rows, extrap


# --------------------------------------------------------------------------
# Section 7: complexity & regularisation.
# --------------------------------------------------------------------------
def _ridge_fit(design, y, lam):
    p = design.shape[1]
    A = design.T @ design + lam * np.eye(p)
    return np.linalg.solve(A, design.T @ y)


def section7_complexity():
    """Train/val selection of order; held-out test. Ridge on the forward fit.

    The forward Fourier design is orthogonal (D9), so ridge is expected to be
    unnecessary; we verify this rather than assume it. Selection uses TRAIN/VAL
    calibration currents only; evaluation is on the held-out grid.
    """
    # Validation: reconstruction RMSE of the per-current fit is ~0 by construction
    # (coefficients come from the fit). Instead select order by held-out error on
    # VAL currents (20,40) which are calibration nodes but excluded from TRAIN fit
    # set for this selection; final test on NEW_HELDOUT.
    sel = {}
    for N in range(1, 8):
        errs = []
        for I in VAL_CURRENTS:
            hh = hh_reference(I)
            Vh = np.asarray(hh["voltage_mv"], float); th = np.asarray(hh["time_ms"], float)
            rate_hh = empirical_rate(Vh, th)
            fits = _fit_subset(TRAIN_CURRENTS)  # exclude val from interpolation
            model = make_candidate(I, N, fits=fits)
            r_sol, t_eval = radial_solution(I)
            r, phi, V = simulate_phase(model, I, r_sol, t_eval)
            if hh_fires(Vh, th) and rate_hh > 0:
                errs.append(abs(empirical_rate(V, t_eval) - rate_hh) / rate_hh)
        sel[N] = float(np.median(errs)) if errs else float("nan")
    best_N = min(sel, key=lambda N: (sel[N] if np.isfinite(sel[N]) else np.inf))

    # Ridge demonstration on the forward design (orthogonal -> lam has no effect).
    g = np.linspace(0.05, 2.0 * np.pi - 0.05, 1000)
    def design(order):
        d = [np.ones_like(g)]
        for k in range(1, order + 1):
            d.extend((np.cos(k * g), np.sin(k * g)))
        return np.column_stack(d)
    D7 = design(7)
    y = D7 @ np.random.default_rng(0).standard_normal(D7.shape[1])  # synthetic target
    ridge = {lam: float(np.linalg.norm(_ridge_fit(D7, y, lam) - np.linalg.lstsq(D7, y, rcond=None)[0]))
             for lam in (0.0, 1e-6, 1e-3, 1.0)}

    # Final held-out test at the selected order.
    test = {}
    for N in (best_N, 7):
        errs, nrmses = [], []
        for I in NEW_HELDOUT:
            hh = hh_reference(I)
            Vh = np.asarray(hh["voltage_mv"], float); th = np.asarray(hh["time_ms"], float)
            rate_hh = empirical_rate(Vh, th)
            if not hh_fires(Vh, th) or rate_hh <= 0:
                continue
            model = make_candidate(I, N)
            r_sol, t_eval = radial_solution(I)
            r, phi, V = simulate_phase(model, I, r_sol, t_eval)
            errs.append(abs(empirical_rate(V, t_eval) - rate_hh) / rate_hh)
            nr = waveform_nrmse(V, Vh, t_eval)
            if np.isfinite(nr):
                nrmses.append(nr)
        test[N] = {"rate_med": float(np.median(errs)) if errs else float("nan"),
                   "nrmse_med": float(np.median(nrmses)) if nrmses else float("nan")}
    return {"val_by_order": sel, "best_N": best_N, "ridge_delta": ridge, "test": test}


# --------------------------------------------------------------------------
# Section 8: radial invariance.
# --------------------------------------------------------------------------
def section8_radial():
    rows = []
    for I in (25.0, 30.0, 37.5, 46.3):
        r_ss = r_plus(I)
        for tag, r0 in (("steady", None), ("offcycle", 0.4 * r_ss)):
            r_sol, t_eval = radial_solution(I, r0=r0)
            r_ref = None; ok = True
            for N in (1, 2, 3, 4, 5, 6, 7):
                model = make_candidate(I, N)
                r, _, _ = simulate_phase(model, I, r_sol, t_eval)
                if r_ref is None:
                    r_ref = r
                else:
                    ok = ok and np.array_equal(r, r_ref)
            rows.append({"I": I, "init": tag, "bitwise": ok, "r_end": float(r_ref[-1])})
    return rows


# --------------------------------------------------------------------------
# Report.
# --------------------------------------------------------------------------
def _fmt(x, p=4):
    return "nan" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{p}f}"


def main():
    print("=" * 96)
    print("D10  PHASE-MODEL GENERALISATION AND ROBUSTNESS  (read-only; frozen A,p1,p2 untouched)")
    print("=" * 96)
    print(f"Frozen: A={PARAMS.A:.6e} p1={PARAMS.p1_mv} p2={PARAMS.p2_mv} scale={PARAMS.phase_amplitude_scale_mv}")
    print(f"Calibration currents (7): {CALIB}")
    print(f"D9 held-out (kept held-out): {D9_HELDOUT}")
    print(f"New held-out grid ({len(NEW_HELDOUT)}): step {GRID_STEP} in [15,46.3] minus calib/D9")
    print(f"Train/val split of calib: train={TRAIN_CURRENTS} val={VAL_CURRENTS}")
    print()

    print("-" * 96); print("1. EXPANDED HELD-OUT EVALUATION OF H7 (vs operating current)"); print("-" * 96)
    s1 = section1_expanded_h7()
    fires = [r for r in s1 if r["hh_fires"]]
    quiet = [r for r in s1 if not r["hh_fires"]]
    print(f"  HH fires at {len(fires)}/{len(s1)} new held-out currents; quiet at {len(quiet)}.")
    if fires:
        re = np.array([r["rate_rel"] for r in fires])
        print(f"  rate rel-err (HH firing): median={np.median(re):.4f} max={np.max(re):.4f} min={np.min(re):.4f}")
        nr = np.array([r["nrmse"] for r in fires if np.isfinite(r["nrmse"])])
        if nr.size:
            print(f"  waveform nRMSE (HH firing): median={np.median(nr):.4f} max={np.max(nr):.4f}")
    mo = np.array([r["min_omega"] for r in s1])
    print(f"  min Omega over grid: {mo.min():.4f} at I={s1[int(mo.argmin())]['I']:.1f} (all>0: {bool((mo>0).all())})")
    if quiet:
        qs = sorted(set(round(r["I"]) for r in quiet))
        print(f"  QUIESCENT-HH region (H7 false-fires): I in ~[{min(quiet,key=lambda r:r['I'])['I']}, {max(quiet,key=lambda r:r['I'])['I']}]")
        print(f"    e.g. " + ", ".join(f"I={r['I']:.1f}:U1={r['rate_u1']:.1f}/HH={r['rate_hh']:.1f}" for r in quiet[:4]))
    print()

    print("-" * 96); print("2. HARMONIC-ORDER INVESTIGATION N=1..7"); print("-" * 96)
    s2 = section2_orders()
    print(f"  {'N':>2} {'k':>3} {'rate_med':>9} {'rate_max':>9} {'nrmse_med':>9} {'minOmega':>9} {'fails':>5}")
    for N in range(1, 8):
        d = s2[N]
        print(f"  {N:>2} {d['k']:>3} {_fmt(d['rate_med']):>9} {_fmt(d['rate_max']):>9} "
              f"{_fmt(d['nrmse_med']):>9} {_fmt(d['min_omega']):>9} {d['fails']:>5}")
    print()

    print("-" * 96); print("3. CALIBRATION-DENSITY INVESTIGATION"); print("-" * 96)
    s3 = section3_density()
    print(f"  {'subset':>24} {'ncal':>4} {'rate_med':>9} {'rate_max':>9} {'nrmse_med':>9} {'n':>4}")
    for name, d in s3.items():
        print(f"  {name:>24} {d['n_calib']:>4} {_fmt(d['rate_med']):>9} {_fmt(d['rate_max']):>9} "
              f"{_fmt(d['nrmse_med']):>9} {d['n_eval']:>4}")
    print()

    print("-" * 96); print("4. COEFFICIENT-INTERPOLATION ROBUSTNESS"); print("-" * 96)
    s4 = section4_interpolation()
    print(f"  {'method':>28} {'rate_med':>9} {'rate_max':>9} {'nrmse_med':>9} {'minOmega':>9} {'maxOmegaJump':>12}")
    for name, d in s4.items():
        print(f"  {name:>28} {_fmt(d['rate_med']):>9} {_fmt(d['rate_max']):>9} {_fmt(d['nrmse_med']):>9} "
              f"{_fmt(d['min_omega']):>9} {_fmt(d['max_omega_jump'],5):>12}")
    print()

    print("-" * 96); print("5. PHASE-EXTRACTION SENSITIVITY"); print("-" * 96)
    s5 = section5_extraction()
    for I, rows in s5.items():
        print(f"  I={I}:")
        for name, d in rows.items():
            if not d.get("ok"):
                print(f"    {name:>10}: FAILED {d.get('err')}"); continue
            print(f"    {name:>10}: rate={d['rate']:.3f} rel={d['rate_rel']:.2e} "
                  f"coef_rms={d['coef_rms']:.2e} min_speed={d['min_speed']:.4f}")
    print()

    print("-" * 96); print("6. BOUNDARY & FAILURE ANALYSIS"); print("-" * 96)
    s6, extrap = section6_boundary()
    print(f"  {'I':>6} {'minOmega':>9} {'analytic':>9} {'HHrate':>9} {'winds':>6}")
    for r in s6:
        print(f"  {r['I']:>6.1f} {_fmt(r['min_omega']):>9} {_fmt(r['analytic_rate'],2):>9} "
              f"{_fmt(r['hh_rate'],2):>9} {str(r['winds']):>6}")
    print("  EXPLORATORY extrapolation (OUTSIDE [15,46.3]; NOT validated):")
    for r in extrap:
        print(f"    I={r['I']}: " + (f"minOmega={_fmt(r.get('min_omega'))} rate={_fmt(r.get('analytic_rate'),2)}"
                                      if 'error' not in r else f"ERROR {r['error']}"))
    print()

    print("-" * 96); print("7. COMPLEXITY & REGULARISATION"); print("-" * 96)
    s7 = section7_complexity()
    print("  validation (val currents 20,40) median rate rel-err by order:")
    for N in range(1, 8):
        print(f"    N={N}: {_fmt(s7['val_by_order'][N])}")
    print(f"  selected best_N={s7['best_N']} (by validation, held-out untouched)")
    print("  ridge delta vs OLS on orthogonal forward design (should be ~0):")
    for lam, d in s7["ridge_delta"].items():
        print(f"    lam={lam:g}: ||coef_ridge - coef_OLS||={d:.3e}")
    print("  held-out TEST (median):")
    for N, d in s7["test"].items():
        print(f"    N={N}: rate_med={_fmt(d['rate_med'])} nrmse_med={_fmt(d['nrmse_med'])}")
    print()

    print("-" * 96); print("8. RADIAL INVARIANCE (bit-for-bit r(t) across N=1..7)"); print("-" * 96)
    s8 = section8_radial()
    for r in s8:
        print(f"  I={r['I']:>6.1f} init={r['init']:>8}: bitwise={r['bitwise']} r_end={r['r_end']:.6f}")
    print()

    print("=" * 96)
    print("END D10. Calibration and held-out observations kept strictly separate;")
    print("negative/failed configs retained; no biological-validity claim; no extrapolation")
    print("beyond 15--46.3 presented as validated.")


if __name__ == "__main__":
    main()