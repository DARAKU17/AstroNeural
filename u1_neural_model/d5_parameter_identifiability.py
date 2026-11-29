"""D5: parameter identifiability, sensitivity, and robustness audit (read-only).

This script imports the frozen U(1) model and calibration modules but never
modifies them. It performs a *mathematical + numerical* audit of how the model
parameters influence observable behaviour, whether distinct parameter sets are
distinguishable, and which conclusions survive calibration uncertainty.

Scope (frozen evidence, not modified):
    u1_neuron.py, hh_reference.py, hh_phase_fit.py, hh_phase_fit_table.json,
    radial_audit.py, build_phase_fit_table.py, eq19_fitting_audit.py,
    d3_*.py, d4_*.py.

Model recap (frozen):
    radial:  rdot = A r [r^2 + (3s-p1-p2) r + Q0(s)],  Q0=p1p2-2(p1+p2)s+3s^2
    phase:   phidot = omega(I) + sum_n |c_n|(r/scale)^n cos(n phi + arg c_n)
    s(I) = a + b I + c ln I  (published Eq. 19)

Analytic results established here (proven, not fitted):
  * Non-zero radial fixed points r± = 1/2[(p1+p2-3s) ± sqrt(D)],
    D = (p1-p2)^2 + 2(p1+p2)s - 3 s^2.
  * r± depend on (p1,p2) ONLY through sigma1 = p1+p2 and delta2 = (p1-p2)^2.
    => the identifiable parameter combinations are (sigma1, delta2), not p1,p2.
  * dr±/dA = 0 at steady state => A is structurally non-identifiable from any
    steady-state observable (amplitude, rate, omega_min); it only sets the
    transient relaxation time.
  * Boundary s* solves Q0(s*)=0 (independent of A); boundary current
    I* = s^{-1}(s*) moves with (p1,p2) through (sigma1, delta2).

No model change; no invented uncertainty distributions; no validation claim.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from u1_neuron import (
    U1Parameters,
    s_of_current,
    radial_fixed_points,
    angular_velocity,
    firing_period_ms,
)

P = U1Parameters()
P1, P2 = P.p1_mv, P.p2_mv
A = P.A
SCALE = P.phase_amplitude_scale_mv

# Probe currents (uA/cm^2) for local sensitivity / identifiability.
I0 = 26.28
PROBE = np.array([15.0, 20.0, 26.28, 30.0, 35.0, 40.0, 46.3])


# --------------------------------------------------------------------------
# Analytic fixed-point branches and derivatives (proven).
# --------------------------------------------------------------------------
def sigma1(p1: float, p2: float) -> float:
    return p1 + p2


def delta2(p1: float, p2: float) -> float:
    return (p1 - p2) ** 2


def disc_of_s(s: float, p1: float = P1, p2: float = P2) -> float:
    """D(s) = (p1-p2)^2 + 2(p1+p2)s - 3 s^2  (Eq. 14 discriminant)."""
    return (p1 - p2) ** 2 + 2.0 * (p1 + p2) * s - 3.0 * s * s


def r_plus(s: float, p1: float = P1, p2: float = P2) -> float:
    """Stable non-zero radial fixed point r+(s); analytic."""
    D = disc_of_s(s, p1, p2)
    if D < 0:
        return float("nan")
    return 0.5 * ((p1 + p2 - 3.0 * s) + np.sqrt(D))


def r_minus(s: float, p1: float = P1, p2: float = P2) -> float:
    """Unstable non-zero radial fixed point r-(s); analytic."""
    D = disc_of_s(s, p1, p2)
    if D < 0:
        return float("nan")
    return 0.5 * ((p1 + p2 - 3.0 * s) - np.sqrt(D))


def drplus_ds(s: float, p1: float = P1, p2: float = P2) -> float:
    """d r+/ds analytic: -3/2 + (p1+p2-3s)/(2 sqrt(D))."""
    D = disc_of_s(s, p1, p2)
    if D <= 0:
        return float("nan")
    u = p1 + p2 - 3.0 * s
    return -1.5 + u / (2.0 * np.sqrt(D))


def drplus_dp1(s: float, p1: float = P1, p2: float = P2) -> float:
    """d r+/d p1 analytic: 1/2 [1 + (p1-p2+s)/sqrt(D)]."""
    D = disc_of_s(s, p1, p2)
    if D <= 0:
        return float("nan")
    return 0.5 * (1.0 + (p1 - p2 + s) / np.sqrt(D))


def drplus_dp2(s: float, p1: float = P1, p2: float = P2) -> float:
    """d r+/d p2 analytic: 1/2 [1 + (s-(p1-p2))/sqrt(D)]."""
    D = disc_of_s(s, p1, p2)
    if D <= 0:
        return float("nan")
    return 0.5 * (1.0 + (s - (p1 - p2)) / np.sqrt(D))


def q0(s: float, p1: float = P1, p2: float = P2) -> float:
    return p1 * p2 - 2.0 * (p1 + p2) * s + 3.0 * s * s


def boundary_s(p1: float = P1, p2: float = P2) -> tuple[float, float]:
    """Q0(s*)=0 roots (rest stability changes); independent of A."""
    roots = np.roots([3.0, -2.0 * (p1 + p2), p1 * p2])
    return float(min(roots)), float(max(roots))


def ds_dI(I: float) -> float:
    """ds/dI = b + c/I for the published s(I)."""
    return 0.146443 + 6.70533 / I


def invert_s(target_s: float) -> list[float]:
    grid = np.geomspace(0.5, 800.0, 6000)
    vals = np.array([s_of_current(float(x)) - target_s for x in grid])
    out = []
    for i in range(len(grid) - 1):
        if vals[i] == 0.0 or vals[i] * vals[i + 1] < 0:
            out.append(brentq(lambda x: s_of_current(x) - target_s, grid[i], grid[i + 1]))
    return out


def boundary_currents(p1: float = P1, p2: float = P2) -> list[tuple[float, float]]:
    lo, hi = boundary_s(p1, p2)
    return [(lo, invert_s(lo)), (hi, invert_s(hi))]


# --------------------------------------------------------------------------
# Observables (all read-only evaluations of the frozen model).
# --------------------------------------------------------------------------
def omega_min_at(I: float, p1: float = P1, p2: float = P2) -> float:
    s = s_of_current(I)
    r = r_plus(s, p1, p2)
    if not np.isfinite(r):
        return float("nan")
    grid = np.linspace(0.0, 2.0 * np.pi, 4097)
    return float(np.min(angular_velocity(grid, r, I, P)))


def rate_hz_at(I: float, p1: float = P1, p2: float = P2) -> float:
    """Firing rate from the frozen second-order phase model (read-only)."""
    s = s_of_current(I)
    r = r_plus(s, p1, p2)
    if not np.isfinite(r):
        return float("nan")
    grid = np.linspace(0.0, 2.0 * np.pi, 4097)
    if np.min(angular_velocity(grid, r, I, P)) <= 0:
        return float("nan")
    try:
        T = firing_period_ms(I, r_mv=r, params=P)
    except ValueError:
        return float("nan")
    return 1000.0 / T


def observable_vector(p1: float, p2: float, currents=PROBE):
    """Stack of observables used for the identifiability Jacobian.

    Components: stable amplitude r+ at each probe current, plus the firing
    rate at I0. (Unstable branch and omega_min are reported separately.)
    """
    amps = [r_plus(s_of_current(float(I)), p1, p2) for I in currents]
    rate = rate_hz_at(I0, p1, p2)
    return np.array(amps + [rate], dtype=float)


# --------------------------------------------------------------------------
# Finite-difference supplements (independently checked against analytic).
# --------------------------------------------------------------------------
def fd_derivative(func, x, h=1e-6):
    return (func(x + h) - func(x - h)) / (2.0 * h)


# --------------------------------------------------------------------------
# 1. Parameter provenance register (data, not a fit).
# --------------------------------------------------------------------------
def provenance_register():
    return [
        # name, role, source, class, units, domain, deps, observables
        ("A", "radial relaxation prefactor (time scale)",
         "calibrated from radial_relaxation_time_ms=1.0 at s=0; NOT in paper text",
         "internally calibrated", "1/(mV^2 ms)", "A<0",
         "p1,p2,tau_r", "transient only (NOT steady amplitude/rate)"),
        ("p1", "radial polynomial param (stable scale)",
         "printed Eq. (13) fit", "published", "mV", "p1>p2>0",
         "p2", "r+, r-, boundaries"),
        ("p2", "radial polynomial param", "printed Eq. (13) fit",
         "published", "mV", "0<p2<p1", "p1", "r+, r-, boundaries"),
        ("s(I)", "current->radial map", "printed Eq. (19) a,b,c",
         "published", "mV", "I>0", "I", "r+, boundaries"),
        ("omega(I)", "baseline angular velocity", "printed Eq. (20)",
         "published", "rad/ms", "I in fit range", "I", "rate, omega_min, waveform"),
        ("c1(I)", "1st phase harmonic", "printed Eq. (20)",
         "published", "rad/ms", "I in fit range", "I", "rate, omega_min, waveform"),
        ("c2(I)", "2nd phase harmonic", "printed Eq. (20)",
         "published", "rad/ms", "I in fit range", "I", "rate, omega_min, waveform"),
        ("a_n,b_n (n=3..7)", "higher phase harmonics",
         "independently HH-fitted (hh_phase_fit_table.json)", "calibrated (HH-derived)",
         "rad/ms", "I in [15,46.3]", "HH trace", "waveform, rate (calibrated)"),
        ("Vmid", "voltage reconstruction offset",
         "HH cycle midpoint (table hh_voltage_midpoint_mv)", "calibrated (HH-derived)",
         "mV", "per current", "HH trace", "voltage waveform offset"),
        ("phase_amplitude_scale_mv", "radial normalization for phase",
         "implementation convention (=p1)", "numerically selected", "mV", ">0",
         "p1", "rate, omega_min"),
        ("radial_relaxation_time_ms", "sets A", "provisional choice (=1.0)",
         "assumed", "ms", ">0", "-", "transient only"),
        ("PCHIP interp", "current interpolation of fits",
         "monotone cubic (scipy)", "numerically selected", "-", "within table range",
         "table nodes", "interpolated observables"),
    ]


# --------------------------------------------------------------------------
# 2. Local sensitivity (analytic + finite-difference check).
# --------------------------------------------------------------------------
def sensitivity_table():
    rows = []
    for I in PROBE:
        s = s_of_current(float(I))
        r = r_plus(s)
        rows.append({
            "I": float(I), "s": s, "r_plus": r,
            "dr_ds": drplus_ds(s),
            "dr_dp1": drplus_dp1(s),
            "dr_dp2": drplus_dp2(s),
            "dr_dA": 0.0,
        })
    return rows


def fd_crosscheck():
    """Compare analytic dr+/ds, dr+/dp1, dr+/dp2 to central differences."""
    out = []
    for I in PROBE:
        s = s_of_current(float(I))
        h = 1e-6
        a_ds = drplus_ds(s)
        n_ds = fd_derivative(lambda ss: r_plus(ss), s, h)
        a_p1 = drplus_dp1(s)
        n_p1 = fd_derivative(lambda pp: r_plus(s, pp, P2), P1, h)
        a_p2 = drplus_dp2(s)
        n_p2 = fd_derivative(lambda pp: r_plus(s, P1, pp), P2, h)
        out.append({"I": float(I), "ds": abs(a_ds - n_ds),
                    "dp1": abs(a_p1 - n_p1), "dp2": abs(a_p2 - n_p2)})
    return out


def normalized_sensitivities():
    """Logarithmic (normalized) sensitivities (p/x)(dx/dp) at I0."""
    s = s_of_current(I0)
    r = r_plus(s)
    return {
        "s wrt p1": (P1 / r) * drplus_dp1(s),
        "s wrt p2": (P2 / r) * drplus_dp2(s),
        "s wrt s": (s / r) * drplus_ds(s),
        "s wrt A": 0.0,
    }


# --------------------------------------------------------------------------
# 3. Identifiability (structural vs practical).
# --------------------------------------------------------------------------
def identifiability_jacobian():
    """Jacobian d(obs)/d(p1,p2) at the printed parameters (2 columns)."""
    base = observable_vector(P1, P2)
    h = 1e-6
    d_p1 = (observable_vector(P1 + h, P2) - observable_vector(P1 - h, P2)) / (2 * h)
    d_p2 = (observable_vector(P1, P2 + h) - observable_vector(P1, P2 - h)) / (2 * h)
    J = np.column_stack([d_p1, d_p2])
    return base, J


def a_independence_check():
    """Show steady-state observables are invariant to A (structural)."""
    base = observable_vector(P1, P2)
    pert = observable_vector(P1, P2)  # A does not enter observable_vector at all
    # Directly verify r+ and rate are A-independent by construction:
    s = s_of_current(I0)
    r_default = r_plus(s)
    # r_plus has no A argument; confirm frozen radial_fixed_points is A-free too.
    rf = radial_fixed_points(I0, P)
    return {
        "r_plus_default": r_default,
        "r_plus_stable_from_frozen": rf["stable_cycle"],
        "max_abs_diff": abs(base - pert).max(),
        "note": "observable_vector() never references A; dr+/dA=0 analytically",
    }


def degenerate_pair():
    """Construct a nearby (p1,p2) that nearly matches observables.

    Move along the smallest-singular-value direction of J (the least-
    observable combination). This is a *practical* near-degeneracy, not a
    claim of exact structural non-identifiability.
    """
    base, J = identifiability_jacobian()
    U, S, Vt = np.linalg.svd(J, full_matrices=False)
    v_min = Vt[-1]            # parameter direction least seen by observables
    step = 0.5                 # exploratory step size in (p1,p2) units (mV)
    p1_new, p2_new = P1 + step * v_min[0], P2 + step * v_min[1]
    if p1_new <= p2_new or p2_new <= 0:
        step = -step
        p1_new, p2_new = P1 + step * v_min[0], P2 + step * v_min[1]
    obs_new = observable_vector(p1_new, p2_new)
    rel = np.linalg.norm(obs_new - base) / np.linalg.norm(base)
    return {
        "sigma": S.tolist(),
        "cond": float(S[0] / S[-1]),
        "v_min": v_min.tolist(),
        "p1_new": float(p1_new), "p2_new": float(p2_new),
        "sigma1_old": sigma1(P1, P2), "sigma1_new": sigma1(p1_new, p2_new),
        "delta2_old": delta2(P1, P2), "delta2_new": delta2(p1_new, p2_new),
        "rel_obs_change": float(rel),
    }


def identifiable_combinations_check():
    """Verify r+ depends on (p1,p2) only via sigma1 and delta2.

    Build two distinct (p1,p2) with identical (sigma1, delta2) is impossible
    (the map is a bijection on p1>p2>0); instead verify the analytic identity
    r+(s;p1,p2) == r+(s; sigma1, delta2) by re-expressing D and u.
    """
    s = s_of_current(I0)
    sig = sigma1(P1, P2)
    d2 = delta2(P1, P2)
    # Reconstruct r+ from (sigma1, delta2) alone:
    D_from_combo = d2 + 2.0 * sig * s - 3.0 * s * s
    r_from_combo = 0.5 * ((sig - 3.0 * s) + np.sqrt(D_from_combo))
    return {
        "r_plus_direct": r_plus(s),
        "r_plus_from_sigma_delta": float(r_from_combo),
        "abs_diff": abs(r_plus(s) - r_from_combo),
        "sigma1": sig, "delta2": d2,
    }


def s_compensation():
    """If s(I) were free, a change in p1 can be offset by a change in s.

    Holding r+ fixed: dr+ = (dr+/dp1) dp1 + (dr+/ds) ds = 0
    => ds/dp1 = -(dr+/dp1)/(dr+/ds). This is the radial<->s confounding slope.
    """
    s = s_of_current(I0)
    return {
        "ds_dp1": -drplus_dp1(s) / drplus_ds(s),
        "ds_dp2": -drplus_dp2(s) / drplus_ds(s),
        "note": "nonzero => (p1,p2) and s(I) are confounded if s is also free",
    }


# --------------------------------------------------------------------------
# Phase-coefficient identifiability from firing rate alone.
# --------------------------------------------------------------------------
def _period_from_coeffs(omega, c1, c2, r, scale, n_grid=20001):
    """Period T = int_0^2pi dphi/Omega with EXPLICIT coefficients (analysis)."""
    phi = np.linspace(0.0, 2.0 * np.pi, n_grid)
    rho = r / scale
    Om = (omega + abs(c1) * rho * np.cos(phi + np.angle(c1))
          + abs(c2) * rho ** 2 * np.cos(2.0 * phi + np.angle(c2)))
    if np.min(Om) <= 0:
        return float("nan")
    integrand = 1.0 / Om
    trap = getattr(np, "trapezoid", None) or np.trapz
    return float(trap(integrand, phi))


def phase_rate_gradient():
    """d(rate)/d(omega,|c1|,arg c1,|c2|,arg c2) at I0 from ONE rate value.

    Demonstrates that a single firing-rate measurement gives only ONE scalar
    constraint on FIVE phase parameters => structurally underdetermined.
    """
    from u1_neuron import phase_coefficients
    cf = phase_coefficients(I0)
    r = r_plus(s_of_current(I0))
    omega0, c1, c2 = cf.omega_per_ms, cf.c1, cf.c2
    a1, p1_ = abs(c1), np.angle(c1)
    a2, p2_ = abs(c2), np.angle(c2)

    def rate(om, A1, P1_, A2, P2_):
        cc1 = A1 * np.exp(1j * P1_)
        cc2 = A2 * np.exp(1j * P2_)
        T = _period_from_coeffs(om, cc1, cc2, r, SCALE)
        return 1000.0 / T

    base = rate(omega0, a1, p1_, a2, p2_)
    h = 1e-6
    grad = np.array([
        (rate(omega0 + h, a1, p1_, a2, p2_) - rate(omega0 - h, a1, p1_, a2, p2_)) / (2 * h),
        (rate(omega0, a1 + h, p1_, a2, p2_) - rate(omega0, a1 - h, p1_, a2, p2_)) / (2 * h),
        (rate(omega0, a1, p1_ + h, a2, p2_) - rate(omega0, a1, p1_ - h, a2, p2_)) / (2 * h),
        (rate(omega0, a1, p1_, a2 + h, p2_) - rate(omega0, a1, p1_, a2 - h, p2_)) / (2 * h),
        (rate(omega0, a1, p1_, a2, p2_ + h) - rate(omega0, a1, p1_, a2, p2_ - h)) / (2 * h),
    ])
    return {"rate0": base, "grad": grad, "rank": int(np.linalg.matrix_rank(grad.reshape(1, -1)))}


# --------------------------------------------------------------------------
# 4. Calibration robustness (explicit exploratory perturbations).
# --------------------------------------------------------------------------
def robustness_scan(rel=0.01):
    """Perturb (p1,p2) by +/- rel (fraction), report boundary & r+ movement.

    rel is an EXPLORATORY range, not an estimated uncertainty distribution.
    """
    base_lo, base_hi = boundary_s(P1, P2)
    base_r = r_plus(s_of_current(I0))
    rows = []
    for label, p1, p2 in (
        ("nominal", P1, P2),
        ("p1 +1%", P1 * (1 + rel), P2),
        ("p1 -1%", P1 * (1 - rel), P2),
        ("p2 +1%", P1, P2 * (1 + rel)),
        ("p2 -1%", P1, P2 * (1 - rel)),
        ("both +1%", P1 * (1 + rel), P2 * (1 + rel)),
        ("both -1%", P1 * (1 - rel), P2 * (1 - rel)),
    ):
        lo, hi = boundary_s(p1, p2)
        r = r_plus(s_of_current(I0), p1, p2)
        rows.append({
            "label": label, "p1": p1, "p2": p2,
            "s_lo": lo, "s_hi": hi,
            "r_plus": r,
            "d_s_lo": lo - base_lo, "d_s_hi": hi - base_hi,
            "d_r": r - base_r,
        })
    return rows


def boundary_current_sensitivity():
    """dI*/dp1, dI*/dp2 via implicit Q0 + s(I) chain rule (analytic)."""
    out = []
    for s_star, _ in boundary_currents():
        I_star = invert_s(s_star)[0]
        # ds*/dp1 = -(dQ0/dp1)/(dQ0/ds); dQ0/dp1=p2-2s, dQ0/ds=6s-2(p1+p2)
        dQ0_dp1 = P2 - 2.0 * s_star
        dQ0_dp2 = P1 - 2.0 * s_star
        dQ0_ds = 6.0 * s_star - 2.0 * (P1 + P2)
        ds_dp1 = -dQ0_dp1 / dQ0_ds
        ds_dp2 = -dQ0_dp2 / dQ0_ds
        dI_dp1 = ds_dp1 / ds_dI(I_star)
        dI_dp2 = ds_dp2 / ds_dI(I_star)
        out.append({"s_star": s_star, "I_star": I_star,
                    "dI_dp1": dI_dp1, "dI_dp2": dI_dp2})
    return out


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
def main():
    print("=" * 84)
    print("D5  PARAMETER IDENTIFIABILITY, SENSITIVITY & ROBUSTNESS  (read-only)")
    print("=" * 84)
    print(f"p1={P1} mV, p2={P2} mV, A={A:.6e} /mV^2/ms, scale={SCALE} mV")
    print(f"sigma1=p1+p2={sigma1(P1, P2):.4f}, delta2=(p1-p2)^2={delta2(P1, P2):.4f}")
    print()

    print("-" * 84)
    print("1. PARAMETER PROVENANCE REGISTER")
    print("-" * 84)
    print(f"{'param':>22} {'class':>22} {'units':>14}  role")
    for name, role, src, cls, units, dom, deps, obs in provenance_register():
        print(f"{name:>22} {cls:>22} {units:>14}  {role}")
    print("Key: A is INTERNALLY CALIBRATED (not published); a_n,b_n,Vmid are HH-derived.")
    print()

    print("-" * 84)
    print("2. LOCAL SENSITIVITY (analytic dr+/d.; dr+/dA = 0)")
    print("-" * 84)
    print(f"{'I':>7} {'s':>9} {'r+':>9} {'dr+/ds':>11} {'dr+/dp1':>11} {'dr+/dp2':>11} {'dr+/dA':>8}")
    for row in sensitivity_table():
        print(f"{row['I']:7.2f} {row['s']:9.4f} {row['r_plus']:9.4f} "
              f"{row['dr_ds']:11.5f} {row['dr_dp1']:11.5f} {row['dr_dp2']:11.5f} "
              f"{row['dr_dA']:8.1f}")
    print()
    print("Finite-difference cross-check (max abs error vs analytic):")
    for row in fd_crosscheck():
        print(f"  I={row['I']:6.2f}  |d/ds|err={row['ds']:.2e}  "
              f"|d/dp1|err={row['dp1']:.2e}  |d/dp2|err={row['dp2']:.2e}")
    ns = normalized_sensitivities()
    print("Normalized (log) sensitivities at I0=26.28:")
    for k, v in ns.items():
        print(f"  {k:>10}: {v:+.5f}")
    print()

    print("-" * 84)
    print("3. IDENTIFIABILITY")
    print("-" * 84)
    combos = identifiable_combinations_check()
    print("Identifiable combinations (analytic): r+ depends on (p1,p2) only via")
    print(f"  sigma1={combos['sigma1']:.4f}, delta2={combos['delta2']:.4f}; "
          f"|r+_direct - r+_from(sigma,delta)| = {combos['abs_diff']:.2e}")
    aind = a_independence_check()
    print(f"A-independence: r+ default={aind['r_plus_default']:.6f}, "
          f"frozen stable={aind['r_plus_stable_from_frozen']:.6f}  "
          f"(dr+/dA=0 => A structurally non-identifiable from steady state)")
    base, J = identifiability_jacobian()
    U, S, Vt = np.linalg.svd(J, full_matrices=False)
    print(f"Identifiability Jacobian d(obs)/d(p1,p2): shape={J.shape}")
    print(f"  singular values = {S}")
    print(f"  condition number = {S[0] / S[-1]:.3e}")
    deg = degenerate_pair()
    print(f"Near-degenerate pair along min-singular direction (exploratory step):")
    print(f"  (p1,p2) -> ({deg['p1_new']:.4f}, {deg['p2_new']:.4f}); "
          f"sigma1 {deg['sigma1_old']:.4f}->{deg['sigma1_new']:.4f}, "
          f"delta2 {deg['delta2_old']:.4f}->{deg['delta2_new']:.4f}")
    print(f"  relative observable change = {deg['rel_obs_change']:.3e}")
    comp = s_compensation()
    print(f"s(I)<->(p1,p2) confounding slope (if s free): "
          f"ds/dp1={comp['ds_dp1']:+.4f}, ds/dp2={comp['ds_dp2']:+.4f}")
    ph = phase_rate_gradient()
    print(f"Phase identifiability from ONE rate value at I0 (rate0={ph['rate0']:.4f} Hz):")
    print(f"  d(rate)/d(omega,|c1|,arg c1,|c2|,arg c2) = {np.array2string(ph['grad'], precision=4)}")
    print(f"  gradient rank = {ph['rank']} (1 scalar cannot fix 5 phase params => "
          f"structurally underdetermined from rate alone)")
    print()

    print("-" * 84)
    print("4. CALIBRATION ROBUSTNESS (exploratory +/-1% on p1,p2; NOT an uncertainty law)")
    print("-" * 84)
    print(f"{'case':>10} {'s_lo*':>9} {'s_hi*':>9} {'r+(I0)':>9} "
          f"{'d_s_lo':>9} {'d_s_hi':>9} {'d_r':>9}")
    for row in robustness_scan(0.01):
        print(f"{row['label']:>10} {row['s_lo']:9.4f} {row['s_hi']:9.4f} "
              f"{row['r_plus']:9.4f} {row['d_s_lo']:+9.4f} {row['d_s_hi']:+9.4f} "
              f"{row['d_r']:+9.4f}")
    print()
    print("Boundary current sensitivity dI*/dp (analytic, via Q0 + s(I) chain rule):")
    for row in boundary_current_sensitivity():
        print(f"  s*={row['s_star']:9.4f}  I*={row['I_star']:9.4f}  "
              f"dI*/dp1={row['dI_dp1']:+.4f}  dI*/dp2={row['dI_dp2']:+.4f}")
    print()
    print("No invented uncertainty distributions; perturbations are exploratory.")
    print("No model change; no validation/perfection claim.")


if __name__ == "__main__":
    main()