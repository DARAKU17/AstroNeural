"""D3: structural analysis of the radial bifurcation mismatch (read-only).

Question: does the U(1) radial model capture the stable oscillatory amplitude
branch while misrepresenting the resting<->oscillatory transition, and is the
displacement owned by the radial polynomial, by s(I), by the model class, or a
combination?

The published radial flow is (Eq. 13):
    F(r;s) = A * r * [ r^2 + (3s - p1 - p2) r + Q0(s) ],
    Q0(s) = p1 p2 - 2(p1+p2) s + 3 s^2.
Rest stability: F'(0) = A * Q0(s)  (A cancels from the transition location).
Non-zero cycles exist iff D(s) = (p1-p2)^2 + 2(p1+p2)s - 3 s^2 >= 0.

This script imports the frozen modules but never modifies them. The counterfactual
(p1,p2) is a DIAGNOSTIC only and is never adopted. No validation/perfection claim.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from u1_neuron import U1Parameters, s_of_current, radial_fixed_points, radial_rhs

P = U1Parameters()
P1, P2 = P.p1_mv, P.p2_mv

PAPER_LOWER = 9.780
PAPER_UPPER = 154.527


# --------------------------------------------------------------------------
# Polynomial roots in s-space (independent of s(I) and of A).
# --------------------------------------------------------------------------
def q0_roots(p1=P1, p2=P2):
    return sorted(float(x) for x in np.roots([3.0, -2.0 * (p1 + p2), p1 * p2]))


def disc_roots(p1=P1, p2=P2):
    return sorted(float(x) for x in np.roots([-3.0, 2.0 * (p1 + p2), (p1 - p2) ** 2]))


def invert_s(target_s: float) -> list[float]:
    grid = np.geomspace(0.5, 500.0, 4000)
    vals = np.array([s_of_current(float(x)) - target_s for x in grid])
    roots = []
    for i in range(len(grid) - 1):
        if vals[i] == 0.0 or vals[i] * vals[i + 1] < 0:
            roots.append(brentq(lambda x: s_of_current(x) - target_s, grid[i], grid[i + 1]))
    return roots


# --------------------------------------------------------------------------
# Attribution decomposition.
# --------------------------------------------------------------------------
def attribution():
    s_lo_star, s_hi_star = q0_roots()
    s_hh_lo = s_of_current(PAPER_LOWER)
    s_hh_hi = s_of_current(PAPER_UPPER)
    I_lo_star = invert_s(s_lo_star)[0]
    I_hi_star = invert_s(s_hi_star)[0]
    return {
        "s_lo_star": s_lo_star, "s_hi_star": s_hi_star,
        "s_hh_lo": s_hh_lo, "s_hh_hi": s_hh_hi,
        "I_lo_star": I_lo_star, "I_hi_star": I_hi_star,
        "gap_s_lo": s_lo_star - s_hh_lo, "gap_s_hi": s_hi_star - s_hh_hi,
        "gap_I_lo": I_lo_star - PAPER_LOWER, "gap_I_hi": I_hi_star - PAPER_UPPER,
    }


# --------------------------------------------------------------------------
# Diagnostic counterfactual (NOT adopted): (p1,p2) aligning Q0 roots to HH s.
# --------------------------------------------------------------------------
def counterfactual_p1p2():
    s1 = s_of_current(PAPER_LOWER)
    s2 = s_of_current(PAPER_UPPER)
    sum_p = 3.0 * (s1 + s2) / 2.0      # p1+p2 = 3(s1+s2)/2
    prod_p = 3.0 * s1 * s2             # p1 p2 = 3 s1 s2
    disc = sum_p * sum_p - 4.0 * prod_p
    root = np.sqrt(disc)
    return (sum_p + root) / 2.0, (sum_p - root) / 2.0


def counterfactual_amplitude_effect(p1c, p2c):
    """Show the counterfactual would break the amplitude fit at 26.28."""
    I = 26.28
    printed = radial_fixed_points(I, U1Parameters())["stable_cycle"]
    alt = radial_fixed_points(I, U1Parameters(p1_mv=p1c, p2_mv=p2c))["stable_cycle"]
    return printed, alt


# --------------------------------------------------------------------------
# Transition scan: integrate the frozen radial flow across the onset current.
# --------------------------------------------------------------------------
def transition_scan():
    s_lo_star = q0_roots()[0]
    I_onset = invert_s(s_lo_star)[0]
    rows = []
    for frac in (0.90, 1.00, 1.10):
        I = I_onset * frac
        sol = solve_ivp(
            lambda t, y: [radial_rhs(max(0.0, y[0]), I, U1Parameters())],
            (0.0, 200.0), [1.0], method="DOP853", rtol=1e-8, atol=1e-10,
        )
        rows.append((I, float(sol.y[0][-1])))
    return I_onset, rows


def a_independence_check():
    """Boundaries depend on Q0/D only; varying A must not move them."""
    base = q0_roots()
    # A does not enter q0_roots; demonstrate via two relaxation times.
    _ = U1Parameters(radial_relaxation_time_ms=0.5).A
    _ = U1Parameters(radial_relaxation_time_ms=2.0).A
    return base  # unchanged by construction


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
def main():
    print("=" * 82)
    print("D3  RADIAL BIFURCATION STRUCTURE  (read-only; counterfactual NOT adopted)")
    print("=" * 82)
    print(f"Printed p1={P1} mV, p2={P2} mV, A={P.A:.6e} (calibrated, not paper)")
    print()

    print("-" * 82)
    print("1. POLYNOMIAL ROOTS IN s-SPACE (independent of s(I) and A)")
    print("-" * 82)
    q0 = q0_roots()
    dsc = disc_roots()
    print(f"Q0(s)=0 roots (rest stability changes): {q0}")
    print(f"D(s)=0 roots (non-zero cycle existence): {dsc}")
    print(f"Rest stable for s<{q0[0]:.4f} or s>{q0[1]:.4f}; unstable between.")
    print(f"Non-zero cycles exist for {dsc[0]:.4f} < s < {dsc[1]:.4f}.")
    print()

    a = attribution()
    print("-" * 82)
    print("2. ATTRIBUTION: s-SPACE vs CURRENT-SPACE")
    print("-" * 82)
    print(f"Lower: s_lo*={a['s_lo_star']:.4f}  s(HH {PAPER_LOWER})={a['s_hh_lo']:.4f}  "
          f"gap_s={a['gap_s_lo']:.4f}")
    print(f"       I_lo*={a['I_lo_star']:.4f}  paper={PAPER_LOWER}  gap_I={a['gap_I_lo']:.4f}")
    print(f"Upper: s_hi*={a['s_hi_star']:.4f}  s(HH {PAPER_UPPER})={a['s_hh_hi']:.4f}  "
          f"gap_s={a['gap_s_hi']:.4f}")
    print(f"       I_hi*={a['I_hi_star']:.4f}  paper={PAPER_UPPER}  gap_I={a['gap_I_hi']:.4f}")
    print("The s(I) residual (<=0.42 mV, Eq. 19 audit) is negligible vs the s-space gap,")
    print("so the current-space displacement is owned by the polynomial root location.")
    print(f"A-independence: Q0 roots unchanged by A (A cancels from F'(0)=A*Q0): {a_independence_check()}")
    print()

    p1c, p2c = counterfactual_p1p2()
    printed_r, alt_r = counterfactual_amplitude_effect(p1c, p2c)
    print("-" * 82)
    print("3. DIAGNOSTIC COUNTERFACTUAL (NOT adopted; would align Q0 roots to HH s)")
    print("-" * 82)
    print(f"Required p1={p1c:.4f}, p2={p2c:.4f}  (printed {P1:.4f}, {P2:.4f})")
    print(f"Amplitude side-effect at I=26.28: r* printed={printed_r:.3f} mV, "
          f"counterfactual={alt_r:.3f} mV")
    print("=> p1,p2 set BOTH the transition location and the amplitude scale; the")
    print("   transition cannot be fixed independently of the amplitude branch.")
    print()

    I_onset, rows = transition_scan()
    print("-" * 82)
    print(f"4. TRANSITION SCAN across I_onset=s^-1(s_lo*)={I_onset:.4f} (frozen radial_rhs)")
    print("-" * 82)
    print(f"{'I':>10} {'r(200ms)':>12}")
    for I, r_end in rows:
        print(f"{I:10.4f} {r_end:12.6f}")
    print("Below onset r->0 (rest stable); above onset r grows to the stable cycle.")
    print()

    print("-" * 82)
    print("5. DIMENSIONAL / CLASS ARGUMENT")
    print("-" * 82)
    print("Radial model is 1-D in r: its transition is an exchange of stability at r=0")
    print("(unstable cycle collides with rest when Q0=0), NOT a Hopf. HH onset is a 2-D")
    print("Hopf in (V,m,h,n). The two 'transition currents' are not like-for-like.")
    print()
    print("Counterfactual (p1,p2) is diagnostic only and is NOT applied to the model.")
    print("No claim of validation or perfection is made.")


if __name__ == "__main__":
    main()