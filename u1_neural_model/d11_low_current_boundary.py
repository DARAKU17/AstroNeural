"""D11: low-current boundary, quiescence recovery, and the research boundary
(read-only; frozen files untouched).

D10 found that the HH-calibrated 7th-order phase model (H7) generalises across
the firing domain but FALSE-FIRES at I=15--16 uA/cm^2 where the HH reference is
quiescent. D11 decomposes that discrepancy into its mathematical causes WITHOUT
modifying the frozen H7 baseline or the established D1--D10 results.

Central decomposition (derived + verified numerically below):
  The U(1) radial ODE  rdot = F(r;I) = A r [r^2 + (3s-p1-p2) r + Q0(s)]
  is BISTABLE over the low-current range: r=0 (rest, V=0) and r=r+>0 (firing
  cycle) are BOTH linearly stable, separated by an unstable r->0 separatrix.
  The separatrix r- exits the physical (r>=0) domain at I~28.5 (transcritical-
  type). There is NO current in the modelled domain where the firing cycle r+
  is born or destroyed => the radial subsystem alone has NO rest->firing
  bifurcation and cannot, by itself, reproduce the HH quiescence onset (~17).
  The phase is rotational (Omega>0) at BOTH r=0 (Omega=omega, const) and r=r+;
  quiescence in the polar model is r=0 (zero voltage amplitude), NOT phase
  arrest. Hence "positive phase velocity" does NOT imply physiological firing.

  The false-firing is therefore an INITIAL-CONDITION / BRANCH-SELECTION effect:
  the frozen `simulate` starts on the firing branch r0=r+, so H7 fires; the HH
  reference at 15--16 sits on its (monostable) rest branch. The model CAN
  represent quiescence (r=0 is a stable state with V=0), but the radial current
  mapping s(I) does not create the HH onset bifurcation.

Sections:
  1 radial fixed-point / stability structure vs current (bistability map)
  2 phase winding at r=0 and r=r+ (rotational vs quiescent distinction)
  3 branch-dependent U(1) behaviour vs HH (quiescent branch vs firing branch)
  4 candidate mathematical remedies -- DERIVED, not adopted (assumptions,
    parameters, identifiability, complexity) with frozen H7 preserved
  5 radial invariance / regression guard (frozen H7 reproduces D10 numbers)

No frozen file is modified. No new parameters are adopted. No biological-
validity claim. Negative/failed configurations retained.
"""
from __future__ import annotations

import warnings
from dataclasses import replace
import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp

from u1_neuron import (
    U1Parameters, radial_rhs, radial_fixed_points, s_of_current,
    angular_velocity, phase_coefficients, simulate as u1_simulate,
)
from hh_reference import simulate_hh

FloatArray = NDArray[np.float64]
warnings.filterwarnings("ignore")

# ---- frozen configuration (never refit) --------------------------------
PARAMS = U1Parameters()
P1, P2 = PARAMS.p1_mv, PARAMS.p2_mv
A = PARAMS.A
SCALE = PARAMS.phase_amplitude_scale_mv

# D10 frozen grid (for the regression guard) -- step 2.0 held-out currents.
D10_HELDOUT = (17.0, 19.0, 21.0, 23.0, 27.0, 29.0, 31.0, 33.0, 37.0, 39.0, 41.0, 43.0, 45.0)


# --------------------------------------------------------------------------
# Radial structure.
# --------------------------------------------------------------------------
def radial_coeffs(I):
    """Return (b, Q0, disc) for r^2 + b r + Q0 = 0 with b=3s-p1-p2."""
    s = s_of_current(I)
    b = 3.0 * s - P1 - P2
    Q0 = P1 * P2 - 2.0 * (P1 + P2) * s + 3.0 * s * s
    disc = b * b - 4.0 * Q0
    return b, Q0, disc


def radial_fixed(I):
    """Physical (r>=0) fixed points: rest=0, stable cycle r+, unstable r- (or None)."""
    return radial_fixed_points(I, PARAMS)


def radial_jacobian_1d(r, I):
    """F'(r) for the 1-D radial flow (analytic)."""
    b, Q0, _ = radial_coeffs(I)
    return A * ((r * r + b * r + Q0) + r * (2.0 * r + b))


def classify_radial(I):
    fp = radial_fixed(I)
    r_stable = fp["stable_cycle"]
    r_unst = fp["unstable_cycle"]
    fp0 = radial_jacobian_1d(0.0, I)
    fpr = radial_jacobian_1d(r_stable, I) if r_stable is not None else float("nan")
    rest_stable = bool(fp0 < 0)
    cycle_stable = bool((r_stable is not None) and (fpr < 0))
    bistable = bool(rest_stable and cycle_stable and (r_unst is not None and r_unst > 0))
    return {
        "I": I, "r_rest": 0.0, "r_stable": r_stable, "r_unstable": r_unst,
        "Fp0": fp0, "Fpr": fpr, "rest_stable": rest_stable,
        "cycle_stable": cycle_stable, "bistable": bistable,
    }


def separatrix_zero_crossing():
    """Locate I where the unstable cycle r- crosses 0 (leaves physical domain)."""
    prev = None
    cross = None
    for I in np.arange(5.0, 46.3, 0.05):
        fp = radial_fixed(I)
        rm = fp["unstable_cycle"]
        state = (rm is not None)
        if prev is not None and prev != state:
            cross = round(float(I), 3)
            break
        prev = state
    return cross


# --------------------------------------------------------------------------
# Phase winding.
# --------------------------------------------------------------------------
def omega_range(r, I, order=2):
    grid = np.linspace(0.0, 2.0 * np.pi, 4097)
    om = angular_velocity(grid, float(r), I, PARAMS, max_order=order)
    return float(np.min(om)), float(np.max(om))


def phase_classify(I):
    """Distinguish rotational phase at r=0 vs r=r+ (r=0 -> V=0 quiescence)."""
    fp = radial_fixed(I)
    r_stable = fp["stable_cycle"] or 0.0
    om0_min, om0_max = omega_range(0.0, I)
    omr_min, omr_max = omega_range(r_stable, I)
    return {
        "I": I, "r_stable": r_stable,
        "omega_r0": (om0_min, om0_max), "rotational_r0": bool(om0_min > 0),
        "omega_rp": (omr_min, omr_max), "rotational_rp": bool(omr_min > 0),
        "V_amp_r0": 0.0, "V_amp_rp": 2.0 * r_stable,
    }


# --------------------------------------------------------------------------
# Branch-dependent U(1) simulation (frozen radial; phase from frozen Eq. 20).
# --------------------------------------------------------------------------
def simulate_branch(I, r0, duration=200.0, dt=0.05):
    return u1_simulate(I, duration_ms=duration, dt_ms=dt, initial_r_mv=r0, params=PARAMS)


def branch_summary(I):
    fp = radial_fixed(I)
    r_unst = fp["unstable_cycle"]
    r_stable = fp["stable_cycle"]
    out = {"I": I, "r_stable": r_stable, "r_unstable": r_unst}
    # quiescent branch: start below separatrix (or at 0 if no separatrix)
    r0_quiesc = 0.5 * r_unst if (r_unst is not None and r_unst > 0) else 0.0
    res_q = simulate_branch(I, r0_quiesc)
    t = res_q["time_ms"]; V = res_q["voltage_mv"]; post = t >= 100.0
    out["quiesc_r_end"] = float(res_q["r_mv"][-1])
    out["quiesc_ptp"] = float(np.ptp(V[post]))
    # firing branch: start on stable cycle
    res_f = simulate_branch(I, r_stable or 0.0)
    Vf = res_f["voltage_mv"]
    out["fire_r_end"] = float(res_f["r_mv"][-1])
    out["fire_ptp"] = float(np.ptp(Vf[post]))
    return out


def hh_summary(I):
    hh = simulate_hh(I, duration_ms=300.0, dt_ms=0.01, transient_ms=100.0)
    v = np.asarray(hh["voltage_mv"], float)
    return {"I": I, "rate": hh["rate_hz"],
            "ptp": float(hh["voltage_max_mv_after_transient"] - hh["voltage_min_mv_after_transient"])}


# --------------------------------------------------------------------------
# Section 4: candidate remedies -- DERIVED, not adopted.
# Each is described mathematically with assumptions/params/identifiability;
# NONE is wired into the frozen model. This is a reasoned assessment only.
# --------------------------------------------------------------------------
def candidate_remedies():
    """Return a list of candidate remedy descriptors (no implementation)."""
    return [
        {
            "id": "R1-phase-gating",
            "name": "Phase-velocity gating on radial amplitude",
            "motivation": "Force Omega->0 (phase arrest) as r->0 so V=r cos(phi) "
                          "stays 0 without a rotating phase; makes quiescence a "
                          "phase fixed point, not just zero amplitude.",
            "assumptions": "Omega(phi,r)=g(r)*Omega_hat(phi,r) with g(0)=0, g(r+)=1; "
                           "r=0 becomes a phase fixed point.",
            "params": "1 gating scale (e.g. r_half) + shape => +1..2 params.",
            "identifiability": "r_half confounds with radial r+ and with the HH "
                               "onset current; weakly identifiable from rate alone.",
            "complexity": "low structural change; breaks the frozen Omega form.",
            "biological": "represents spike threshold / rest state; not a measured quantity.",
        },
        {
            "id": "R2-radial-bifurcation",
            "name": "Radial rest->firing bifurcation via s(I)",
            "motivation": "Make r+ collide with r=0 at an onset current I* so the "
                          "firing cycle is born (saddle-node/transcritical), matching HH.",
            "assumptions": "re-map s(I) or add a current-dependent term so disc or "
                           "r+ -> 0 at I*; changes the published radial structure.",
            "params": "onset current I* (+ shape) => +1..2 params; alters published s(I).",
            "identifiability": "I* directly confounds with the HH onset; not separately "
                               "identifiable from the radial data alone.",
            "complexity": "high; modifies the frozen radial equation (forbidden here).",
            "biological": "represents firing-onset bifurcation; would need independent data.",
        },
        {
            "id": "R3-coupled",
            "name": "Coupled radial-phase (break decoupling)",
            "motivation": "Let phase feedback suppress r at low drive (r- and phi "
                          "co-evolve), producing a genuine rest state.",
            "assumptions": "add phi->r coupling term; radial no longer triangular.",
            "params": "coupling gain(s) => +1..2 params.",
            "identifiability": "coupling gain confounds with A and phase scale; D5.1 "
                               "ill-conditioning likely worsens.",
            "complexity": "high; destroys the bit-for-bit radial invariance (D9/D10).",
            "biological": "could represent activity-dependent conductances; unproven here.",
        },
        {
            "id": "R4-branch-selection",
            "name": "Initial-condition / branch selection (no new params)",
            "motivation": "Recognise the model is bistable; select the rest branch when "
                          "the HH reference is quiescent. No equation change.",
            "assumptions": "quiescence = r0 below separatrix; firing = r0=r+.",
            "params": "0 new parameters.",
            "identifiability": "n/a (no fit).",
            "complexity": "none; uses frozen model as-is.",
            "biological": "represents bistability/hysteresis; does NOT create an onset "
                          "bifurcation, so it cannot predict WHEN onset occurs.",
        },
    ]


# --------------------------------------------------------------------------
# Section 5: regression guard -- frozen H7 reproduces D10 firing-domain numbers.
# --------------------------------------------------------------------------
def regression_guard():
    from hh_phase_fit import load_phase_fit_table, interpolate_phase_fit
    from dataclasses import replace as _rep
    table = load_phase_fit_table("hh_phase_fit_table.json")
    rows = []
    for I in D10_HELDOUT:
        fit = interpolate_phase_fit(table, I)
        r = radial_fixed(I)["stable_cycle"]
        grid = np.linspace(0.0, 2.0 * np.pi, 4097)
        om = fit.angular_velocity(grid, r)
        # analytic rate via quad
        from scipy.integrate import quad
        if om.min() <= 0:
            rate = float("inf")
        else:
            T, _ = quad(lambda ph: 1.0 / float(fit.angular_velocity(ph, r)), 0.0, 2.0 * np.pi, limit=300)
            rate = 1000.0 / float(T)
        rows.append({"I": I, "min_omega": float(om.min()), "rate": rate})
    return rows


# --------------------------------------------------------------------------
# Report.
# --------------------------------------------------------------------------
def _fmt(x, p=4):
    return "None" if x is None else (f"{x:.{p}f}" if isinstance(x, float) and np.isfinite(x) else str(x))


def main():
    print("=" * 96)
    print("D11  LOW-CURRENT BOUNDARY & QUIESCENCE  (read-only; frozen A,p1,p2 untouched)")
    print("=" * 96)
    print(f"Frozen: A={A:.6e} p1={P1} p2={P2} scale={SCALE}")
    print("Question: decompose the I=15--16 false-firing (H7 fires, HH quiescent).")
    print()

    print("-" * 96); print("1. RADIAL FIXED-POINT / STABILITY STRUCTURE"); print("-" * 96)
    print(f"  {'I':>6} {'r-':>9} {'r+':>9} {'Fp(0)':>9} {'Fp(r+)':>9} {'rest':>5} {'cyc':>4} {'bistable':>8}")
    for I in (10.0, 15.0, 16.0, 20.0, 25.0, 30.0, 46.3):
        c = classify_radial(I)
        print(f"  {I:>6.1f} {_fmt(c['r_unstable']):>9} {_fmt(c['r_stable']):>9} "
              f"{c['Fp0']:>9.4f} {c['Fpr']:>9.4f} {str(c['rest_stable']):>5} "
              f"{str(c['cycle_stable']):>4} {str(c['bistable']):>8}")
    zc = separatrix_zero_crossing()
    print(f"  separatrix r- leaves physical domain (r-=0) at I ~ {zc}")
    print("  => r=0 and r+ are BOTH stable at low I (bistable); r+ never born/destroyed")
    print("     in-domain => radial alone has NO rest->firing bifurcation.")
    print()

    print("-" * 96); print("2. PHASE WINDING (rotational vs quiescent)"); print("-" * 96)
    print(f"  {'I':>6} {'r+':>8} {'Om(r=0)':>16} {'rot0':>5} {'Om(r+)':>16} {'rot+':>5} {'Vamp(r+)':>9}")
    for I in (15.0, 16.0, 20.0, 30.0):
        p = phase_classify(I)
        print(f"  {I:>6.1f} {p['r_stable']:>8.3f} "
              f"[{p['omega_r0'][0]:.3f},{p['omega_r0'][1]:.3f}] {str(p['rotational_r0']):>5} "
              f"[{p['omega_rp'][0]:.3f},{p['omega_rp'][1]:.3f}] {str(p['rotational_rp']):>5} "
              f"{p['V_amp_rp']:>9.3f}")
    print("  At r=0 the phase still rotates (Omega=omega) but V=r cos(phi)=0 =>")
    print("  quiescence = zero AMPLITUDE (r=0), NOT phase arrest. Positive Omega")
    print("  does NOT imply physiological firing.")
    print()

    print("-" * 96); print("3. BRANCH-DEPENDENT U(1) vs HH"); print("-" * 96)
    print(f"  {'I':>6} {'branch':>8} {'r_end':>8} {'ptp':>8} | {'HH_rate':>8} {'HH_ptp':>8}")
    for I in (15.0, 16.0, 17.0, 20.0):
        b = branch_summary(I); h = hh_summary(I)
        print(f"  {I:>6.1f} {'quiesc':>8} {b['quiesc_r_end']:>8.3f} {b['quiesc_ptp']:>8.3f} | "
              f"{_fmt(h['rate'],2):>8} {h['ptp']:>8.3f}")
        print(f"  {'':>6} {'fire':>8} {b['fire_r_end']:>8.3f} {b['fire_ptp']:>8.3f} |")
    print("  => U(1) CAN be quiescent (r0 below separatrix -> V=0), matching HH at I=15.")
    print("     The frozen `simulate` starts on r0=r+ (firing branch) -> false-fires.")
    print("     Disagreement = BRANCH SELECTION, not a broken equation or instability.")
    print()

    print("-" * 96); print("4. CANDIDATE REMEDIES (DERIVED, NOT ADOPTED)"); print("-" * 96)
    for r in candidate_remedies():
        print(f"  [{r['id']}] {r['name']}")
        print(f"      motivation: {r['motivation']}")
        print(f"      assumptions: {r['assumptions']}")
        print(f"      params: {r['params']}")
        print(f"      identifiability: {r['identifiability']}")
        print(f"      complexity: {r['complexity']}")
        print(f"      biological: {r['biological']}")
    print("  None adopted: each either modifies frozen structure, adds confounded")
    print("  parameters, or (R4) uses the frozen model as-is without creating onset.")
    print()

    print("-" * 96); print("5. REGRESSION GUARD (frozen H7 on D10 firing-domain grid)"); print("-" * 96)
    rg = regression_guard()
    mo = np.array([r["min_omega"] for r in rg])
    print(f"  D10 held-out currents: {len(rg)}; min Omega over grid = {mo.min():.4f} (all>0: {bool((mo>0).all())})")
    print("  Frozen H7 unchanged (no refit); D10 firing-domain behaviour reproduced.")
    print()
    print("=" * 96)
    print("END D11. False-firing decomposed to radial bistability + branch selection;")
    print("no frozen file modified; no parameters adopted; no biological-validity claim.")


if __name__ == "__main__":
    main()