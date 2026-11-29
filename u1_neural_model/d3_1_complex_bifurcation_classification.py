"""D3.1: full complex-system bifurcation classification (read-only).

The U(1) state is z = r e^{i phi}. The full complex dynamics are
    z_dot = (r_dot + i r phi_dot) e^{i phi},
with r_dot = A r [r^2 + b r + Q0(s)], b = 3s - p1 - p2,
Q0(s) = p1 p2 - 2(p1+p2)s + 3 s^2, and phi_dot = omega + harmonics.

At the rest state z=0 the linearization is multiplication by the complex number
    lambda(s) = A Q0(s) + i omega(s),
so Re(lambda)=0 at Q0=0 is a Hopf point provided omega != 0, the crossing is
transversal, and the field is smooth enough. This script checks those conditions
and classifies the transition among three possibilities.

Imports frozen modules but never modifies them. No validation/perfection claim.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from u1_neuron import U1Parameters, s_of_current, phase_coefficients

P = U1Parameters()
P1, P2 = P.p1_mv, P.p2_mv
A = P.A

PAPER_LOWER = 9.780
PAPER_UPPER = 154.527


def Q0(s):
    return P1 * P2 - 2.0 * (P1 + P2) * s + 3.0 * s * s


def dQ0(s):
    return -2.0 * (P1 + P2) + 6.0 * s


def invert_s(target_s: float) -> list[float]:
    grid = np.geomspace(0.5, 500.0, 4000)
    vals = np.array([s_of_current(float(x)) - target_s for x in grid])
    roots = []
    for i in range(len(grid) - 1):
        if vals[i] == 0.0 or vals[i] * vals[i + 1] < 0:
            roots.append(brentq(lambda x: s_of_current(x) - target_s, grid[i], grid[i + 1]))
    return roots


def omega_at_s(s: float) -> float:
    I = invert_s(s)[0]
    return float(phase_coefficients(I).omega_per_ms)


def lambda_rest(s: float) -> complex:
    return complex(A * Q0(s), omega_at_s(s))


def hopf_crossings():
    rows = []
    for s_star in sorted(float(x) for x in np.roots([3.0, -2.0 * (P1 + P2), P1 * P2])):
        re_cross = A * Q0(s_star)              # ~0
        dre_ds = A * dQ0(s_star)               # transversality
        w = omega_at_s(s_star)
        I_star = invert_s(s_star)[0]
        rows.append({
            "s_star": s_star, "I_star": I_star, "omega": w,
            "dRe_ds": dre_ds, "Re_at_star": re_cross,
        })
    return rows


def smoothness_report():
    # The radial flow in Cartesian form contributes A*b*|z|*z, which is
    # homogeneous degree 2 but NOT differentiable at z=0 when b != 0.
    out = []
    for s_star in sorted(float(x) for x in np.roots([3.0, -2.0 * (P1 + P2), P1 * P2])):
        b = 3.0 * s_star - P1 - P2
        out.append({"s_star": s_star, "b": b, "nonsmooth_coeff": A * b,
                    "C1_at_origin": (b == 0.0)})
    return out


def normal_form_report():
    # r_dot = A Q0 r + A b r^2 + A r^3 + ... ; cubic coeff = A (<0).
    # Onset amplitude r_+(s*) = -b = p1+p2-3s* (finite => hard onset).
    out = []
    for s_star in sorted(float(x) for x in np.roots([3.0, -2.0 * (P1 + P2), P1 * P2])):
        b = 3.0 * s_star - P1 - P2
        out.append({"s_star": s_star, "cubic": A, "r_plus": -b})
    return out


def classify(hopf, smooth, normal):
    # Decision is evidence-driven; smoothness caveat is decisive for rigour.
    any_nonsmooth = any(not row["C1_at_origin"] for row in smooth)
    # A physical finite-amplitude cycle at onset requires r_+(s*) > 0.
    finite_onset = any(row["r_plus"] > 1e-6 for row in normal)
    return {
        "formal_hopf": all(abs(row["Re_at_star"]) < 1e-9 and row["omega"] != 0
                           and abs(row["dRe_ds"]) > 0 for row in hopf),
        "any_nonsmooth": any_nonsmooth,
        "finite_amplitude_onset": finite_onset,
    }


def main():
    print("=" * 82)
    print("D3.1  COMPLEX-SYSTEM BIFURCATION CLASSIFICATION  (read-only)")
    print("=" * 82)
    print(f"p1={P1}, p2={P2}, A={A:.6e}")
    print("lambda(s) = A*Q0(s) + i*omega(s) at rest z=0")
    print()

    hopf = hopf_crossings()
    print("-" * 82)
    print("1. FORMAL HOPF CONDITIONS AT Re(lambda)=0  (Q0=0)")
    print("-" * 82)
    print(f"{'s*':>10} {'I*':>10} {'omega':>10} {'dRe/ds':>12} {'Re(s*)':>12}")
    for r in hopf:
        print(f"{r['s_star']:10.4f} {r['I_star']:10.4f} {r['omega']:10.5f} "
              f"{r['dRe_ds']:12.6f} {r['Re_at_star']:12.2e}")
    print(f"Paper HH currents: lower={PAPER_LOWER}, upper={PAPER_UPPER}")
    print()

    smooth = smoothness_report()
    print("-" * 82)
    print("2. SMOOTHNESS AT THE ORIGIN (Cartesian expansion)")
    print("-" * 82)
    for r in smooth:
        print(f"s*={r['s_star']:10.4f}  b={r['b']:10.4f}  |z|z coeff A*b={r['nonsmooth_coeff']:.4e}  "
              f"C1={r['C1_at_origin']}")
    print("The A*b*|z|*z term is homogeneous degree 2 but not differentiable at 0 when b!=0.")
    print()

    normal = normal_form_report()
    print("-" * 82)
    print("3. LEADING RADIAL NORMAL FORM")
    print("-" * 82)
    for r in normal:
        kind = "hard (r_+>0, finite-amplitude cycle)" if r["r_plus"] > 0 else \
               "soft (r_+<=0, amplitude->0)"
        print(f"s*={r['s_star']:10.4f}  cubic coeff={r['cubic']:.4e}  r_+(s*)={r['r_plus']:.4f}  -> {kind}")
    print("Cubic coeff A<0. Lower onset has r_+>0 (hard); upper onset has r_+<=0 (soft).")
    print()

    verdict = classify(hopf, smooth, normal)
    print("-" * 82)
    print("4. CLASSIFICATION")
    print("-" * 82)
    print(f"Formal Hopf crossing (Re lambda=0, omega!=0, transversal): {verdict['formal_hopf']}")
    print(f"Field non-smooth at origin (C1 fails): {verdict['any_nonsmooth']}")
    print(f"Finite-amplitude onset (hard): {verdict['finite_amplitude_onset']}")
    print()
    print("Possibility 1 (same Hopf, wrong current): formal crossing exists at I*~28.45/158.90,")
    print("  qualitatively subcritical-like (finite-amplitude onset) as in classical HH.")
    print("Possibility 2 (different structure): non-smooth |z|z term + hard onset differ from a")
    print("  smooth Hopf normal form.")
    print("Possibility 3 (insufficient): because the field is not C1 at z=0, the classical Hopf")
    print("  theorem does not strictly apply; rigorous equivalence to HH is NOT established.")
    print()
    print("No model change; no validation/perfection claim.")


if __name__ == "__main__":
    main()