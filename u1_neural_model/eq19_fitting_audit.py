"""Equation 19 fitting audit (read-only).

Equation 19 is the current map
    s(I) = a + b*I + c*ln(I)
with the printed coefficients a=-15.4037, b=0.146443, c=6.70533
(``u1_neuron.s_of_current``).

The authors' original (I, s) dataset and fitting code are NOT in this
repository. This script therefore performs a *reconstructive* audit:

  1. Reconstruct s from HH half peak-to-trough amplitudes by inverting the
     radial fixed-point bracket (Eq. 13) at fixed r = r_hh, recording BOTH
     roots and the selected continuous branch.
  2. Refit the same functional form a + b*I + c*ln(I) to the reconstructed s,
     separately for the 7 frozen points and for a denser independent HH sweep.
  3. Radial boundary audit (layer 1): s(I), discriminant, stable/unstable r*,
     radial stability, at all probe currents (Eq. 19 + radial model only).
  4. Phase boundary audit (layer 2): Omega_min and U(1) phase-model rate ONLY
     where the phase fit is calibrated; elsewhere "not evaluated".

The HH reference firing rate is reported as a separate, independent measurement
wherever HH is simulated. It is not the phase-model rate.

It imports the frozen modules but never modifies them or the frozen table.
New HH output is independently generated and labelled as such; it is not author
data. No claim of validation or perfection is made.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from u1_neuron import U1Parameters, s_of_current, radial_fixed_points
from hh_reference import simulate_hh
from hh_phase_fit import load_phase_fit_table, interpolate_phase_fit

ROOT = Path(__file__).parent
TABLE = ROOT / "hh_phase_fit_table.json"

# Printed Eq. (19) coefficients (author-side evidence, frozen).
PRINTED_ABC = (-15.4037, 0.146443, 6.70533)

# Paper-reported HH bifurcation currents (comparison targets, not forced).
PAPER_LOWER = 9.780
PAPER_UPPER = 154.527

P = U1Parameters()
P1, P2 = P.p1_mv, P.p2_mv


# --------------------------------------------------------------------------
# 1. Invert the radial fixed-point bracket for s at fixed radius r.
# --------------------------------------------------------------------------
def solve_s_from_radius_both(r_mv: float) -> tuple[float, float]:
    """Return BOTH roots (s_hi, s_lo) of Eq. (13) bracket = 0 at fixed r.

    Bracket is quadratic in s:
        3 s^2 + (-2(p1+p2) + 3r) s + (p1 p2 - (p1+p2) r + r^2) = 0.
    """
    A = 3.0
    B = -2.0 * (P1 + P2) + 3.0 * r_mv
    C = P1 * P2 - (P1 + P2) * r_mv + r_mv * r_mv
    disc = B * B - 4.0 * A * C
    if disc < 0:
        raise ValueError(f"No real s for r={r_mv} (disc={disc})")
    root = np.sqrt(disc)
    return float((-B + root) / (2.0 * A)), float((-B - root) / (2.0 * A))


def choose_branch(s_hi: float, s_lo: float, reference_s: float) -> tuple[float, str]:
    """Pick the root closest to reference_s; report which branch."""
    if abs(s_hi - reference_s) <= abs(s_lo - reference_s):
        return s_hi, "upper"
    return s_lo, "lower"


# --------------------------------------------------------------------------
# 2. Reconstruction + refit, kept separate per evidence set.
# --------------------------------------------------------------------------
def reconstruct(currents, radii):
    """Return per-point dicts with both roots, selected branch, and distance."""
    records = []
    prev_s = None
    for I, r in zip(currents, radii):
        s_hi, s_lo = solve_s_from_radius_both(float(r))
        if prev_s is None:
            prev_s = s_of_current(float(I))  # anchor branch to printed s
        s_sel, branch = choose_branch(s_hi, s_lo, prev_s)
        prev_s = s_sel
        s_paper = s_of_current(float(I))
        records.append({
            "I": float(I), "r": float(r), "s_hi": s_hi, "s_lo": s_lo,
            "branch": branch, "s_recon": s_sel, "s_paper": s_paper,
            "dist": abs(s_sel - s_paper),
        })
    return records


def refit(records):
    I = np.array([rec["I"] for rec in records])
    s = np.array([rec["s_recon"] for rec in records])
    M = np.column_stack([np.ones_like(I), I, np.log(I)])
    coeff, *_ = np.linalg.lstsq(M, s, rcond=None)
    pred = coeff[0] + coeff[1] * I + coeff[2] * np.log(I)
    resid = s - pred
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    ss_tot = float(np.sum((s - np.mean(s)) ** 2))
    r2 = 1.0 - float(np.sum(resid ** 2)) / ss_tot if ss_tot > 0 else float("nan")
    return coeff, rmse, r2


def branch_switches(records):
    switches = []
    for a, b in zip(records, records[1:]):
        if a["branch"] != b["branch"]:
            switches.append((a["I"], b["I"], a["branch"], b["branch"]))
    return switches


# --------------------------------------------------------------------------
# 3. HH amplitude + independent HH rate (safe).
# --------------------------------------------------------------------------
def hh_amplitude_and_rate(I: float):
    try:
        res = simulate_hh(I, duration_ms=400.0, dt_ms=0.02, transient_ms=150.0)
    except Exception as exc:  # noqa: BLE001 - report, do not abort
        return None, f"FAIL({type(exc).__name__})"
    rate = res["rate_hz"]
    v = np.asarray(res["voltage_mv"])
    t = np.asarray(res["time_ms"])
    mask = t >= 150.0
    if rate is None or rate == 0.0 or not np.any(mask):
        return None, rate
    amp = 0.5 * (float(np.max(v[mask])) - float(np.min(v[mask])))
    if amp <= 0:
        return None, rate
    return amp, rate


def sweep_reconstruction():
    """Denser independent HH sweep -> reconstruct s (separate evidence set)."""
    grid = sorted(set(np.round(np.linspace(15.0, 46.3, 12), 4).tolist()))
    currents, radii = [], []
    for I in grid:
        amp, _rate = hh_amplitude_and_rate(I)
        if amp is None:
            continue
        currents.append(I)
        radii.append(amp)
    return reconstruct(currents, radii)


# --------------------------------------------------------------------------
# 4. Radial boundary audit (layer 1) + independent HH rate.
# --------------------------------------------------------------------------
def radial_snapshot(I: float):
    roots = radial_fixed_points(I, P)
    s = s_of_current(I)
    disc = P1 * P1 - 2 * P1 * P2 + P2 * P2 + 2 * P1 * s + 2 * P2 * s - 3 * s * s
    return {"I": I, "s": s, "disc": disc,
            "stable": roots["stable_cycle"], "unstable": roots["unstable_cycle"]}


def stability_label(snap) -> str:
    st, un = snap["stable"], snap["unstable"]
    if st is None and un is None:
        return "rest only"
    if un is None:
        return "stable cycle"
    if un <= 1e-3:
        return "collision (unstable->0)"
    return "bistable"


def boundary_currents():
    q0_roots = np.roots([3.0, -2.0 * (P1 + P2), P1 * P2])
    out = []
    for s_root in sorted(q0_roots):
        grid = np.geomspace(0.5, 500.0, 4000)
        vals = np.array([s_of_current(float(x)) - float(s_root) for x in grid])
        roots = []
        for i in range(len(grid) - 1):
            if vals[i] == 0.0 or vals[i] * vals[i + 1] < 0:
                roots.append(brentq(lambda x: s_of_current(x) - float(s_root),
                                    grid[i], grid[i + 1]))
        out.append((float(s_root), roots))
    return out


# --------------------------------------------------------------------------
# 5. Phase boundary audit (layer 2), gated to the calibrated range.
# --------------------------------------------------------------------------
def phase_layer():
    fits = load_phase_fit_table(TABLE)
    lo = min(f.current_uA_cm2 for f in fits)
    hi = max(f.current_uA_cm2 for f in fits)
    return fits, lo, hi


def phase_quantities(fits, I: float):
    """Return (omega_min, phase_rate) or None if outside calibration."""
    lo = min(f.current_uA_cm2 for f in fits)
    hi = max(f.current_uA_cm2 for f in fits)
    if I < lo or I > hi:
        return None
    fit = interpolate_phase_fit(fits, I)
    r_ref = fit.phase_reference_radius_mv
    grid = np.linspace(0.0, 2.0 * np.pi, 4097)
    speeds = fit.angular_velocity(grid, r_ref)
    omega_min = float(np.min(speeds))
    try:
        rate = fit.rate_from_fit_hz()
    except ValueError:
        rate = float("nan")
    return omega_min, rate


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
def _print_refit(title, records):
    coeff, rmse, r2 = refit(records)
    print(f"{title}: n={len(records)}  RMSE={rmse:.6f} mV  R^2={r2:.6f}")
    for name, rc, pc in zip(("a", "b", "c"), coeff, PRINTED_ABC):
        print(f"    {name}: refit={rc:12.6f}  printed={pc:12.6f}  delta={rc - pc:+11.6f}")
    return coeff


def main():
    print("=" * 82)
    print("EQUATION 19 FITTING AUDIT  (reconstructive; read-only)")
    print("=" * 82)
    print(f"p1={P1} mV, p2={P2} mV")
    print(f"Printed Eq. (19): a={PRINTED_ABC[0]}, b={PRINTED_ABC[1]}, c={PRINTED_ABC[2]}")
    print("Authors' original (I, s) dataset and fitting code: NOT in repository.")
    print()

    # ---- Evidence set 1: 7 frozen points --------------------------------
    frozen = load_phase_fit_table(TABLE)
    fI = [f.current_uA_cm2 for f in frozen]
    fr = [f.hh_radius_mv for f in frozen]
    rec_frozen = reconstruct(fI, fr)

    print("-" * 82)
    print("1. FROZEN-7 RECONSTRUCTION (both roots recorded; branch not hidden)")
    print("-" * 82)
    print(f"{'I':>7} {'r_hh':>8} {'s_hi':>9} {'s_lo':>9} {'br':>5} "
          f"{'s_recon':>9} {'s_paper':>9} {'dist':>8}")
    for rec in rec_frozen:
        print(f"{rec['I']:7.2f} {rec['r']:8.3f} {rec['s_hi']:9.4f} {rec['s_lo']:9.4f} "
              f"{rec['branch']:>5} {rec['s_recon']:9.4f} {rec['s_paper']:9.4f} "
              f"{rec['dist']:8.4f}")
    sw = branch_switches(rec_frozen)
    print(f"Branch switches (frozen-7): {sw if sw else 'none'}")
    print()
    _print_refit("2. FROZEN-7 REFIT", rec_frozen)
    print()

    # ---- Evidence set 2: denser independent HH sweep --------------------
    rec_sweep = sweep_reconstruction()
    print("-" * 82)
    print("3. DENSER HH SWEEP (separate evidence set; not pooled with frozen-7)")
    print("-" * 82)
    if rec_sweep:
        sw2 = branch_switches(rec_sweep)
        print(f"Sweep currents reconstructed: {[round(r['I'], 2) for r in rec_sweep]}")
        print(f"Branch switches (sweep): {sw2 if sw2 else 'none'}")
        _print_refit("SWEEP REFIT", rec_sweep)
    else:
        print("No valid HH amplitudes in sweep range.")
    print()

    # ---- Layer 1: radial boundary audit ---------------------------------
    print("-" * 82)
    print("4. RADIAL BOUNDARY AUDIT (layer 1: Eq. 19 + radial model only)")
    print("-" * 82)
    for s_root, currents_at in boundary_currents():
        print(f"Q0 root s={s_root:10.5f} -> I = {currents_at}")
    print(f"Paper HH bifurcations: lower={PAPER_LOWER}, upper={PAPER_UPPER}")
    print()
    probe = sorted({9.0, 9.78, 10.0, 12.0, 15.0, 20.0, 26.28, 28.45, 30.0, 35.0,
                    40.0, 46.3, 150.0, 154.53, 155.0, 158.9, 160.0})
    print(f"{'I':>7} {'s':>9} {'disc':>10} {'stable':>9} {'unstable':>9} "
          f"{'stability':>20} {'HH rate(indep)':>15}")
    for I in probe:
        snap = radial_snapshot(I)
        st = "None" if snap["stable"] is None else f"{snap['stable']:.3f}"
        un = "None" if snap["unstable"] is None else f"{snap['unstable']:.3f}"
        _amp, rate = hh_amplitude_and_rate(I)
        rate_s = rate if isinstance(rate, str) else (f"{rate:.3f}" if rate is not None else "None")
        print(f"{I:7.2f} {snap['s']:9.4f} {snap['disc']:10.4f} {st:>9} {un:>9} "
              f"{stability_label(snap):>20} {rate_s:>15}")
    print()

    # ---- Layer 2: phase boundary audit (gated) --------------------------
    fits, lo, hi = phase_layer()
    print("-" * 82)
    print(f"5. PHASE BOUNDARY AUDIT (layer 2: valid calibration [{lo:g}, {hi:g}] uA/cm^2)")
    print("-" * 82)
    print(f"{'I':>7} {'Omega_min':>12} {'phase rate(Hz)':>16}")
    for I in probe:
        q = phase_quantities(fits, I)
        if q is None:
            print(f"{I:7.2f} {'not evaluated: phase calibration unavailable':>28}")
        else:
            print(f"{I:7.2f} {q[0]:12.6f} {q[1]:16.3f}")
    print()
    print("HH rate column is an independent HH measurement, not the phase-model rate.")
    print("New HH values are independently generated, not author data.")
    print("No claim of validation or perfection is made or implied.")


if __name__ == "__main__":
    main()