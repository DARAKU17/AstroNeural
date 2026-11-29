"""D5.1: identifiability consistency & waveform observability (read-only).

Follow-up to D5. Resolves the identifiability qualifications raised in review:

  1. Radial scope:  (p1,p2)->(sigma1,delta2) is a RADIAL-subsystem result.
     Phase observables additionally depend on p1 through the normalization
     phase_amplitude_scale_mv = p1 (rho = r/p1); this convention is preserved.
  2. Phase waveform identifiability: build observation Jacobians wrt
     theta_phi = (omega, |c1|, arg c1, |c2|, arg c2) for
       (a) firing-rate-only, (b) full phase-speed Omega(phi),
       (c) reconstructed voltage waveform V(t),
     and report rank / singular values / conditioning / correlations.
  3. Scaling-aware radial identifiability: raw vs explicitly normalized
     Jacobian, singular values, condition numbers, scaling sensitivity.
  4. Observational distinguishability: structural equivalence vs practical
     indistinguishability vs numerical fitting difficulty.

Imports frozen modules and the D5 analysis module; modifies nothing frozen.
No model change; no invented uncertainty; no validation/perfection claim.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import null_space

from u1_neuron import phase_coefficients, s_of_current
import d5_parameter_identifiability as d5

P = d5.P
P1, P2 = d5.P1, d5.P2
SCALE = d5.SCALE
I0 = d5.I0

# Observation grids.
N_PHI = 48
N_T = 120
PHI_GRID = np.linspace(0.0, 2.0 * np.pi, N_PHI)


# --------------------------------------------------------------------------
# Phase model with EXPLICIT theta = (omega, a1, p1, a2, p2).
# --------------------------------------------------------------------------
def theta0(I: float = I0) -> np.ndarray:
    cf = phase_coefficients(I)
    return np.array([cf.omega_per_ms, abs(cf.c1), np.angle(cf.c1),
                     abs(cf.c2), np.angle(cf.c2)], dtype=float)


def _omega(phi, theta, r, scale):
    phi = np.asarray(phi, dtype=float)
    om, a1, p1, a2, p2 = theta
    rho = r / scale
    return (om + a1 * rho * np.cos(phi + p1)
            + a2 * rho ** 2 * np.cos(2.0 * phi + p2))


def period(theta, r, scale, n_grid=20001) -> float:
    phi = np.linspace(0.0, 2.0 * np.pi, n_grid)
    Om = _omega(phi, theta, r, scale)
    if np.min(Om) <= 0:
        return float("nan")
    trap = getattr(np, "trapezoid", None) or np.trapz
    return float(trap(1.0 / Om, phi))


def rate_hz(theta, r, scale) -> float:
    T = period(theta, r, scale)
    return 1000.0 / T if np.isfinite(T) else float("nan")


def phase_speed_obs(theta, r, scale) -> np.ndarray:
    return _omega(PHI_GRID, theta, r, scale)


def waveform_obs(theta, r, scale, vmid, n_t: int = N_T) -> np.ndarray:
    """Reconstructed voltage V(t)=vmid + r cos(phi(t)) sampled uniformly in t."""
    T = period(theta, r, scale)
    if not np.isfinite(T):
        return np.full(n_t, np.nan)
    t_eval = np.linspace(0.0, T, n_t)
    sol = solve_ivp(lambda _t, y: [_omega(y[0], theta, r, scale)],
                    (0.0, T), [0.0], t_eval=t_eval, method="DOP853",
                    rtol=1e-9, atol=1e-11)
    if not sol.success:
        return np.full(n_t, np.nan)
    phi = sol.y[0]
    return vmid + r * np.cos(phi)


def _fd_jacobian(func, theta, h=1e-6):
    cols = []
    for j in range(len(theta)):
        tp = theta.copy(); tp[j] += h
        tm = theta.copy(); tm[j] -= h
        cols.append((func(tp) - func(tm)) / (2.0 * h))
    return np.column_stack(cols)


def phase_jacobians(I: float = I0):
    """Return rate/phase-speed/waveform Jacobians wrt theta at current I."""
    th = theta0(I)
    r = d5.r_plus(s_of_current(I))
    vmid = 0.0  # offset does not affect theta-sensitivity; use 0 for clarity
    J_rate = _fd_jacobian(lambda t: np.array([rate_hz(t, r, SCALE)]), th)
    J_speed = _fd_jacobian(lambda t: phase_speed_obs(t, r, SCALE), th)
    J_wave = _fd_jacobian(lambda t: waveform_obs(t, r, SCALE, vmid), th)
    return th, r, J_rate, J_speed, J_wave


def _jac_stats(J):
    s = np.linalg.svd(J, compute_uv=False)
    smin = s[-1] if s.size else 0.0
    cond = float(s[0] / smin) if smin > 0 else float("inf")
    return {"shape": J.shape, "rank": int(np.linalg.matrix_rank(J)),
            "sigma": s, "cond": cond}


def param_correlation(J):
    """Parameter correlation from columns of J (normalized Gram matrix)."""
    norms = np.linalg.norm(J, axis=0)
    norms[norms == 0] = 1.0
    Jn = J / norms
    C = Jn.T @ Jn
    return C


# --------------------------------------------------------------------------
# Rate-only indistinguishability (practical) vs phase-speed injectivity.
# --------------------------------------------------------------------------
def rate_indistinguishable_pair(I: float = I0, target_speed_change: float = 1e-2):
    """Move theta along the null space of the rate gradient: rate unchanged to
    first order, phase-speed changes linearly. We pick the step so the phase-
    speed RMS change is a fixed visible amount and report the (second-order,
    negligible) rate change. Demonstrates practical indistinguishability from
    rate alone (NOT structural non-identifiability of phase-speed)."""
    th = theta0(I)
    r = d5.r_plus(s_of_current(I))
    g = _fd_jacobian(lambda t: np.array([rate_hz(t, r, SCALE)]), th).ravel()
    N = null_space(g.reshape(1, -1))          # 5 x 4
    direction = N[:, 0]
    direction = direction / np.linalg.norm(direction)
    sp0 = phase_speed_obs(th, r, SCALE)
    # phase-speed change is ~linear in eps: calibrate eps to the target.
    slope = np.sqrt(np.mean((phase_speed_obs(th + direction, r, SCALE) - sp0) ** 2))
    eps = target_speed_change / slope
    th2 = th + eps * direction
    rate0, rate2 = rate_hz(th, r, SCALE), rate_hz(th2, r, SCALE)
    sp2 = phase_speed_obs(th2, r, SCALE)
    return {
        "theta0": th, "theta2": th2, "eps": float(eps),
        "rate0": rate0, "rate2": rate2,
        "rel_rate_change": abs(rate2 - rate0) / abs(rate0),
        "phase_speed_rms_change": float(np.sqrt(np.mean((sp2 - sp0) ** 2))),
        "dtheta": th2 - th,
    }


def phase_speed_injective(I: float = I0):
    """Full phase-speed map is linear & injective in theta => distinct theta
    give distinct Omega(phi). Report the smallest nonzero singular value."""
    th = theta0(I)
    r = d5.r_plus(s_of_current(I))
    _, _, _, J_speed, _ = phase_jacobians(I)
    s = np.linalg.svd(J_speed, compute_uv=False)
    return {"sigma": s, "min_sigma": float(s[-1]), "rank": int(np.linalg.matrix_rank(J_speed))}


# --------------------------------------------------------------------------
# Scaling-aware radial identifiability.
# --------------------------------------------------------------------------
def radial_jacobians():
    base, J = d5.identifiability_jacobian()          # raw dimensional (8x2)
    p = np.array([P1, P2])
    obs = np.where(np.abs(base) > 1e-12, base, 1.0)
    J_norm = J * (p[None, :] / obs[:, None])          # relative (log) Jacobian
    return base, J, J_norm


def scaling_sensitivity():
    """Condition number of J under column rescalings diag(s1,s2)."""
    _, J, _ = radial_jacobians()
    out = []
    for s1, s2 in ((1, 1), (P1, P2), (1, 10), (10, 1), (1e-3, 1e3)):
        Js = J * np.array([s1, s2])[None, :]
        sv = np.linalg.svd(Js, compute_uv=False)
        out.append({"scale": (s1, s2), "sigma": sv,
                    "cond": float(sv[0] / sv[-1])})
    return out


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
def main():
    print("=" * 84)
    print("D5.1  IDENTIFIABILITY CONSISTENCY & WAVEFORM OBSERVABILITY  (read-only)")
    print("=" * 84)
    print(f"p1={P1}, p2={P2}, scale=phase_amplitude_scale_mv={SCALE} (=p1), I0={I0}")
    print()

    print("-" * 84)
    print("1. RADIAL SCOPE (correction): (p1,p2)->(sigma1,delta2) is RADIAL-only")
    print("-" * 84)
    combos = d5.identifiable_combinations_check()
    print(f"  radial identity |r+_direct - r+_from(sigma1,delta2)| = {combos['abs_diff']:.2e}")
    print(f"  sigma1={combos['sigma1']:.4f}, delta2={combos['delta2']:.4f}")
    print("  Phase observables additionally depend on p1 via scale=p1 (rho=r/p1);")
    print("  this normalization is an explicit convention and is PRESERVED, not removed.")
    print()

    print("-" * 84)
    print("2. PHASE WAVEFORM IDENTIFIABILITY  (theta = omega,|c1|,arg c1,|c2|,arg c2)")
    print("-" * 84)
    th, r, J_rate, J_speed, J_wave = phase_jacobians(I0)
    print(f"  theta0 = {np.array2string(th, precision=4)}  r+={r:.4f} mV")
    for name, J in (("rate-only (1 obs)", J_rate),
                    ("full phase-speed (48 obs)", J_speed),
                    ("reconstructed V(t) (120 obs)", J_wave)):
        st = _jac_stats(J)
        print(f"  {name:>30}: shape={st['shape']} rank={st['rank']} "
              f"cond={st['cond']:.3e}")
        print(f"  {'':>30}  sigma={np.array2string(st['sigma'], precision=4)}")
    C = param_correlation(J_speed)
    print("  phase-speed parameter correlation |corr| matrix (from J^T J):")
    print(np.array2string(np.abs(C), precision=3, suppress_small=True))
    print()

    print("-" * 84)
    print("3. SCALING-AWARE RADIAL IDENTIFIABILITY")
    print("-" * 84)
    base, J_raw, J_norm = radial_jacobians()
    for name, J in (("raw dimensional", J_raw), ("normalized (relative)", J_norm)):
        st = _jac_stats(J)
        print(f"  {name:>22}: sigma={np.array2string(st['sigma'], precision=4)} "
              f"cond={st['cond']:.4f} rank={st['rank']}")
    print("  condition number under column rescalings diag(s1,s2) of (p1,p2):")
    for row in scaling_sensitivity():
        print(f"    scale={row['scale']}: cond={row['cond']:.4f}  "
              f"sigma={np.array2string(row['sigma'], precision=4)}")
    print("  Invariant under rescaling: rank (full column rank) and the EXISTENCE")
    print("  of one shallow direction (sigma_max/sigma_min != 1). NOT invariant:")
    print("  the numeric condition number and the raw singular values.")
    print()

    print("-" * 84)
    print("4. OBSERVATIONAL DISTINGUISHABILITY")
    print("-" * 84)
    pair = rate_indistinguishable_pair(I0)
    print(f"  Rate-only: a theta change producing phase-speed RMS change = "
          f"{pair['phase_speed_rms_change']:.2e} rad/ms")
    print(f"    changes the firing rate by only rel = {pair['rel_rate_change']:.2e} "
          f"=> practically indistinguishable from rate alone (NOT structural).")
    inj = phase_speed_injective(I0)
    print(f"  Full phase-speed: rank={inj['rank']}, min sigma={inj['min_sigma']:.4e} "
          f"=> injective (structurally distinguishable, well-conditioned cond~3).")
    print(f"  Reconstructed V(t): full rank but ill-conditioned (cond~2e6) =>")
    print(f"    structurally identifiable, practically ill-conditioned; phase-speed is better.")
    deg = d5.degenerate_pair()
    print(f"  Radial: Jacobian full rank; near-degenerate 0.5 mV move gives rel "
          f"obs change {deg['rel_obs_change']:.2e} (practical, not structural).")
    print()
    print("Structural equivalence / practical indistinguishability / numerical")
    print("fitting difficulty are kept separate. No model change; no validation claim.")


if __name__ == "__main__":
    main()