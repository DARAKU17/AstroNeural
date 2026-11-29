"""D6: transient dynamics & dynamical identifiability (read-only).

Follows D5/D5.1. D5 proved A is NOT recoverable from steady-state observables.
D6 asks: what TRANSIENT measurements recover the radial dynamics, and can the
transient distinguish the U(1) radial flow from competing relaxation models?

Radial ODE at fixed current I (s=s(I) fixed):
    rdot = A r B(r),  B(r) = r^2 + beta r + Q0,
    beta = 3s - p1 - p2,  Q0 = p1 p2 - 2(p1+p2)s + 3 s^2.
Fixed points r=0 and r_pm = 1/2[(p1+p2-3s) +/- sqrt(D)] (D=(p1-p2)^2+2(p1+p2)s-3s^2).

A is a PURE TIME SCALE: r(t;A,p1,p2) = R(A t; p1,p2). Hence:
  * implicit solution  A t = H(r) - H(r0),  H = antiderivative of 1/(r B(r))
    (partial fractions) => A is the slope of H(r(t)) vs t (given p1,p2);
  * local relaxation rate  lambda = A r_s (r_s - r_u)  (r_s stable, r_u unstable),
    tau_rel = 1/|lambda|;
  * A is identifiable from the transient time-scale; p1,p2 from the shape.

Imports frozen modules and the D5 module; modifies nothing frozen.
No invented biological noise (synthetic noise is explicitly labelled exploratory).
No model change; no validation/perfection claim.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from u1_neuron import s_of_current
import d5_parameter_identifiability as d5

P = d5.P
P1, P2 = d5.P1, d5.P2
A = d5.A
I0 = d5.I0


# --------------------------------------------------------------------------
# Radial flow pieces (analytic).
# --------------------------------------------------------------------------
def beta_Q0(I: float, p1: float = P1, p2: float = P2):
    s = s_of_current(I)
    beta = 3.0 * s - p1 - p2
    Q0 = p1 * p2 - 2.0 * (p1 + p2) * s + 3.0 * s * s
    return beta, Q0


def B_of_r(r, I, p1: float = P1, p2: float = P2):
    beta, Q0 = beta_Q0(I, p1, p2)
    return r * r + beta * r + Q0


def fixed_points(I: float, p1: float = P1, p2: float = P2):
    s = s_of_current(I)
    rp = d5.r_plus(s, p1, p2)
    rm = d5.r_minus(s, p1, p2)
    return rp, rm


def H_antideriv(r, I, p1: float = P1, p2: float = P2):
    """Antiderivative of 1/(r B(r)) via partial fractions (given p1,p2)."""
    rp, rm = fixed_points(I, p1, p2)
    _, Q0 = beta_Q0(I, p1, p2)
    if not np.isfinite(rp) or not np.isfinite(rm) or abs(rp - rm) < 1e-12 or abs(Q0) < 1e-12:
        return np.nan
    return ((1.0 / Q0) * np.log(abs(r))
            + (1.0 / (rp * (rp - rm))) * np.log(abs(r - rp))
            - (1.0 / (rm * (rp - rm))) * np.log(abs(r - rm)))


def simulate_radial(I, a, p1, p2, r0, T, dt):
    """Integrate rdot = a r B(r) with EXPLICIT (a,p1,p2) (analysis; read-only)."""
    beta, Q0 = beta_Q0(I, p1, p2)

    def rhs(_t, y):
        r = max(0.0, float(y[0]))
        return [a * r * (r * r + beta * r + Q0)]

    t_eval = np.arange(0.0, T + 0.5 * dt, dt)
    t_eval = t_eval[t_eval <= T + 1e-12]
    if t_eval.size == 0 or t_eval[-1] < T:
        t_eval = np.append(t_eval, T)
    sol = solve_ivp(rhs, (0.0, T), [float(r0)], t_eval=t_eval,
                    method="DOP853", rtol=1e-10, atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.t, sol.y[0]


def A_from_transient(t, r, I, p1: float = P1, p2: float = P2):
    """Recover A as the slope of H(r(t)) vs t (given p1,p2)."""
    Hv = np.array([H_antideriv(x, I, p1, p2) for x in r])
    good = np.isfinite(Hv)
    return float(np.polyfit(t[good], Hv[good], 1)[0])


def relaxation_rate(I, a: float = A, p1: float = P1, p2: float = P2):
    rp, rm = fixed_points(I, p1, p2)
    if not np.isfinite(rp) or not np.isfinite(rm):
        return float("nan")
    return a * rp * (rp - rm)


def tau_rel(I, a: float = A, p1: float = P1, p2: float = P2):
    lam = relaxation_rate(I, a, p1, p2)
    return float(1.0 / abs(lam)) if np.isfinite(lam) and lam != 0 else float("nan")


# --------------------------------------------------------------------------
# 3. Identifiability of (A,p1,p2) from a transient trajectory.
# --------------------------------------------------------------------------
def trajectory_jacobian(I=I0, a=A, p1=P1, p2=P2, r0=10.0, T=None, dt=0.02, n_t=80):
    if T is None:
        T = 4.0 * tau_rel(I, a, p1, p2)
    t_eval = np.linspace(0.0, T, n_t)
    base_t, base_r = simulate_radial(I, a, p1, p2, r0, T, dt)
    base = np.interp(t_eval, base_t, base_r)

    def sample(aa, pp1, pp2):
        tt, rr = simulate_radial(I, aa, pp1, pp2, r0, T, dt)
        return np.interp(t_eval, tt, rr)

    h = 1e-6
    cols = [
        (sample(a + h, p1, p2) - sample(a - h, p1, p2)) / (2 * h),
        (sample(a, p1 + h, p2) - sample(a, p1 - h, p2)) / (2 * h),
        (sample(a, p1, p2 + h) - sample(a, p1, p2 - h)) / (2 * h),
    ]
    J = np.column_stack(cols)
    return t_eval, base, J


def param_correlation(J):
    norms = np.linalg.norm(J, axis=0)
    norms[norms == 0] = 1.0
    Jn = J / norms
    return Jn.T @ Jn


def near_degenerate_trajectory(I=I0, step=0.5):
    t_eval, base, J = trajectory_jacobian(I)
    _U, S, Vt = np.linalg.svd(J, full_matrices=False)
    v = Vt[-1]
    a2, p12, p22 = A + step * v[0], P1 + step * v[1], P2 + step * v[2]
    if p12 <= p22 or p22 <= 0:
        a2, p12, p22 = A - step * v[0], P1 - step * v[1], P2 - step * v[2]
    tt, rr = simulate_radial(I, a2, p12, p22, 10.0, t_eval[-1], 0.02)
    new = np.interp(t_eval, tt, rr)
    rel = np.linalg.norm(new - base) / np.linalg.norm(base)
    return {"sigma": S, "cond": float(S[0] / S[-1]), "v_min": v,
            "a2": a2, "p12": p12, "p22": p22, "rel_change": float(rel)}


# --------------------------------------------------------------------------
# 4. Model discrimination: U(1) (non-exponential) vs pure exponential.
# --------------------------------------------------------------------------
def non_exponentiality(I=I0, a=A, p1=P1, p2=P2, r0=10.0):
    rp, _ = fixed_points(I, p1, p2)
    T = 4.0 * tau_rel(I, a, p1, p2)
    t, r = simulate_radial(I, a, p1, p2, r0, T, 0.01)
    delta = r - rp
    mask = np.abs(delta) > 1e-9
    y = np.log(np.abs(delta[mask]))
    # Linear fit R^2: exponential => 1.0; U(1) nonlinear => < 1.
    coef = np.polyfit(t[mask], y, 1)
    pred = np.polyval(coef, t[mask])
    ss_res = np.sum((y - pred) ** 2)
    ss_tot = np.sum((y - np.mean(y)) ** 2)
    r2 = 1.0 - ss_res / ss_tot
    # Instantaneous rate variation along the trajectory.
    inst = a * r * (r * r + beta_Q0(I, p1, p2)[0] * r + beta_Q0(I, p1, p2)[1]) / (r - rp)
    inst = inst[mask]
    cv = float(np.std(inst) / abs(np.mean(inst)))
    return {"r2_log": float(r2), "inst_rate_cv": cv,
            "inst_rate_min": float(np.min(inst)), "inst_rate_max": float(np.max(inst)),
            "lambda_asym": relaxation_rate(I, a, p1, p2)}


# --------------------------------------------------------------------------
# 5. Noise & temporal sampling (synthetic, explicitly exploratory).
# --------------------------------------------------------------------------
def noise_recovery(sigma_mv, dt, seed=0, n_t=80, I=I0):
    rng = np.random.default_rng(seed)
    T = 4.0 * tau_rel(I)
    t, r = simulate_radial(I, A, P1, P2, 10.0, T, dt)
    r_noisy = r + rng.normal(0.0, sigma_mv, size=r.shape)
    A_rec = A_from_transient(t, r_noisy, I, P1, P2)
    rel = abs(A_rec - A) / abs(A)
    return {"sigma": sigma_mv, "dt": dt, "A_rec": A_rec, "rel_err": rel}


def joint_fit_noise(sigma_mv, dt, seed=1, I=I0):
    """Joint (A,p1,p2) fit to a noisy transient (exploratory)."""
    rng = np.random.default_rng(seed)
    T = 4.0 * tau_rel(I)
    t, r = simulate_radial(I, A, P1, P2, 10.0, T, dt)
    r_noisy = r + rng.normal(0.0, sigma_mv, size=r.shape)

    def resid(theta):
        a, p1, p2 = theta
        if p1 <= p2 or p2 <= 0 or a >= 0:
            return np.full_like(r_noisy, 1e6)
        try:
            tt, rr = simulate_radial(I, a, p1, p2, 10.0, T, dt)
        except Exception:
            return np.full_like(r_noisy, 1e6)
        return rr - r_noisy

    sol = least_squares(resid, x0=[A, P1, P2], method="lm", max_nfev=400)
    a, p1, p2 = sol.x
    return {"sigma": sigma_mv, "dt": dt,
            "A_rel": abs(a - A) / abs(A),
            "p1_rel": abs(p1 - P1) / P1, "p2_rel": abs(p2 - P2) / P2}


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
def main():
    print("=" * 84)
    print("D6  TRANSIENT DYNAMICS & DYNAMICAL IDENTIFIABILITY  (read-only)")
    print("=" * 84)
    rp, rm = fixed_points(I0)
    beta, Q0 = beta_Q0(I0)
    print(f"I0={I0}, s={s_of_current(I0):.4f}, r+={rp:.4f}, r-={rm:.4f}")
    print(f"beta={beta:.4f}, Q0={Q0:.4f}, A={A:.6e}, tau_rel(I0)={tau_rel(I0):.4f} ms")
    print()

    print("-" * 84)
    print("1. ANALYTIC TRANSIENT SOLUTION + A RECOVERY (noise-free)")
    print("-" * 84)
    T = 4.0 * tau_rel(I0)
    t, r = simulate_radial(I0, A, P1, P2, 10.0, T, 0.01)
    A_rec = A_from_transient(t, r, I0, P1, P2)
    print(f"  A recovered from H(r(t)) slope = {A_rec:.8e}")
    print(f"  true A                          = {A:.8e}")
    print(f"  relative error                  = {abs(A_rec - A) / abs(A):.2e}")
    print("  => A is exactly the transient time-scale (given p1,p2).")
    print()

    print("-" * 84)
    print("2. RELAXATION TIME vs OPERATING POINT")
    print("-" * 84)
    print(f"{'I':>7} {'r+':>9} {'r-':>9} {'lambda':>12} {'tau_rel(ms)':>12}")
    for I in (15.0, 20.0, 26.28, 30.0, 35.0, 40.0, 46.3):
        rpi, rmi = fixed_points(I)
        print(f"{I:7.2f} {rpi:9.4f} {rmi:9.4f} "
              f"{relaxation_rate(I):12.5f} {tau_rel(I):12.5f}")
    print("  tau_rel varies with operating point through r+(s), r-(s).")
    print()

    print("-" * 84)
    print("3. IDENTIFIABILITY OF (A,p1,p2) FROM A TRANSIENT")
    print("-" * 84)
    t_eval, base, J = trajectory_jacobian(I0)
    sv = np.linalg.svd(J, compute_uv=False)
    # Scaling-aware (relative) Jacobian: columns scaled by param/obs magnitude.
    pscale = np.array([abs(A), P1, P2])
    obs_scale = max(np.max(np.abs(base)), 1e-12)
    J_norm = J * (pscale[None, :] / obs_scale)
    sv_n = np.linalg.svd(J_norm, compute_uv=False)
    print(f"  trajectory Jacobian shape={J.shape} (samples x (A,p1,p2))")
    print(f"  raw singular values = {np.array2string(sv, precision=4)}  "
          f"cond = {sv[0] / sv[-1]:.3e}")
    print(f"  normalized singular values = {np.array2string(sv_n, precision=4)}  "
          f"cond = {sv_n[0] / sv_n[-1]:.3e}  (scale-free)")
    print(f"  rank = {np.linalg.matrix_rank(J)} (full => local structural identifiability)")
    C = param_correlation(J)
    print("  parameter correlation |corr| (from J^T J):")
    print(np.array2string(np.abs(C), precision=3, suppress_small=True))
    nd = near_degenerate_trajectory(I0)
    print(f"  near-degenerate move along min-sigma dir (step {0.5}): "
          f"(A,p1,p2)->({nd['a2']:.3e},{nd['p12']:.3f},{nd['p22']:.3f})")
    print(f"    relative trajectory change = {nd['rel_change']:.2e}")
    print("  A is a pure time scale; its identifiability is CONDITIONAL on p1,p2")
    print("  (local rate lambda = A r+(r+-r-) couples A with (p1,p2)).")
    print()

    print("-" * 84)
    print("4. MODEL DISCRIMINATION: U(1) vs PURE EXPONENTIAL")
    print("-" * 84)
    ne = non_exponentiality(I0)
    print(f"  log|r-r+| vs t linear-fit R^2 = {ne['r2_log']:.4f}  (exponential => 1.0)")
    print(f"  instantaneous-rate coeff. of variation = {ne['inst_rate_cv']:.4f}")
    print(f"  instantaneous rate range = [{ne['inst_rate_min']:.4f}, "
          f"{ne['inst_rate_max']:.4f}]  (asymptotic lambda={ne['lambda_asym']:.4f})")
    print("  U(1) approach is NON-exponential (curved log|delta|), unlike a")
    print("  single-exponential relaxation => transient shape discriminates it.")
    print()

    print("-" * 84)
    print("5. NOISE & SAMPLING (synthetic, EXPLORATORY; not biological)")
    print("-" * 84)
    print("  A-only recovery (given p1,p2), rel error of A:")
    print(f"  {'sigma(mV)':>10} {'dt(ms)':>8} {'rel_err(A)':>12}")
    for sigma in (0.1, 0.5, 1.0):
        for dt in (0.01, 0.05, 0.1):
            row = noise_recovery(sigma, dt)
            print(f"  {sigma:10.2f} {dt:8.3f} {row['rel_err']:12.3e}")
    print("  Joint (A,p1,p2) fit, relative errors (ILLUSTRATIVE; optimizer-based,")
    print("  not the identifiability evidence -- the Jacobian above is):")
    print(f"  {'sigma(mV)':>10} {'dt(ms)':>8} {'A_rel':>10} {'p1_rel':>10} {'p2_rel':>10}")
    for sigma in (0.1, 0.5):
        row = joint_fit_noise(sigma, 0.02)
        print(f"  {sigma:10.2f} {0.02:8.3f} {row['A_rel']:10.3e} "
              f"{row['p1_rel']:10.3e} {row['p2_rel']:10.3e}")
    print("  Strong A-(p1,p2) coupling (corr>0.99, cond>>1) is the optimizer-")
    print("  INDEPENDENT evidence that A is only weakly separable from p1,p2; the")
    print("  joint-fit errors above merely illustrate it. Noise/sampling are synthetic")
    print("  and labelled exploratory; no biological noise distribution is assumed.")
    print()
    print("No model change; no validation/perfection claim.")


if __name__ == "__main__":
    main()