"""D12: passive cable foundations -- numerical demonstrations (read-only).

Self-contained (does not import or modify the frozen U(1) modules). Establishes
the passive cable equation from compartmental current balance and validates a
compartmental discretisation against ANALYTICAL solutions:

  * infinite-cable steady state, point current input:  V(x)=V0 exp(-|x-xk|/λ),
    V0 = (I0/2) sqrt(r_m r_i),  λ = sqrt(r_m/r_i).
  * finite sealed-end cable, current injected at x=0, sealed at x=L:
    V(x) = V0 cosh((L-x)/λ)/cosh(L/λ),  V0 = I0 sqrt(r_m r_i)/tanh(L/λ).
  * single-compartment step charging:  V(t)=V_inf (1-exp(-t/τ)), τ=r_m c_m.
  * frequency-dependent (sinusoidal) attenuation: complex λ_ω=λ/sqrt(1+iωτ).

Units (cable-theory per-unit-length, CGS-like but consistent):
  a   [cm]        dendrite radius
  R_m [Ohm cm^2]  specific membrane resistance
  R_i [Ohm cm]    axial (intracellular) resistivity
  C_m [F cm^-2]   specific membrane capacitance
  r_m = R_m/(2 pi a) [Ohm cm]   membrane resistance per unit length
  r_i = R_i/(pi a^2) [Ohm/cm]   axial resistance per unit length
  c_m = C_m 2 pi a   [F/cm]     membrane capacitance per unit length
  λ = sqrt(r_m/r_i) [cm],  τ = r_m c_m [s]
  V [V], I [A], x [cm], t [s].

No biological-validation claim: agreement is with analytical cable theory.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp

FloatArray = NDArray[np.float64]


# --------------------------------------------------------------------------
# Parameters and derived cable quantities.
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class CableParams:
    a_cm: float = 0.5e-4        # 0.5 um radius
    R_m: float = 1.0e4          # Ohm cm^2
    R_i: float = 1.0e2          # Ohm cm
    C_m: float = 1.0e-6         # F/cm^2

    def __post_init__(self) -> None:
        if not (self.a_cm > 0.0 and self.R_m > 0.0
                and self.R_i > 0.0 and self.C_m > 0.0):
            raise ValueError("CableParams require a_cm, R_m, R_i, C_m all > 0.")

    @property
    def r_m(self) -> float:     # Ohm cm
        return self.R_m / (2.0 * np.pi * self.a_cm)

    @property
    def r_i(self) -> float:     # Ohm/cm
        return self.R_i / (np.pi * self.a_cm ** 2)

    @property
    def c_m(self) -> float:     # F/cm
        return self.C_m * 2.0 * np.pi * self.a_cm

    @property
    def lam(self) -> float:     # cm
        return float(np.sqrt(self.r_m / self.r_i))

    @property
    def tau(self) -> float:     # s
        return float(self.r_m * self.c_m)

    def summary(self) -> dict:
        return {"a_cm": self.a_cm, "R_m": self.R_m, "R_i": self.R_i, "C_m": self.C_m,
                "r_m": self.r_m, "r_i": self.r_i, "c_m": self.c_m,
                "lambda_cm": self.lam, "tau_s": self.tau,
                "lambda_um": self.lam * 1e4, "tau_ms": self.tau * 1e3}


# --------------------------------------------------------------------------
# Analytical references.
# --------------------------------------------------------------------------
def infinite_cable_point(I0: float, p: CableParams):
    """Steady V0 and lambda for a point current I0 on an infinite cable."""
    V0 = 0.5 * I0 * np.sqrt(p.r_m * p.r_i)
    return V0, p.lam


def infinite_cable_profile(x, xk: float, I0: float, p: CableParams):
    V0, lam = infinite_cable_point(I0, p)
    return V0 * np.exp(-np.abs(np.asarray(x, float) - xk) / lam)


def finite_sealed_profile(x, L: float, I0: float, p: CableParams):
    """Steady V(x) for current I0 injected at x=0, sealed end at x=L."""
    lam = p.lam
    V0 = I0 * np.sqrt(p.r_m * p.r_i) / np.tanh(L / lam)
    x = np.asarray(x, float)
    return V0 * np.cosh((L - x) / lam) / np.cosh(L / lam)


def single_compartment_step(t, I0: float, g: float, C: float):
    """V(t)=V_inf(1-exp(-t/tau)), V(0)=0; tau=C/g, V_inf=I0/g."""
    tau = C / g
    V_inf = I0 / g
    return V_inf * (1.0 - np.exp(-np.asarray(t, float) / tau))


def complex_lambda(lam: float, tau: float, omega: float) -> complex:
    """Complex space constant lambda_omega = lam / sqrt(1 + i omega tau)."""
    return lam / np.sqrt(1.0 + 1j * omega * tau)


def frequency_attenuation(L: float, p: CableParams, freqs_hz):
    """|V(L)/V(0)| for sinusoidal steady state (semi-infinite, sealed far end).

    Uses the complex lambda: V(x)=V0 exp(-x/lambda_omega); attenuation is
    exp(-L Re(1/lambda_omega)). Monotonically decreasing in frequency (low-pass).
    """
    out = []
    for f in np.asarray(freqs_hz, float):
        omega = 2.0 * np.pi * f
        lw = complex_lambda(p.lam, p.tau, omega)
        att = float(np.exp(-L * np.real(1.0 / lw)))
        out.append(att)
    return np.asarray(out, float)


# --------------------------------------------------------------------------
# Compartmental discretisation (linear cable).
# --------------------------------------------------------------------------
def compartment_geometry(N: int, L: float):
    dx = L / N
    x = (np.arange(N) + 0.5) * dx          # compartment centres
    return dx, x


def compartment_conductances(N: int, L: float, p: CableParams):
    dx, x = compartment_geometry(N, L)
    g_ax = 1.0 / (p.r_i * dx)               # axial conductance between neighbours
    g_m = dx / p.r_m                        # leak conductance of one compartment
    c = p.c_m * dx                          # capacitance of one compartment
    return dx, x, g_ax, g_m, c


def compartment_steady(N: int, L: float, I0: float, p: CableParams,
                       inject: int = 0, sealed: bool = True):
    """Solve the steady compartmental linear system G V = I_inj.

    Sealed ends: no axial current beyond the ends (Neumann). Inject I0 into
    compartment `inject`. Returns (x, V).
    """
    dx, x, g_ax, g_m, c = compartment_conductances(N, L, p)
    G = np.zeros((N, N), float)
    rhs = np.zeros(N, float)
    for i in range(N):
        G[i, i] += g_m
        if i > 0:
            G[i, i] += g_ax; G[i, i - 1] -= g_ax
        if i < N - 1:
            G[i, i] += g_ax; G[i, i + 1] -= g_ax
    rhs[inject] += I0
    V = np.linalg.solve(G, rhs)
    return x, V


def compartment_transient(N: int, L: float, I0: float, p: CableParams,
                          t_eval, inject: int = 0, V0=None):
    """Integrate the linear compartmental ODE with sealed ends (backward-Euler
    is implicit; here we use solve_ivp BDF for a stiff-safe reference)."""
    dx, x, g_ax, g_m, c = compartment_conductances(N, L, p)
    if V0 is None:
        V0 = np.zeros(N, float)
    rhs = np.zeros(N, float); rhs[inject] += I0

    def fun(_t, V):
        dV = np.zeros(N, float)
        for i in range(N):
            ax = 0.0
            if i > 0:
                ax += g_ax * (V[i - 1] - V[i])
            if i < N - 1:
                ax += g_ax * (V[i + 1] - V[i])
            dV[i] = (ax - g_m * V[i] + rhs[i]) / c
        return dV

    sol = solve_ivp(fun, (0.0, float(t_eval[-1])), V0, t_eval=t_eval,
                    method="BDF", rtol=1e-8, atol=1e-10)
    if not sol.success:
        raise RuntimeError(sol.message)
    return x, sol.y


def convergence_sealed(N_list, L, I0, p, x_probe_frac=0.5):
    """Error of compartmental steady state vs the analytical sealed-cable profile
    at a probe point, as N increases (sealed end at L, inject at x=0)."""
    lam = p.lam
    rows = []
    for N in N_list:
        x, V = compartment_steady(N, L, I0, p, inject=0, sealed=True)
        x_probe = x_probe_frac * L
        V_num = float(np.interp(x_probe, x, V))
        V_ana = float(finite_sealed_profile(x_probe, L, I0, p))
        rows.append({"N": N, "dx": L / N, "V_num": V_num, "V_ana": V_ana,
                     "abs_err": abs(V_num - V_ana),
                     "rel_err": abs(V_num - V_ana) / abs(V_ana)})
    return rows


def convergence_infinite(N_list, L, I0, p):
    """Semi-infinite-cable limit: inject at x=0 (end) of a long cable (L>>lambda),
    sealed far end. Analytical V(x)=V0 exp(-x/lambda), V0=I0 sqrt(r_m r_i)
    (the tanh(L/lambda)->1 limit). Probe at x=lambda, 2 lambda, 3 lambda.
    """
    V0 = I0 * np.sqrt(p.r_m * p.r_i)
    lam = p.lam
    probes = (lam, 2.0 * lam, 3.0 * lam)
    rows = []
    for N in N_list:
        x, V = compartment_steady(N, L, I0, p, inject=0, sealed=True)
        errs = []
        for xp in probes:
            V_num = float(np.interp(xp, x, V))
            V_ana = V0 * np.exp(-xp / lam)
            errs.append(abs(V_num - V_ana) / abs(V_ana))
        rows.append({"N": N, "rel_err": float(np.max(errs))})
    return rows


# --------------------------------------------------------------------------
# Report.
# --------------------------------------------------------------------------
def main():
    p = CableParams()
    print("=" * 92)
    print("D12  PASSIVE CABLE FOUNDATIONS  (self-contained; no frozen file touched)")
    print("=" * 92)
    s = p.summary()
    print("Cable parameters (per-unit-length):")
    print(f"  a={s['a_cm']:.3e} cm  R_m={s['R_m']:.3e} Ohm cm^2  R_i={s['R_i']:.3e} Ohm cm  C_m={s['C_m']:.3e} F/cm^2")
    print(f"  r_m={s['r_m']:.4e} Ohm cm  r_i={s['r_i']:.4e} Ohm/cm  c_m={s['c_m']:.4e} F/cm")
    print(f"  lambda={s['lambda_cm']:.4e} cm ({s['lambda_um']:.1f} um)  tau={s['tau_s']:.4e} s ({s['tau_ms']:.2f} ms)")
    print(f"  tau = r_m c_m = {p.r_m:.4e} * {p.c_m:.4e} = {p.r_m*p.c_m:.4e} s  (check {p.tau:.4e})")
    print()

    I0 = 1.0e-10   # 0.1 nA
    print("-" * 92); print("1. SEMI-INFINITE CABLE (long cable, sealed far end) vs compartmental"); print("-" * 92)
    V0, lam = infinite_cable_point(I0, p)
    print(f"  analytical V0=I0 sqrt(r_m r_i)={V0:.4e} V (L>>lambda limit); lambda={lam*1e4:.1f} um")
    conv_inf = convergence_infinite([10, 20, 40, 80, 160], L=20 * lam, I0=I0, p=p)
    print(f"  {'N':>4} {'max rel_err @ x=lambda,2lambda,3lambda':>40}")
    for r in conv_inf:
        print(f"  {r['N']:>4} {r['rel_err']:>40.3e}")
    print()

    print("-" * 92); print("2. FINITE SEALED-END CABLE vs compartmental (convergence)"); print("-" * 92)
    L = 2.0 * lam
    conv = convergence_sealed([10, 20, 40, 80, 160], L=L, I0=I0, p=p)
    print(f"  L={L*1e4:.1f} um (2 lambda); inject at x=0, sealed at x=L; probe at L/2")
    print(f"  {'N':>4} {'dx/L':>8} {'V_num':>12} {'V_ana':>12} {'rel_err':>10}")
    for r in conv:
        print(f"  {r['N']:>4} {r['dx']/L:>8.4f} {r['V_num']:>12.4e} {r['V_ana']:>12.4e} {r['rel_err']:>10.3e}")
    print()

    print("-" * 92); print("3. SINGLE-COMPARTMENT STEP CHARGING (tau = r_m c_m)"); print("-" * 92)
    dx, x, g_ax, g_m, c = compartment_conductances(1, L, p)
    t = np.linspace(0.0, 5.0 * p.tau, 400)
    V_an = single_compartment_step(t, I0, g_m, c)
    # numerical (1 compartment, no axial)
    _, Vnum = compartment_transient(1, L, I0, p, t_eval=t)
    err = float(np.max(np.abs(Vnum[0] - V_an)))
    print(f"  1-compartment: C={c:.4e} F, g={g_m:.4e} S, tau=C/g={c/g_m:.4e} s (r_m c_m={p.tau:.4e})")
    print(f"  V_inf=I0/g={I0/g_m:.4e} V; max|num-analytic|={err:.3e} V")
    print()

    print("-" * 92); print("4. FREQUENCY-DEPENDENT ATTENUATION (low-pass)"); print("-" * 92)
    freqs = np.array([1.0, 10.0, 100.0, 1000.0])
    att = frequency_attenuation(L, p, freqs)
    print(f"  L={L*1e4:.1f} um; |V(L)/V(0)| vs frequency (complex lambda):")
    for f, a in zip(freqs, att):
        print(f"    f={f:>7.1f} Hz: attenuation={a:.4e}")
    print("  (monotonically decreasing => passive cable is a spatial low-pass filter)")
    print()
    print("=" * 92)
    print("END D12 cable foundations. Agreement is with analytical cable theory,")
    print("not biological validation. Self-contained; frozen U(1) files untouched.")


if __name__ == "__main__":
    main()