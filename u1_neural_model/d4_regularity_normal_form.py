"""D4: regularity, normal-form structure, and local equivalence (read-only).

Complex field z = r e^{i phi}:
    F(z) = (r_dot + i r phi_dot) e^{i phi},
    r_dot = A r [r^2 + b r + Q0],  b = 3s - p1 - p2,  Q0 = p1p2 - 2(p1+p2)s + 3s^2,
    phi_dot = omega + sum_n |c_n| (r/scale)^n cos(n phi + arg c_n).

Exact decomposition (all polynomial in z, z_bar except one):
    F = L z + A z^2 z_bar + A b |z| z
        + sum_n i|c_n|/(2 scale^n) (e^{i arg_n} z^{n+1} + e^{-i arg_n} z_bar^n z),
    L = A Q0 + i omega.
Only non-smooth term: A b |z| z.

Regularity (analytic): g=|z|z is homogeneous degree 2, g(0)=0, |g|/|z|=|z|->0 => Dg(0)=0;
first partials continuous => g in C^1; second partials direction-dependent => g not in C^2.
Hence F in C^1, F not in C^2.

Transformation (pushforward): z = T(w) = w + c|w|w, w_dot = [DT(w)]^{-1} F(T(w)).
The |w|w coefficient of w_dot is (L c + A b) d - c M(L d) with anisotropic
Dg(t d) = t M, M=[[1+dx^2, dx dy],[dx dy, 1+dy^2]] (NOT complex-linear; Euler factor
is direction-dependent). Solving the g-coefficient to zero gives the real cancelling
choice c = A b / Re(L) (well-defined since Re(L) != 0), not A b / L. The transformed
field is C^1 but still not C^2. Invariance of the non-C^2 obstruction is claimed only
under C^2 changes.

Imports frozen modules but never modifies them. No validation/perfection claim.
"""
from __future__ import annotations

import numpy as np

from u1_neuron import U1Parameters, s_of_current, phase_coefficients, radial_rhs, angular_velocity

P = U1Parameters()
P1, P2 = P.p1_mv, P.p2_mv
A = P.A
SCALE = P.phase_amplitude_scale_mv
I0 = 26.28
S0 = s_of_current(I0)
B0 = 3.0 * S0 - P1 - P2
Q0_0 = P1 * P2 - 2.0 * (P1 + P2) * S0 + 3.0 * S0 * S0
COEF = phase_coefficients(I0)
OMEGA0 = COEF.omega_per_ms
L = complex(A * Q0_0, OMEGA0)


# ---- complex field and its smooth / non-smooth parts --------------------
def F_complex(z):
    z = complex(z)
    r = abs(z)
    phi = np.angle(z) if r > 0 else 0.0
    rdot = radial_rhs(r, I0, P)
    phidot = angular_velocity(phi, r, I0, P)
    return (rdot + 1j * r * phidot) * np.exp(1j * phi)


def smooth_part(z):
    z = complex(z)
    val = L * z + A * z * z * np.conj(z)
    for n, c in ((1, COEF.c1), (2, COEF.c2)):
        val += 1j * abs(c) / (2.0 * SCALE ** n) * (
            np.exp(1j * np.angle(c)) * z ** (n + 1)
            + np.exp(-1j * np.angle(c)) * np.conj(z) ** n * z
        )
    return val


def nonsmooth_part(z):
    return A * B0 * abs(z) * z


def decomp_residual():
    zs = [0.3 * np.exp(1j * t) for t in np.linspace(0.1, 6.0, 40)]
    res = [abs(F_complex(z) - smooth_part(z) - nonsmooth_part(z)) for z in zs]
    return float(np.max(res))


# ---- regularity: first partials continuous, second not ------------------
def jacobian(F, z, h=1e-6):
    x, y = z.real, z.imag
    Fx = (F(complex(x + h, y)) - F(complex(x - h, y))) / (2 * h)
    Fy = (F(complex(x, y + h)) - F(complex(x, y - h))) / (2 * h)
    return np.array([[Fx.real, Fy.real], [Fx.imag, Fy.imag]])


def regularity_check():
    # Jacobian approaching 0 along several directions should tend to [[Lr,-Li],[Li,Lr]].
    Lmat = np.array([[L.real, -L.imag], [L.imag, L.real]])
    eps = 1e-3
    dirs = [1.0, 1j, np.exp(1j * 0.7), np.exp(1j * 2.1)]
    first = [np.max(np.abs(jacobian(F_complex, eps * d) - Lmat)) for d in dirs]
    # Second derivative along x vs y: finite difference of Jacobian.
    def d2(F, z, axis, h=1e-4):
        if axis == "x":
            return (jacobian(F, z + h) - jacobian(F, z - h)) / (2 * h)
        return (jacobian(F, z + 1j * h) - jacobian(F, z - 1j * h)) / (2 * h)
    z0 = 1e-3
    d2x = d2(F_complex, z0, "x")
    d2y = d2(F_complex, z0, "y")
    return {"first_order_max_dev": float(max(first)),
            "d2x": d2x.tolist(), "d2y": d2y.tolist(),
            "second_order_diff": float(np.max(np.abs(d2x - d2y)))}


# ---- polynomial T2 cannot cancel |z|z -----------------------------------
def poly_removal_residual():
    # Fit |z|z (real+imag) by homogeneous degree-2 polys {x^2, xy, y^2}.
    n = 400
    xs = np.linspace(-1, 1, n)
    ys = np.linspace(-1, 1, n)
    X, Y = np.meshgrid(xs, ys)
    R = np.sqrt(X ** 2 + Y ** 2)
    Gx = X * R
    Gy = Y * R
    M = np.column_stack([X.ravel() ** 2, (X * Y).ravel(), Y.ravel() ** 2])
    cx, *_ = np.linalg.lstsq(M, Gx.ravel(), rcond=None)
    cy, *_ = np.linalg.lstsq(M, Gy.ravel(), rcond=None)
    rx = Gx.ravel() - M @ cx
    ry = Gy.ravel() - M @ cy
    rel = np.sqrt(np.mean(rx ** 2 + ry ** 2)) / np.sqrt(np.mean(Gx ** 2 + Gy ** 2))
    return float(rel)


# ---- C^1 transformation via pushforward ---------------------------------
def T_map(w, c):
    w = complex(w)
    return w + c * abs(w) * w


def DT_numeric(w, c, h=1e-6):
    wr = w.real
    wi = w.imag
    Tx = (T_map(complex(wr + h, wi), c) - T_map(complex(wr - h, wi), c)) / (2 * h)
    Ty = (T_map(complex(wr, wi + h), c) - T_map(complex(wr, wi - h), c)) / (2 * h)
    return np.array([[Tx.real, Ty.real], [Tx.imag, Ty.imag]])


def w_dot(w, c):
    w = complex(w)
    T = T_map(w, c)
    Fval = F_complex(T)
    Fvec = np.array([Fval.real, Fval.imag])
    return np.linalg.solve(DT_numeric(w, c), Fvec)


def alpha_coeff(c, direction=1.0 + 0.0j, t=1e-3):
    # w = t*direction; w_dot = L w + alpha |w|w + O(|w|^3) = L t dir + alpha t^2 |dir|dir.
    w = t * direction
    wd = w_dot(w, c)
    Lw = L * w
    base = np.array([Lw.real, Lw.imag])
    alpha_vec = (wd - base) / (t * t)
    dd = direction
    target = np.array([(abs(dd) * dd).real, (abs(dd) * dd).imag])
    return float(np.dot(alpha_vec, target) / np.dot(target, target))


def c1_removal():
    # Leading-order pushforward: w_dot = Lw + (Lc+Ab) g - M_c Dg Lw + O(|w|^3),
    # with g=|w|w, Dg=diag(2t,t) (anisotropic, NOT complex-linear). Solving the
    # g-coefficient to zero gives c = A b / Re(L) (real), not A b / L.
    c_correct = A * B0 / L.real
    results = {}
    for name, c in (("c=0", 0j), ("c=-Ab/L", -A * B0 / L),
                    ("c=+Ab/L", A * B0 / L), ("c=Ab/ReL", c_correct)):
        results[name] = alpha_coeff(c)
    return c_correct, results


# ---- report -------------------------------------------------------------
def main():
    print("=" * 82)
    print("D4  REGULARITY, NORMAL-FORM STRUCTURE, LOCAL EQUIVALENCE  (read-only)")
    print("=" * 82)
    print(f"I0={I0}, s0={S0:.6f}, b0={B0:.6f}, Q0(s0)={Q0_0:.6f}")
    print(f"A={A:.6e}, omega0={OMEGA0:.6f}, L=A*Q0+i*omega={L:.6f}")
    print(f"Non-smooth coefficient A*b0 = {A * B0:.6e}")
    print()

    print("-" * 82)
    print("1. DECOMPOSITION  F = smooth_part + A*b*|z|z")
    print("-" * 82)
    print(f"max |F - smooth - A b |z|z| over sample = {decomp_residual():.3e}")
    print()

    reg = regularity_check()
    print("-" * 82)
    print("2. REGULARITY (analytic: g=|z|z in C^1, not C^2)")
    print("-" * 82)
    print(f"Jacobian -> L max deviation (first order continuous): {reg['first_order_max_dev']:.3e}")
    print(f"Second-derivative x vs y max difference (not C^2): {reg['second_order_diff']:.3e}")
    print("d2 along x =", reg["d2x"])
    print("d2 along y =", reg["d2y"])
    print()

    print("-" * 82)
    print("3. POLYNOMIAL T2 CANNOT CANCEL |z|z")
    print("-" * 82)
    print(f"relative LS residual of |z|z on homogeneous quadratics = {poly_removal_residual():.4f}")
    print()

    c_correct, alphas = c1_removal()
    print("-" * 82)
    print("4. C^1 PUSHFORWARD  w_dot = [DT]^{-1} F(T(w)),  T=w+c|w|w")
    print("-" * 82)
    print(f"Derived cancelling coefficient c = A b / Re(L) = {c_correct:.6f}")
    for name, a in alphas.items():
        print(f"  {name:>10}: residual |w|w coefficient alpha = {a:+.6e}")
    print("alpha ~ 0 only for c=Ab/ReL; the transformed field is C^1 but still not C^2.")
    print()

    print("-" * 82)
    print("5. INVARIANTS (restricted to C^2 coordinate equivalences)")
    print("-" * 82)
    print("1-jet L and eigenvalues A*Q0 +/- i*omega are C^2-invariants.")
    print("The non-C^2 obstruction (loss of C^2) is invariant under C^2 changes only.")
    print("A*b is coordinate-dependent and NOT invariant (a C^1 map removes the term).")
    print("HH is C^∞ with a smooth Hopf normal form (no quadratic); U(1) is not C^2,")
    print("so they are not equivalent in the C^2/smooth category; compare only in C^1.")
    print()
    print("No model change; no validation/perfection claim.")


if __name__ == "__main__":
    main()