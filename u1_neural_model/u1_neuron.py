"""A transparent implementation of the published U(1) single-neuron model.

Reference:
    Lin, C.-Y. et al. (2022), "U(1) dynamics in neuronal activities",
    Scientific Reports 12, 17629. https://doi.org/10.1038/s41598-022-22526-0

Important reproducibility notes:
- The paper reports the radial polynomial and a fitted s(I), but not the
  numerical value of the radial prefactor A in the article.
- The paper reports phase-fit coefficients only through Fourier order 2 in
  the article; it states that order 7 was used for the close HH match but
  does not list those higher-order coefficients there.
- The dimensional normalization of r inside the fitted phase expansion is
  not explicitly resolved in the article. This implementation therefore
  exposes phase_amplitude_scale_mv and defaults to p1, so that the stable
  limit cycle has normalized phase amplitude rho = r/p1 approximately 1.
  This is an explicit implementation convention, not a claim that the paper
  states this rescaling.
- A is calibrated transparently from a user-selected radial relaxation time
  at the s=0 reference point. This is not a parameter reported by the paper.

The first version is for constant injected current I. Time-varying input and
network coupling should be added only after the single-neuron reproduction
checks are complete.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Iterable

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp, quad

FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class U1Parameters:
    """Parameters for the U(1) model.

    Units follow the paper's fitted HH comparison where available:
      I: microampere / cm^2
      r, p1, p2, s: mV
      t: ms (the time unit used in the HH comparison figures)

    `A_per_mV2_ms` is deliberately optional because the paper does not give
    its fitted numerical value in the article text.
    """

    p1_mv: float = 53.0632
    p2_mv: float = 26.5316
    A_per_mV2_ms: float | None = None
    phase_amplitude_scale_mv: float = 53.0632
    voltage_offset_mv: float = 0.0

    # Calibration choice, used only when A_per_mV2_ms is None.
    radial_relaxation_time_ms: float = 1.0

    # Domain where the displayed phase-fit current coefficients are used.
    phase_fit_current_min: float = 6.3
    phase_fit_current_max: float = 46.3

    def __post_init__(self) -> None:
        if self.p1_mv <= self.p2_mv or self.p2_mv <= 0:
            raise ValueError("Require p1 > p2 > 0.")
        if self.phase_amplitude_scale_mv <= 0:
            raise ValueError("phase_amplitude_scale_mv must be positive.")
        if self.radial_relaxation_time_ms <= 0:
            raise ValueError("radial_relaxation_time_ms must be positive.")
        if self.A_per_mV2_ms is not None and self.A_per_mV2_ms >= 0:
            raise ValueError("A must be negative for the published radial flow.")

    @property
    def A(self) -> float:
        """Return A, calibrated if no explicit value was supplied.

        At s=0, the stable fixed point is r=p1. Linearizing F around p1 gives
            F'(p1) = A * p1 * (p1-p2).
        Choosing the local relaxation time tau_r gives
            A = -1 / (tau_r * p1 * (p1-p2)).
        """
        if self.A_per_mV2_ms is not None:
            return self.A_per_mV2_ms
        return -1.0 / (
            self.radial_relaxation_time_ms
            * self.p1_mv
            * (self.p1_mv - self.p2_mv)
        )


@dataclass(frozen=True)
class PhaseCoefficients:
    omega_per_ms: float
    c1: complex
    c2: complex


def s_of_current(current_uA_cm2: float) -> float:
    """Published empirical s(I) fit; valid only for I > 0."""
    if not np.isfinite(current_uA_cm2) or current_uA_cm2 <= 0:
        raise ValueError("The published s(I) fit requires a finite current I > 0.")
    I = float(current_uA_cm2)
    return -15.4037 + 0.146443 * I + 6.70533 * np.log(I)


def phase_coefficients(current_uA_cm2: float) -> PhaseCoefficients:
    """Published second-order phase coefficients, Eq. (20)."""
    I = float(current_uA_cm2)
    omega = 2.17304 - 0.0104761 * I
    c1_amp = 0.9317 - 0.0076163 * I
    c1_phase = -0.6054 + 0.009436 * I
    c2_amp = 0.7386 - 0.0063661 * I
    c2_phase = -1.5849 + 0.007058 * I
    c1 = c1_amp * np.exp(1j * c1_phase)
    c2 = c2_amp * np.exp(1j * c2_phase)
    return PhaseCoefficients(omega, complex(c1), complex(c2))


def radial_rhs(r_mv: float | FloatArray, current_uA_cm2: float,
               params: U1Parameters = U1Parameters()) -> float | FloatArray:
    """Published radial dynamics F(r; I), Eq. (13)."""
    s = s_of_current(current_uA_cm2)
    r = np.asarray(r_mv, dtype=float)
    p1, p2 = params.p1_mv, params.p2_mv
    bracket = (
        p1 * p2
        - 2.0 * (p1 + p2) * s
        + 3.0 * s * s
        + (3.0 * s - p1 - p2) * r
        + r * r
    )
    value = params.A * bracket * r
    return float(value) if value.ndim == 0 else value


def radial_fixed_points(current_uA_cm2: float,
                        params: U1Parameters = U1Parameters()) -> dict[str, float | None]:
    """Return rest, stable-cycle and unstable-cycle radial fixed points.

    Only non-negative roots are physically retained. A missing root is None.
    """
    s = s_of_current(current_uA_cm2)
    p1, p2 = params.p1_mv, params.p2_mv
    disc = p1*p1 - 2*p1*p2 + p2*p2 + 2*p1*s + 2*p2*s - 3*s*s
    if disc < 0:
        return {"rest": 0.0, "stable_cycle": None, "unstable_cycle": None}
    root = float(np.sqrt(max(0.0, disc)))
    stable = 0.5 * (p1 + p2 - 3*s + root)
    unstable = 0.5 * (p1 + p2 - 3*s - root)
    return {
        "rest": 0.0,
        "stable_cycle": stable if stable >= 0 else None,
        "unstable_cycle": unstable if unstable >= 0 else None,
    }


def angular_velocity(phi_rad: float | FloatArray, r_mv: float,
                     current_uA_cm2: float,
                     params: U1Parameters = U1Parameters(),
                     *, max_order: int = 2,
                     normalize_phase_amplitude: bool = True) -> float | FloatArray:
    """Second-order fitted phase velocity Omega(phi).

    The paper writes Omega = omega + sum |c_n| r^n cos(n*phi + arg(c_n)).
    To avoid silently mixing the reported mV radial scale with the numerical
    coefficients, the default implementation uses rho = r / scale, where
    scale = phase_amplitude_scale_mv. Set normalize_phase_amplitude=False to
    evaluate the literal unnormalized expression for diagnostic comparison.
    """
    if max_order not in (1, 2):
        raise ValueError("This article-reported implementation supports orders 1 or 2.")
    coeff = phase_coefficients(current_uA_cm2)
    phi = np.asarray(phi_rad, dtype=float)
    rho = r_mv / params.phase_amplitude_scale_mv if normalize_phase_amplitude else r_mv
    omega = np.full_like(phi, coeff.omega_per_ms, dtype=float)
    if max_order >= 1:
        omega += abs(coeff.c1) * rho * np.cos(phi + np.angle(coeff.c1))
    if max_order >= 2:
        omega += abs(coeff.c2) * rho**2 * np.cos(2.0*phi + np.angle(coeff.c2))
    return float(omega) if omega.ndim == 0 else omega


def firing_period_ms(current_uA_cm2: float, r_mv: float | None = None,
                     params: U1Parameters = U1Parameters(), *,
                     max_order: int = 2) -> float:
    """Compute T = integral_0^(2pi) dphi/Omega(phi).

    Raises ValueError if Omega reaches zero or becomes negative, because the
    phase then has a fixed point/bottleneck rather than a continuously winding
    limit cycle at that parameter setting.
    """
    if r_mv is None:
        roots = radial_fixed_points(current_uA_cm2, params)
        r_mv = roots["stable_cycle"]
        if r_mv is None:
            raise ValueError("No non-negative stable radial cycle at this current.")
    grid = np.linspace(0.0, 2*np.pi, 4097)
    speeds = angular_velocity(grid, float(r_mv), current_uA_cm2, params,
                              max_order=max_order)
    if np.min(speeds) <= 0:
        raise ValueError("Angular velocity is non-positive: no full phase winding.")
    period, _ = quad(
        lambda phi: 1.0 / angular_velocity(phi, float(r_mv), current_uA_cm2,
                                           params, max_order=max_order),
        0.0, 2.0*np.pi, limit=300,
    )
    return float(period)


def simulate(current_uA_cm2: float, duration_ms: float = 100.0,
             dt_ms: float = 0.01, initial_r_mv: float | None = None,
             initial_phi_rad: float = 0.0,
             params: U1Parameters = U1Parameters(), *,
             max_order: int = 2) -> dict[str, FloatArray]:
    """Integrate the autonomous U(1) neuron at constant injected current."""
    if duration_ms <= 0 or dt_ms <= 0:
        raise ValueError("duration_ms and dt_ms must be positive.")
    roots = radial_fixed_points(current_uA_cm2, params)
    if initial_r_mv is None:
        initial_r_mv = roots["stable_cycle"] or 0.0
    if initial_r_mv < 0:
        raise ValueError("The radial amplitude cannot start below zero.")

    def rhs(_t: float, state: FloatArray) -> tuple[float, float]:
        r, phi = state
        # The polar radius is physically non-negative. The solver should not
        # cross r=0 in normal operation; clipping avoids evaluating negative r.
        r_eval = max(0.0, float(r))
        dr = radial_rhs(r_eval, current_uA_cm2, params)
        dphi = angular_velocity(phi, r_eval, current_uA_cm2, params,
                                max_order=max_order)
        return float(dr), float(dphi)

    n_steps = int(np.floor(duration_ms / dt_ms))
    t_eval = np.arange(n_steps + 1, dtype=float) * dt_ms
    result = solve_ivp(
        rhs, (0.0, duration_ms), (float(initial_r_mv), float(initial_phi_rad)),
        t_eval=t_eval, method="DOP853", rtol=1e-8, atol=1e-10,
    )
    if not result.success:
        raise RuntimeError(f"Integration failed: {result.message}")

    r = np.maximum(result.y[0], 0.0)
    phi = result.y[1]
    voltage_centered = r * np.cos(phi)
    voltage = params.voltage_offset_mv + voltage_centered
    return {
        "time_ms": result.t,
        "r_mv": r,
        "phi_rad": phi,
        "voltage_centered_mv": voltage_centered,
        "voltage_mv": voltage,
    }


def audit_summary(current_uA_cm2: float,
                  params: U1Parameters = U1Parameters()) -> dict[str, float | None]:
    """Convenience diagnostics for one current setting."""
    roots = radial_fixed_points(current_uA_cm2, params)
    out: dict[str, float | None] = {
        "current_uA_cm2": float(current_uA_cm2),
        "s_mv": s_of_current(current_uA_cm2),
        "A_per_mV2_ms": params.A,
        "rest_radius_mv": 0.0,
        "stable_radius_mv": roots["stable_cycle"],
        "unstable_radius_mv": roots["unstable_cycle"],
        "phase_amplitude_scale_mv": params.phase_amplitude_scale_mv,
    }
    try:
        period = firing_period_ms(current_uA_cm2, params=params)
        out["period_ms"] = period
        out["rate_hz"] = 1000.0 / period
    except ValueError:
        out["period_ms"] = None
        out["rate_hz"] = None
    speeds = angular_velocity(np.linspace(0, 2*np.pi, 2001),
                              roots["stable_cycle"] or 0.0,
                              current_uA_cm2, params)
    out["omega_min_per_ms"] = float(np.min(speeds))
    out["omega_max_per_ms"] = float(np.max(speeds))
    return out


if __name__ == "__main__":
    for test_current in (7.67, 9.78, 26.28, 46.3):
        print(audit_summary(test_current))
