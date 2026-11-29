"""Extract U(1) phase-speed Fourier coefficients from a Hodgkin-Huxley limit cycle.

This is an independent numerical calibration path. It is not the missing
coefficient table from Lin et al. (2022); it reconstructs the phase dynamics
from the explicitly specified classical HH reference implementation in
`hh_reference.py`.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Sequence
import json
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.interpolate import PchipInterpolator
from scipy.signal import find_peaks
from scipy.integrate import quad

from hh_reference import simulate_hh

FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class PhaseSpeedFit:
    current_uA_cm2: float
    omega_per_ms: float
    cosine_coefficients: tuple[float, ...]
    sine_coefficients: tuple[float, ...]
    hh_radius_mv: float
    phase_reference_radius_mv: float | None
    hh_voltage_midpoint_mv: float
    hh_period_ms: float
    hh_rate_hz: float
    fit_rmse_per_ms: float
    phase_speed_min_per_ms: float
    phase_speed_max_per_ms: float

    @property
    def order(self) -> int:
        return len(self.cosine_coefficients)

    def angular_velocity(self, phi_rad: float | FloatArray,
                         r_mv: float | None = None) -> float | FloatArray:
        """Evaluate the phase speed, retaining the radial-amplitude coupling.

        Fourier coefficients are measured on the HH limit cycle with radius
        `hh_radius_mv`. Away from that cycle, harmonic n is scaled by
        (r / hh_radius_mv)**n, mirroring the amplitude dependence in Eq. (11).
        """
        phi = np.asarray(phi_rad, dtype=float)
        reference_radius = (self.phase_reference_radius_mv
                            if self.phase_reference_radius_mv is not None
                            else self.hh_radius_mv)
        r = reference_radius if r_mv is None else max(0.0, float(r_mv))
        rho = r / reference_radius
        result = np.full_like(phi, self.omega_per_ms, dtype=float)
        for n, (a_n, b_n) in enumerate(
            zip(self.cosine_coefficients, self.sine_coefficients), start=1
        ):
            result += rho**n * (a_n * np.cos(n * phi) + b_n * np.sin(n * phi))
        return float(result) if result.ndim == 0 else result

    def period_from_fit_ms(self) -> float:
        grid = np.linspace(0.0, 2.0*np.pi, 4097)
        reference_radius = (self.phase_reference_radius_mv
                            if self.phase_reference_radius_mv is not None
                            else self.hh_radius_mv)
        speed = self.angular_velocity(grid, reference_radius)
        if np.min(speed) <= 0:
            raise ValueError("Fitted phase velocity is non-positive; it does not wind continuously.")
        period, _ = quad(lambda ph: 1.0 / self.angular_velocity(ph, reference_radius),
                         0.0, 2.0*np.pi, limit=500)
        return float(period)

    def rate_from_fit_hz(self) -> float:
        return 1000.0 / self.period_from_fit_ms()


def fit_hh_phase_speed(current_uA_cm2: float, *, order: int = 7,
                       duration_ms: float = 650.0, transient_ms: float = 350.0,
                       dt_ms: float = 0.002, cycles_to_average: int = 3,
                       phase_grid_size: int = 1200) -> PhaseSpeedFit:
    """Numerically infer Ω(φ) from stable HH cycles and fit a Fourier series.

    Phase convention follows the U(1) paper's landmarks: φ=0 at Vmax,
    φ=π at Vmin, and φ advances continuously through 2π per spike cycle.
    The voltage waveform is written V(t) = Vmid + r*cos(φ(t)), where r is
    half the peak-to-trough voltage range and Vmid is the cycle midpoint.
    """
    if order < 1 or cycles_to_average < 1:
        raise ValueError("order and cycles_to_average must be positive integers.")
    trace = simulate_hh(
        current_uA_cm2,
        duration_ms=duration_ms,
        dt_ms=dt_ms,
        transient_ms=transient_ms,
    )
    t = np.asarray(trace["time_ms"], dtype=float)
    v = np.asarray(trace["voltage_mv"], dtype=float)
    peak_distance = max(1, int(5.0 / dt_ms))
    peaks, _ = find_peaks(v, height=0.0, prominence=10.0, distance=peak_distance)
    peaks = peaks[t[peaks] >= transient_ms + 40.0]
    if len(peaks) < cycles_to_average + 1:
        raise ValueError(
            f"Not enough stable spikes at I={current_uA_cm2:g}; "
            "increase duration or use a stronger firing current."
        )

    phase_grid = np.linspace(0.05, 2.0*np.pi - 0.05, phase_grid_size)
    omega_curves: list[FloatArray] = []
    cycle_periods: list[float] = []
    cycle_radii: list[float] = []
    cycle_midpoints: list[float] = []

    selected = list(zip(peaks[-(cycles_to_average+1):-1],
                        peaks[-cycles_to_average:]))
    for peak_a, peak_b in selected:
        min_idx = int(peak_a + np.argmin(v[peak_a:peak_b+1]))
        vmax = 0.5 * (v[peak_a] + v[peak_b])
        vmin = float(v[min_idx])
        radius = 0.5 * (vmax - vmin)
        midpoint = 0.5 * (vmax + vmin)
        if radius <= 0:
            raise RuntimeError("HH cycle has a non-positive peak-to-trough amplitude.")

        tt = t[peak_a:peak_b+1]
        vv = v[peak_a:peak_b+1]
        normalized_v = np.clip((vv - midpoint) / radius, -1.0, 1.0)
        base_phase = np.arccos(normalized_v)
        branch = np.arange(len(tt)) <= (min_idx - peak_a)
        phase = np.where(branch, base_phase, 2.0*np.pi - base_phase)

        # Remove repeated phase values caused by finite sampling before making
        # the monotone phase->time interpolant.
        keep = np.concatenate(([True], np.diff(phase) > 1e-10))
        phase = phase[keep]
        tt = tt[keep]
        if np.any(np.diff(phase) <= 0):
            raise RuntimeError("Could not construct a monotonic HH phase coordinate.")
        phase_to_time = PchipInterpolator(phase, tt)
        dt_dphi = phase_to_time.derivative()(phase_grid)
        if np.any(dt_dphi <= 0):
            raise RuntimeError("HH phase coordinate is not strictly increasing in time.")
        omega_curves.append(1.0 / dt_dphi)
        cycle_periods.append(float(t[peak_b] - t[peak_a]))
        cycle_radii.append(float(radius))
        cycle_midpoints.append(float(midpoint))

    omega_samples = np.mean(np.vstack(omega_curves), axis=0)
    design = [np.ones_like(phase_grid)]
    for n in range(1, order + 1):
        design.extend((np.cos(n*phase_grid), np.sin(n*phase_grid)))
    matrix = np.column_stack(design)
    coeff, *_ = np.linalg.lstsq(matrix, omega_samples, rcond=None)
    reconstructed = matrix @ coeff
    rmse = float(np.sqrt(np.mean((reconstructed - omega_samples)**2)))

    return PhaseSpeedFit(
        current_uA_cm2=float(current_uA_cm2),
        omega_per_ms=float(coeff[0]),
        cosine_coefficients=tuple(float(coeff[1 + 2*(n-1)]) for n in range(1, order+1)),
        sine_coefficients=tuple(float(coeff[2 + 2*(n-1)]) for n in range(1, order+1)),
        hh_radius_mv=float(np.mean(cycle_radii)),
        phase_reference_radius_mv=None,
        hh_voltage_midpoint_mv=float(np.mean(cycle_midpoints)),
        hh_period_ms=float(np.mean(cycle_periods)),
        hh_rate_hz=float(1000.0 / np.mean(cycle_periods)),
        fit_rmse_per_ms=rmse,
        phase_speed_min_per_ms=float(np.min(omega_samples)),
        phase_speed_max_per_ms=float(np.max(omega_samples)),
    )


def interpolate_phase_fit(fits: Sequence[PhaseSpeedFit], current_uA_cm2: float) -> PhaseSpeedFit:
    """Interpolate a set of HH-calibrated phase fits over current.

    Uses a monotone piecewise-cubic (PCHIP) interpolant for every scalar and
    Fourier coefficient. This is the single interpolation scheme used across
    the validation scripts, so unseen-current predictions do not depend on
    which script is run.
    """
    if not fits:
        raise ValueError("At least one phase fit is required.")
    ordered = sorted(fits, key=lambda item: item.current_uA_cm2)
    currents = np.array([item.current_uA_cm2 for item in ordered], dtype=float)
    target = float(current_uA_cm2)
    if target < currents[0] or target > currents[-1]:
        raise ValueError(
            f"Current {target:g} is outside the calibrated range "
            f"[{currents[0]:g}, {currents[-1]:g}] µA/cm²."
        )
    if len(ordered) == 1:
        return replace(ordered[0], current_uA_cm2=target)

    def interp(values: list[float]) -> float:
        return float(PchipInterpolator(currents, np.asarray(values, dtype=float))(target))

    order = min(item.order for item in ordered)
    cosine = tuple(interp([item.cosine_coefficients[n] for item in ordered])
                   for n in range(order))
    sine = tuple(interp([item.sine_coefficients[n] for item in ordered])
                 for n in range(order))
    return PhaseSpeedFit(
        current_uA_cm2=target,
        omega_per_ms=interp([item.omega_per_ms for item in ordered]),
        cosine_coefficients=cosine,
        sine_coefficients=sine,
        hh_radius_mv=interp([item.hh_radius_mv for item in ordered]),
        phase_reference_radius_mv=interp([
            item.phase_reference_radius_mv if item.phase_reference_radius_mv is not None
            else item.hh_radius_mv for item in ordered
        ]),
        hh_voltage_midpoint_mv=interp([item.hh_voltage_midpoint_mv for item in ordered]),
        hh_period_ms=interp([item.hh_period_ms for item in ordered]),
        hh_rate_hz=interp([item.hh_rate_hz for item in ordered]),
        fit_rmse_per_ms=interp([item.fit_rmse_per_ms for item in ordered]),
        phase_speed_min_per_ms=interp([item.phase_speed_min_per_ms for item in ordered]),
        phase_speed_max_per_ms=interp([item.phase_speed_max_per_ms for item in ordered]),
    )



def load_phase_fit_table(path: str | Path) -> list[PhaseSpeedFit]:
    """Load the independently generated HH phase-fit table from JSON."""
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    fits = []
    for row in payload["fits"]:
        fits.append(PhaseSpeedFit(
            current_uA_cm2=float(row["current_uA_cm2"]),
            omega_per_ms=float(row["omega_per_ms"]),
            cosine_coefficients=tuple(float(x) for x in row["cosine_coefficients"]),
            sine_coefficients=tuple(float(x) for x in row["sine_coefficients"]),
            hh_radius_mv=float(row["hh_radius_mv"]),
            phase_reference_radius_mv=(
                float(row["phase_reference_radius_mv"])
                if row.get("phase_reference_radius_mv") is not None else None
            ),
            hh_voltage_midpoint_mv=float(row["hh_voltage_midpoint_mv"]),
            hh_period_ms=float(row["hh_period_ms"]),
            hh_rate_hz=float(row["hh_rate_hz"]),
            fit_rmse_per_ms=float(row["fit_rmse_per_ms"]),
            phase_speed_min_per_ms=float(row["phase_speed_min_per_ms"]),
            phase_speed_max_per_ms=float(row["phase_speed_max_per_ms"]),
        ))
    return fits

def simulate_u1_with_phase_fit(current_uA_cm2: float, phase_fit: PhaseSpeedFit,
                               duration_ms: float = 100.0, dt_ms: float = 0.01,
                               params=None, initial_r_mv: float | None = None,
                               initial_phi_rad: float = 0.0) -> dict[str, FloatArray]:
    """Integrate U(1) radial dynamics with an HH-calibrated Fourier phase fit."""
    from u1_neuron import U1Parameters, radial_fixed_points, radial_rhs
    from scipy.integrate import solve_ivp

    if params is None:
        params = U1Parameters()
    if abs(phase_fit.current_uA_cm2 - current_uA_cm2) > 1e-9:
        raise ValueError("phase_fit current must match the simulation current.")
    roots = radial_fixed_points(current_uA_cm2, params)
    if initial_r_mv is None:
        initial_r_mv = roots["stable_cycle"] or 0.0

    def rhs(_t: float, y: FloatArray) -> tuple[float, float]:
        r, phi = float(y[0]), float(y[1])
        return (
            float(radial_rhs(max(0.0, r), current_uA_cm2, params)),
            float(phase_fit.angular_velocity(phi, r)),
        )

    n_steps = int(np.floor(duration_ms / dt_ms))
    t_eval = np.arange(n_steps + 1, dtype=float) * dt_ms
    sol = solve_ivp(rhs, (0.0, duration_ms), (initial_r_mv, initial_phi_rad),
                    t_eval=t_eval, method="DOP853", rtol=1e-8, atol=1e-10)
    if not sol.success:
        raise RuntimeError(sol.message)
    r = np.maximum(sol.y[0], 0.0)
    phi = sol.y[1]
    voltage = phase_fit.hh_voltage_midpoint_mv + r*np.cos(phi)
    return {
        "time_ms": sol.t,
        "r_mv": r,
        "phi_rad": phi,
        "voltage_mv": voltage,
        "voltage_centered_mv": r*np.cos(phi),
    }


if __name__ == "__main__":
    fit = fit_hh_phase_speed(26.28, order=7)
    print(f"I={fit.current_uA_cm2:g} µA/cm²")
    print(f"HH period/rate: {fit.hh_period_ms:.4f} ms / {fit.hh_rate_hz:.2f} Hz")
    print(f"HH radius/midpoint: {fit.hh_radius_mv:.4f} / {fit.hh_voltage_midpoint_mv:.4f} mV")
    print(f"7th-order Fourier rate: {fit.rate_from_fit_hz():.2f} Hz")
    print(f"Fourier fit RMSE: {fit.fit_rmse_per_ms:.5f} rad/ms")
