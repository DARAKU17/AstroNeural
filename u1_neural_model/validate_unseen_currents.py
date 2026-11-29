import numpy as np

from hh_reference import simulate_hh
from hh_phase_fit import (
    load_phase_fit_table,
    interpolate_phase_fit,
)

# --------------------------------------------------
# 1. Load calibration data through the shared loader
# --------------------------------------------------

fits = load_phase_fit_table("hh_phase_fit_table.json")


# --------------------------------------------------
# 2. U(1) phase velocity via the shared interpolant
# --------------------------------------------------

def phase_velocity(phi, current):
    fit = interpolate_phase_fit(fits, current)
    return fit.angular_velocity(phi)


# --------------------------------------------------
# 3. Generate a U(1) voltage trajectory
# --------------------------------------------------

def simulate_u1(current, duration_ms, dt_ms=0.02):
    fit = interpolate_phase_fit(fits, current)

    omega_min = float(np.min(fit.angular_velocity(
        np.linspace(0.0, 2.0 * np.pi, 10000)
    )))

    if omega_min <= 0:
        raise ValueError(
            f"Non-positive phase velocity at I={current}"
        )

    from scipy.integrate import solve_ivp

    def rhs(t, y):
        return [float(fit.angular_velocity(y[0]))]

    n_steps = int(np.floor(duration_ms / dt_ms))
    t_eval = np.arange(n_steps + 1, dtype=float) * dt_ms

    sol = solve_ivp(
        rhs,
        (0, duration_ms),
        [0.0],
        t_eval=t_eval,
        method="DOP853",
        rtol=1e-9,
        atol=1e-11
    )

    phi = sol.y[0]

    radius = float(fit.phase_reference_radius_mv)
    midpoint = float(fit.hh_voltage_midpoint_mv)

    voltage = midpoint + radius * np.cos(phi)

    return {
        "time_ms": sol.t,
        "voltage_mv": voltage,
        "phase": phi,
        "minimum_phase_velocity": omega_min,
        "radius_mv": radius,
        "midpoint_mv": midpoint
    }


# --------------------------------------------------
# 4. Validate unseen currents
# --------------------------------------------------

test_currents = [17.5, 23.0, 28.0, 32.5, 37.5, 43.0]

print("\nUNSEEN CURRENT VALIDATION")
print("=" * 95)

for current in test_currents:

    hh = simulate_hh(
        current,
        duration_ms=300.0,
        transient_ms=100.0
    )

    u1 = simulate_u1(
        current,
        duration_ms=300.0
    )

    hh_rate = hh["rate_hz"]

    # Period from the complete U(1) phase cycle.
    period = np.mean(
        2*np.pi / phase_velocity(
            np.linspace(0, 2*np.pi, 100000),
            current
        )
    )

    u1_rate = 1000.0 / period

    error = u1_rate - hh_rate

    hh_v = hh["voltage_mv"]
    mask = hh["time_ms"] >= 100.0

    hh_amplitude = (
        np.max(hh_v[mask]) - np.min(hh_v[mask])
    ) / 2

    u1_amplitude = u1["radius_mv"]

    print(
        f"I={current:5.1f} | "
        f"HH={hh_rate:8.3f} Hz | "
        f"U1={u1_rate:8.3f} Hz | "
        f"Error={error:+7.3f} Hz | "
        f"HH amp={hh_amplitude:7.3f} | "
        f"U1 amp={u1_amplitude:7.3f} | "
        f"min Ω={u1['minimum_phase_velocity']:.5f}"
    )