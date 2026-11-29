
import json
import numpy as np
from scipy.interpolate import PchipInterpolator

with open("hh_phase_fit_table.json") as f:
    data = json.load(f)

fits = data["fits"]

# Hold out 20 and 35. Fit the coefficient curves using the other currents.
held_out = [1, 4]
training = [i for i in range(len(fits)) if i not in held_out]

currents = np.array([x["current_uA_cm2"] for x in fits])

def values(key):
    return np.array([x[key] for x in fits], dtype=float)

# Interpolate the mean phase speed.
omega_fit = PchipInterpolator(
    currents[training],
    values("omega_per_ms")[training]
)

# Interpolate each of the seven cosine and sine coefficients.
cos_all = np.array([x["cosine_coefficients"] for x in fits])
sin_all = np.array([x["sine_coefficients"] for x in fits])

cos_fit = [
    PchipInterpolator(currents[training], cos_all[training, n])
    for n in range(7)
]

sin_fit = [
    PchipInterpolator(currents[training], sin_all[training, n])
    for n in range(7)
]

def predict_rate(current):
    omega = float(omega_fit(current))
    a = np.array([f(current) for f in cos_fit])
    b = np.array([f(current) for f in sin_fit])

    phi = np.linspace(0, 2*np.pi, 100_000, endpoint=False)

    phase_speed = np.full_like(phi, omega)

    for n in range(1, 8):
        phase_speed += (
            a[n-1] * np.cos(n * phi)
            + b[n-1] * np.sin(n * phi)
        )

    if np.min(phase_speed) <= 0:
        return None, np.min(phase_speed)

    period_ms = np.mean(2*np.pi / phase_speed)
    rate_hz = 1000 / period_ms

    return rate_hz, np.min(phase_speed)

print("\nHELD-OUT CURRENT PREDICTIONS")
print("-" * 65)

errors = []

for i in held_out:
    current = currents[i]
    actual = fits[i]["hh_rate_hz"]

    predicted, min_speed = predict_rate(current)

    if predicted is None:
        print(f"I={current:.2f}: INVALID, phase speed became non-positive")
        continue

    error = predicted - actual
    errors.append(error)

    print(
        f"I={current:6.2f} | "
        f"HH={actual:9.3f} Hz | "
        f"Predicted={predicted:9.3f} Hz | "
        f"Error={error:+8.3f} Hz | "
        f"Min Omega={min_speed:.5f}"
    )

if errors:
    print("-" * 65)
    print(f"Mean absolute error: {np.mean(np.abs(errors)):.4f} Hz")
