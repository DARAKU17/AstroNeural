"""Overlay a 7th-order HH-calibrated U(1) waveform with the HH reference."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks

from hh_reference import simulate_hh
from hh_phase_fit import (
    load_phase_fit_table,
    interpolate_phase_fit,
    simulate_u1_with_phase_fit,
)
from u1_neuron import U1Parameters, radial_fixed_points

I = 26.28
ROOT = Path(__file__).parent
fits = load_phase_fit_table(ROOT / "hh_phase_fit_table.json")
phase_fit = interpolate_phase_fit(fits, I)
params = U1Parameters(radial_relaxation_time_ms=1.0)

u1 = simulate_u1_with_phase_fit(
    I, phase_fit, duration_ms=35.0, dt_ms=0.01, params=params,
)
hh = simulate_hh(I, duration_ms=650.0, dt_ms=0.005, transient_ms=350.0)
t_hh = np.asarray(hh["time_ms"])
v_hh = np.asarray(hh["voltage_mv"])
peaks, _ = find_peaks(v_hh, height=0.0, prominence=10.0, distance=int(5.0/0.005))
peaks = peaks[t_hh[peaks] > 500.0]
peak_time = t_hh[peaks[2]]
mask = (t_hh >= peak_time) & (t_hh <= peak_time + 35.0)
t_hh_rel = t_hh[mask] - peak_time
v_hh_window = v_hh[mask]

# Compare only the shared time interval. The curves are phase-aligned at a spike peak.
v_u1 = np.interp(t_hh_rel, u1["time_ms"], u1["voltage_mv"])
rmse = float(np.sqrt(np.mean((v_u1 - v_hh_window)**2)))

print(f"Current: {I:.2f} µA/cm²")
print(f"HH firing rate: {phase_fit.hh_rate_hz:.3f} Hz")
print(f"7th-order U(1) rate: {phase_fit.rate_from_fit_hz():.3f} Hz")
print(f"HH half peak-to-trough amplitude: {phase_fit.hh_radius_mv:.3f} mV")
print(f"U(1) stable radial amplitude: {radial_fixed_points(I, params)['stable_cycle']:.3f} mV")
print(f"HH-calibrated phase-fit RMSE: {phase_fit.fit_rmse_per_ms:.5f} rad/ms")
print(f"Phase-aligned voltage waveform RMSE: {rmse:.3f} mV")

plt.figure(figsize=(11, 4.5))
plt.plot(t_hh_rel, v_hh_window, label="Classical HH reference", linewidth=1.5)
plt.plot(u1["time_ms"], u1["voltage_mv"], label="U(1), 7-harmonic HH calibration", linewidth=1.3)
plt.xlabel("Time from spike peak (ms)")
plt.ylabel("Membrane potential (mV)")
plt.title(f"HH-calibrated U(1) reconstruction at I = {I:.2f} µA/cm²")
plt.legend()
plt.grid(True, alpha=0.25)
plt.tight_layout()
out = ROOT / "u1_hh_overlay.png"
plt.savefig(out, dpi=170)
print(f"Saved overlay: {out}")
