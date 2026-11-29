"""Generate the calibration summary plot for the U(1) reconstruction."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

from hh_phase_fit import load_phase_fit_table
from u1_neuron import U1Parameters, radial_fixed_points

ROOT = Path(__file__).parent
fits = load_phase_fit_table(ROOT / "hh_phase_fit_table.json")
params = U1Parameters(radial_relaxation_time_ms=1.0)
I = np.array([fit.current_uA_cm2 for fit in fits])
r_hh = np.array([fit.hh_radius_mv for fit in fits])
r_u1 = np.array([radial_fixed_points(float(x), params)["stable_cycle"] for x in I])
rate_hh = np.array([fit.hh_rate_hz for fit in fits])
rate_u1 = np.array([fit.rate_from_fit_hz() for fit in fits])

fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
axes[0].plot(I, r_hh, marker="o", label="HH reference")
axes[0].plot(I, r_u1, marker="s", label="U(1) radial fixed point")
axes[0].set_xlabel("Injected current (µA/cm²)")
axes[0].set_ylabel("Half peak-to-trough amplitude (mV)")
axes[0].set_title("Radial amplitude")
axes[0].grid(True, alpha=0.25)
axes[0].legend()

axes[1].plot(I, rate_hh, marker="o", label="HH reference")
axes[1].plot(I, rate_u1, marker="s", label="U(1), 7-harmonic fit")
axes[1].set_xlabel("Injected current (µA/cm²)")
axes[1].set_ylabel("Firing rate (Hz)")
axes[1].set_title("Firing-rate calibration")
axes[1].grid(True, alpha=0.25)
axes[1].legend()

fig.suptitle("U(1) model calibration against the classical HH reference")
fig.tight_layout()
out = ROOT / "u1_validation_curves.png"
fig.savefig(out, dpi=170)
print(f"Saved {out}")
