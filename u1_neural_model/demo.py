"""Small demo of the U(1) single-neuron implementation."""

from pathlib import Path
import matplotlib.pyplot as plt

from u1_neuron import U1Parameters, audit_summary, simulate

I = 26.28  # microampere / cm^2, the paper's waveform-comparison current
params = U1Parameters(
    # A is not specified numerically in the article. The default calibrates it
    # to a 1 ms radial relaxation time at the s=0 reference point.
    radial_relaxation_time_ms=1.0,
    # The article's phase coefficient normalization is not fully documented.
    # This keeps the stable cycle's normalized phase amplitude near one.
    phase_amplitude_scale_mv=53.0632,
    voltage_offset_mv=0.0,  # centered voltage; absolute offset is not assumed
)

print("Diagnostic summary:")
for key, value in audit_summary(I, params).items():
    print(f"  {key}: {value}")

trace = simulate(I, duration_ms=50.0, dt_ms=0.01, params=params)

plt.figure(figsize=(10, 4))
plt.plot(trace["time_ms"], trace["voltage_centered_mv"], linewidth=1.2)
plt.xlabel("Time (ms)")
plt.ylabel("Centered voltage coordinate (mV)")
plt.title(f"U(1) neuron, constant current I = {I:g} µA/cm²")
plt.grid(True, alpha=0.25)
plt.tight_layout()
out = Path(__file__).with_name("u1_demo.png")
plt.savefig(out, dpi=160)
print(f"\nSaved plot to: {out}")
