"""Compare the published radial amplitude and second-order phase fit with HH."""
from pathlib import Path

from hh_phase_fit import load_phase_fit_table
from u1_neuron import U1Parameters, audit_summary, radial_fixed_points

ROOT = Path(__file__).parent
fits = load_phase_fit_table(ROOT / "hh_phase_fit_table.json")
params = U1Parameters(radial_relaxation_time_ms=1.0)

print("Current | U1 radial r* | HH r | amplitude error | HH rate | U1 7th-order rate")
print("--------|--------------|------|-----------------|---------|------------------")
for fit in fits:
    I = fit.current_uA_cm2
    summary = audit_summary(I, params)
    radial = radial_fixed_points(I, params)["stable_cycle"]
    print(
        f"{I:7.2f} | {radial:12.3f} | {fit.hh_radius_mv:4.3f} | "
        f"{radial-fit.hh_radius_mv:+15.3f} | {fit.hh_rate_hz:7.2f} | "
        f"{fit.rate_from_fit_hz():16.2f}"
    )

print("\nThe U1 7th-order rate values are fitted from HH cycles, not independent predictions.")
print("The article's literal second-order phase fit at I=26.28:")
print(f"  {audit_summary(26.28, params)['rate_hz']:.2f} Hz")
