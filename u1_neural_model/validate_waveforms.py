
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

from hh_reference import simulate_hh
from hh_phase_fit import (
    load_phase_fit_table,
    interpolate_phase_fit,
    simulate_u1_with_phase_fit,
)
from u1_neuron import U1Parameters


ROOT = Path(__file__).parent
TABLE = ROOT / "hh_phase_fit_table.json"

TEST_CURRENTS = [17.5, 23.0, 28.0, 32.5, 37.5, 43.0]

DT = 0.002
DURATION = 650.0
TRANSIENT = 350.0
SPIKE_THRESHOLD = -20.0


def crossing_time(t, v, threshold, start, stop, rising):
    """Find a threshold crossing using linear interpolation."""
    indices = np.arange(start, stop)

    for i in indices:
        if rising and v[i] <= threshold <= v[i + 1]:
            fraction = (threshold - v[i]) / (v[i + 1] - v[i])
            return t[i] + fraction * (t[i + 1] - t[i])

        if not rising and v[i] >= threshold >= v[i + 1]:
            fraction = (threshold - v[i]) / (v[i + 1] - v[i])
            return t[i] + fraction * (t[i + 1] - t[i])

    return np.nan


def waveform_metrics(t, hh, u1):
    """Compare one HH cycle with a peak-aligned U(1) cycle."""

    # HH and U1 peaks are aligned at t=0.
    hh_peak_idx = int(np.argmax(hh))
    u1_peak_idx = int(np.argmax(u1))

    hh_peak = float(hh[hh_peak_idx])
    u1_peak = float(u1[u1_peak_idx])

    hh_min = float(np.min(hh))
    u1_min = float(np.min(u1))

    # Half-height thresholds are calculated independently.
    hh_half = hh_min + 0.5 * (hh_peak - hh_min)
    u1_half = u1_min + 0.5 * (u1_peak - u1_min)

    hh_rise_half = crossing_time(
        t, hh, hh_half, 0, hh_peak_idx, True
    )
    hh_fall_half = crossing_time(
        t, hh, hh_half, hh_peak_idx, len(hh) - 1, False
    )

    u1_rise_half = crossing_time(
        t, u1, u1_half, 0, u1_peak_idx, True
    )
    u1_fall_half = crossing_time(
        t, u1, u1_half, u1_peak_idx, len(u1) - 1, False
    )

    hh_width = hh_fall_half - hh_rise_half
    u1_width = u1_fall_half - u1_rise_half

    # Fixed absolute threshold for rise/fall durations.
    hh_rise = crossing_time(
        t, hh, SPIKE_THRESHOLD, 0, hh_peak_idx, True
    )
    hh_fall = crossing_time(
        t, hh, SPIKE_THRESHOLD, hh_peak_idx, len(hh) - 1, False
    )

    u1_rise = crossing_time(
        t, u1, SPIKE_THRESHOLD, 0, u1_peak_idx, True
    )
    u1_fall = crossing_time(
        t, u1, SPIKE_THRESHOLD, u1_peak_idx, len(u1) - 1, False
    )

    # Full-cycle comparison.
    full_rmse = float(np.sqrt(np.mean((hh - u1) ** 2)))

    # Exclude the HH spike region to examine subthreshold dynamics.
    interspike = hh <= SPIKE_THRESHOLD

    if np.any(interspike):
        interspike_rmse = float(
            np.sqrt(np.mean((hh[interspike] - u1[interspike]) ** 2))
        )
    else:
        interspike_rmse = np.nan

    return {
        "full_rmse_mv": full_rmse,
        "peak_error_mv": u1_peak - hh_peak,
        "hh_width_ms": hh_width,
        "u1_width_ms": u1_width,
        "width_error_ms": u1_width - hh_width,
        "hh_depolarisation_ms": hh_peak_idx * DT - hh_rise,
        "u1_depolarisation_ms": u1_peak_idx * DT - u1_rise,
        "hh_repolarisation_ms": hh_fall - hh_peak_idx * DT,
        "u1_repolarisation_ms": u1_fall - u1_peak_idx * DT,
        "interspike_rmse_mv": interspike_rmse,
    }


def validate_current(current, fits, params):
    phase_fit = interpolate_phase_fit(fits, current)

    hh_result = simulate_hh(
        current,
        duration_ms=DURATION,
        dt_ms=DT,
        transient_ms=TRANSIENT,
    )

    hh_t = np.asarray(hh_result["time_ms"])
    hh_v = np.asarray(hh_result["voltage_mv"])

    peaks, _ = find_peaks(
        hh_v,
        height=0.0,
        prominence=10.0,
        distance=int(5.0 / DT),
    )

    peaks = peaks[hh_t[peaks] >= TRANSIENT + 40.0]

    if len(peaks) < 2:
        raise RuntimeError(f"Insufficient HH cycles at I={current}")

    # Window on a full cycle that begins at a trough so the rising limb is
    # present. Using two consecutive troughs guarantees the intervening spike
    # peak is interior to the window, so rising/falling crossings are defined.
    troughs, _ = find_peaks(
        -hh_v,
        prominence=10.0,
        distance=int(5.0 / DT),
    )
    troughs = troughs[hh_t[troughs] >= TRANSIENT + 40.0]
    if len(troughs) < 2:
        raise RuntimeError(f"Insufficient HH troughs at I={current}")
    trough_a, trough_b = troughs[-2], troughs[-1]

    t_start = hh_t[trough_a]
    t_end = hh_t[trough_b]
    period_hh = t_end - t_start

    relative_t = hh_t[trough_a:trough_b + 1] - t_start
    hh_cycle = hh_v[trough_a:trough_b + 1]

    # Simulate at least two U(1) cycles so a U(1) period can be measured.
    # Start at phi=pi (Vmin) so the U(1) trough aligns with the HH window,
    # which begins at a trough.
    u1_duration = max(2.0 * period_hh + 2.0, 3.0 * period_hh)
    u1_result = simulate_u1_with_phase_fit(
        current,
        phase_fit,
        duration_ms=u1_duration,
        dt_ms=DT,
        params=params,
        initial_phi_rad=np.pi,
    )

    u1_t = np.asarray(u1_result["time_ms"])
    u1_v = np.asarray(u1_result["voltage_mv"])

    # No temporal stretching: compare at identical physical times.
    u1_cycle = np.interp(relative_t, u1_t, u1_v)

    metrics = waveform_metrics(relative_t, hh_cycle, u1_cycle)

    u1_peaks, _ = find_peaks(
        u1_v,
        height=0.0,
        prominence=10.0,
        distance=int(5.0 / DT),
    )

    period_u1 = (
        u1_t[u1_peaks[1]] - u1_t[u1_peaks[0]]
        if len(u1_peaks) >= 2 else np.nan
    )

    metrics["current"] = current
    metrics["hh_period_ms"] = period_hh
    metrics["u1_period_ms"] = period_u1
    metrics["period_error_ms"] = period_u1 - period_hh

    # Every reported metric must be finite; a NaN indicates a measurement
    # failure (e.g. a missing threshold crossing) that must not be hidden.
    for key, value in metrics.items():
        if key == "current":
            continue
        if not np.isfinite(value):
            raise RuntimeError(
                f"Non-finite waveform metric {key!r} at I={current}: {value}"
            )

    return metrics


def main():
    fits = load_phase_fit_table(TABLE)
    params = U1Parameters(radial_relaxation_time_ms=1.0)

    results = []

    print("\nU(1) WAVEFORM VALIDATION")
    print("=" * 110)

    for current in TEST_CURRENTS:
        result = validate_current(current, fits, params)
        results.append(result)

        print(f"\nCurrent: {current:.2f} µA/cm²")

        for key, value in result.items():
            if key != "current":
                print(f"  {key:28s}: {value:.6f}")

    print("\nSUMMARY")
    print("=" * 110)

    for key in (
        "full_rmse_mv",
        "peak_error_mv",
        "width_error_ms",
        "period_error_ms",
        "interspike_rmse_mv",
    ):
        values = np.array([r[key] for r in results], dtype=float)
        print(
            f"{key:25s} "
            f"MAE={np.nanmean(np.abs(values)):.6f}"
        )


if __name__ == "__main__":
    main()
