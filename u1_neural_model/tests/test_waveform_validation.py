"""T8: validate_waveforms produces only finite metrics (regression guard)."""
import numpy as np

from hh_phase_fit import load_phase_fit_table
from u1_neuron import U1Parameters
from validate_waveforms import validate_current
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TABLE = ROOT / "hh_phase_fit_table.json"


def test_validate_current_metrics_all_finite():
    fits = load_phase_fit_table(TABLE)
    params = U1Parameters(radial_relaxation_time_ms=1.0)
    # One representative current keeps the test fast but exercises the full
    # windowing + >=2-cycle U1 period path.
    metrics = validate_current(26.28, fits, params)
    for key, value in metrics.items():
        if key == "current":
            continue
        assert np.isfinite(value), f"{key} is not finite: {value}"


def test_period_error_is_small_relative_to_period():
    fits = load_phase_fit_table(TABLE)
    params = U1Parameters(radial_relaxation_time_ms=1.0)
    metrics = validate_current(26.28, fits, params)
    assert abs(metrics["period_error_ms"]) < 0.1 * metrics["hh_period_ms"]