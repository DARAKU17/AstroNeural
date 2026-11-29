"""T7: interpolation-scheme agreement and range guarding."""
import numpy as np
import pytest

from hh_phase_fit import load_phase_fit_table, interpolate_phase_fit
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TABLE = ROOT / "hh_phase_fit_table.json"


def _fits():
    return load_phase_fit_table(TABLE)


def test_interpolation_matches_linear_within_tolerance():
    fits = _fits()
    currents = np.array([f.current_uA_cm2 for f in fits])
    target = 28.0
    interp = interpolate_phase_fit(fits, target)
    linear = float(np.interp(target, currents, [f.omega_per_ms for f in fits]))
    # PCHIP and linear agree closely for a smooth monotone curve.
    assert interp.omega_per_ms == pytest.approx(linear, abs=0.05)


def test_interpolation_reproduces_node_values():
    fits = _fits()
    for f in fits:
        got = interpolate_phase_fit(fits, f.current_uA_cm2)
        assert got.omega_per_ms == pytest.approx(f.omega_per_ms, abs=1e-9)
        assert got.cosine_coefficients[0] == pytest.approx(
            f.cosine_coefficients[0], abs=1e-9
        )


def test_out_of_range_raises():
    fits = _fits()
    with pytest.raises(ValueError):
        interpolate_phase_fit(fits, 5.0)
    with pytest.raises(ValueError):
        interpolate_phase_fit(fits, 100.0)