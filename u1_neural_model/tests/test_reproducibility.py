"""T6: reproducibility-guard logic for the phase-fit table (fast, no rebuild)."""
import copy

from build_phase_fit_table import _compare


def _sample_fits():
    return [
        {
            "current_uA_cm2": 15.0,
            "omega_per_ms": 1.9,
            "cosine_coefficients": [1.4, 0.1],
            "sine_coefficients": [-0.7, -1.2],
            "hh_rate_hz": 78.6,
        },
        {
            "current_uA_cm2": 20.0,
            "omega_per_ms": 1.8,
            "cosine_coefficients": [1.3, 0.2],
            "sine_coefficients": [-0.6, -1.1],
            "hh_rate_hz": 86.4,
        },
    ]


def test_identical_payload_has_no_mismatches():
    committed = _sample_fits()
    fresh = copy.deepcopy(committed)
    assert _compare(committed, fresh) == []


def test_perturbed_coefficient_is_detected():
    committed = _sample_fits()
    fresh = copy.deepcopy(committed)
    fresh[0]["cosine_coefficients"][1] += 1e-3
    problems = _compare(committed, fresh)
    assert problems, "perturbation should be reported"


def test_row_count_mismatch_is_detected():
    committed = _sample_fits()
    fresh = copy.deepcopy(committed)[:1]
    problems = _compare(committed, fresh)
    assert any("row count" in p for p in problems)