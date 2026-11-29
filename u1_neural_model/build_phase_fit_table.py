"""Rebuild the local 7th-order U(1) phase-fit table from the HH reference.

Normal mode regenerates ``hh_phase_fit_table.json``. ``--check`` recomputes the
table in memory and compares it against the committed file without writing,
exiting non-zero on any discrepancy beyond tolerance. This is the
reproducibility guard (audit item T6).
"""
import argparse
import json
import math
from dataclasses import asdict, replace
from pathlib import Path

from hh_phase_fit import fit_hh_phase_speed
from u1_neuron import U1Parameters, radial_fixed_points

CURRENTS = [15.0, 20.0, 26.28, 30.0, 35.0, 40.0, 46.3]
ROOT = Path(__file__).parent

# Deterministic fit settings; changing these changes the committed table.
FIT_KWARGS = dict(
    order=7,
    duration_ms=600.0,
    transient_ms=330.0,
    dt_ms=0.003,
    cycles_to_average=3,
    phase_grid_size=1000,
)

# Absolute tolerances for the reproducibility comparison.
RTOL = 1e-9
ATOL = 1e-9


def build_rows():
    rows = []
    for current in CURRENTS:
        fit = fit_hh_phase_speed(current, **FIT_KWARGS)
        reference_radius = radial_fixed_points(current, U1Parameters())["stable_cycle"]
        if reference_radius is None:
            raise RuntimeError(f"No U(1) stable radial cycle at I={current}")
        fit = replace(fit, phase_reference_radius_mv=float(reference_radius))
        row = asdict(fit)
        row["period_from_7th_order_ms"] = fit.period_from_fit_ms()
        row["rate_from_7th_order_hz"] = fit.rate_from_fit_hz()
        rows.append(row)
        print(
            f"I={current:5.2f}: HH={fit.hh_rate_hz:8.3f} Hz, "
            f"U1-7={fit.rate_from_fit_hz():8.3f} Hz, "
            f"Fourier RMSE={fit.fit_rmse_per_ms:.5f} rad/ms"
        )
    return rows


def build_payload(rows):
    return {
        "description": (
            "Independently extracted 7th-order U(1) phase-speed fits from the "
            "classical HH reference model in hh_reference.py. These are not "
            "coefficients supplied by Lin et al. (2022)."
        ),
        "phase_convention": "phi=0 at Vmax; phi=pi at Vmin; phase increases by 2pi per spike cycle.",
        "time_unit": "ms",
        "current_unit": "microampere/cm^2",
        "fourier_form": "Omega(phi,r)=omega + sum_n (r/r_reference)^n [a_n cos(n phi) + b_n sin(n phi)]",
        "phase_reference_radius": "Stable radial fixed point from the printed U(1) radial equation; the fitted harmonics are anchored to this radius.",
        "calibration_range_uA_cm2": [min(CURRENTS), max(CURRENTS)],
        "fits": rows,
    }


def _close(a, b):
    return math.isclose(float(a), float(b), rel_tol=RTOL, abs_tol=ATOL)


def _compare(committed, fresh):
    """Return a list of human-readable mismatch strings (empty if identical)."""
    problems = []
    if len(committed) != len(fresh):
        return [f"row count {len(committed)} != {len(fresh)}"]
    for rc, rf in zip(committed, fresh):
        I = rf["current_uA_cm2"]
        for key, fval in rf.items():
            if key not in rc:
                problems.append(f"I={I}: missing key {key}")
                continue
            cval = rc[key]
            if isinstance(fval, (list, tuple)):
                if len(cval) != len(fval):
                    problems.append(f"I={I}.{key}: length {len(cval)} != {len(fval)}")
                    continue
                for n, (c, f) in enumerate(zip(cval, fval)):
                    if not _close(c, f):
                        problems.append(f"I={I}.{key}[{n}]: {c} != {f}")
            elif isinstance(fval, (int, float)):
                if not _close(cval, fval):
                    problems.append(f"I={I}.{key}: {cval} != {fval}")
            elif cval != fval:
                problems.append(f"I={I}.{key}: {cval!r} != {fval!r}")
    return problems


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Recompute and compare against the committed table; do not write.",
    )
    args = parser.parse_args()

    rows = build_rows()
    payload = build_payload(rows)
    path = ROOT / "hh_phase_fit_table.json"

    if args.check:
        committed = json.loads(path.read_text(encoding="utf-8"))
        problems = _compare(committed["fits"], payload["fits"])
        if problems:
            print(f"REPRODUCIBILITY CHECK FAILED ({len(problems)} mismatches):")
            for p in problems:
                print(f"  {p}")
            raise SystemExit(1)
        print("REPRODUCIBILITY CHECK PASSED: table matches a fresh rebuild.")
        return

    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()