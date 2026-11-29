# Equation 19 Fitting Audit

Reference: Lin et al. (2022), *U(1) dynamics in neuronal activities*, Sci. Rep. 12, 17629.
Audit script: `eq19_fitting_audit.py` (read-only). Frozen equations, parameters and table were not modified.

## 0. Scope and evidence status

Equation 19 is the current map

```
s(I) = a + b·I + c·ln(I),   printed a = -15.4037, b = 0.146443, c = 6.70533
```

(implemented in `u1_neuron.s_of_current`, `u1_neuron.py:100-105`).

**The authors' original `(I, s)` dataset and their fitting code are not present in this
repository.** This audit is *reconstructive*: it re-derives `s` from an independent
Hodgkin–Huxley reference and refits the same functional form. It does not reproduce the authors'
exact regression and does not invent their data. No claim of validation or perfection is made.

## 1. Available HH data (two separate evidence sets)

- **Frozen-7 (primary):** the 7 `hh_radius_mv` values in `hh_phase_fit_table.json`
  (currents 15, 20, 26.28, 30, 35, 40, 46.3 µA/cm²).
- **Denser independent HH sweep (supplementary):** a read-only HH sweep on a 12-point grid over
  15–46.3 µA/cm² (`eq19_fitting_audit.py::sweep_reconstruction`).

These two sets are kept **separate**; their residual statistics are never pooled.

## 2. Method and fitting assumptions

1. **s reconstruction (both roots recorded).** At fixed `r = r_hh`, the Eq. (13) bracket is
   quadratic in `s`: `3s² + (-2(p1+p2) + 3r)s + (p1p2 - (p1+p2)r + r²) = 0`.
   Both roots `s_hi`, `s_lo` are recorded; the continuous branch is selected (anchored to the
   printed `s` at the first current) and any branch switch is reported.
   (`solve_s_from_radius_both`, `choose_branch`, `reconstruct`.)
2. **Refit** `s = a + b·I + c·ln I` (linear least squares), performed separately per evidence set.
3. **Residuals** per set: coefficients vs printed, RMSE, R², per-point `Δs`.
4. **Radial boundary audit (layer 1):** `Q0(s)=p1p2−2(p1+p2)s+3s²` roots mapped to currents by
   inverting `s(I)`; plus `s`, discriminant, stable/unstable `r*`, and a stability label.
5. **Phase boundary audit (layer 2):** `Ω_min` and U(1) phase-model rate evaluated **only** within
   the phase-fit calibration range [15, 46.3] µA/cm²; elsewhere `not evaluated: phase calibration
   unavailable` (no extrapolation).

Assumptions: the frozen classical HH reference is an adequate stand-in for the authors' HH; the
radial fixed-point inversion captures the amplitude branch; the `a + bI + c ln I` form is correct.
Residuals measure the first assumption, not biological truth.

## 3. Frozen-7 reconstruction (both roots; branch not hidden)

| I | r_hh | s_hi | s_lo | branch | s_recon | s_paper | dist |
|---:|---:|---:|---:|:--:|---:|---:|---:|
| 15.00 | 51.107 | 5.0986 | −3.1426 | upper | 5.0986 | 4.9513 | 0.1472 |
| 20.00 | 49.366 | 7.4659 | −3.7690 | upper | 7.4659 | 7.6125 | 0.1466 |
| 26.28 | 47.115 | 10.0206 | −4.0726 | upper | 10.0206 | 10.3633 | 0.3426 |
| 30.00 | 45.767 | 11.3994 | −4.1037 | upper | 11.3994 | 11.7957 | 0.3963 |
| 35.00 | 43.946 | 13.1436 | −4.0265 | upper | 13.1436 | 13.5616 | 0.4180 |
| 40.00 | 42.116 | 14.7918 | −3.8446 | upper | 14.7918 | 15.1892 | 0.3974 |
| 46.30 | 39.800 | 16.7630 | −3.4994 | upper | 16.7630 | 17.0925 | 0.3295 |

Branch switches (frozen-7): **none.** The selected branch is consistently `upper`; the lower root
is the non-physical (negative-s) branch.

## 4. Refit coefficients vs printed

**Frozen-7 (n=7, RMSE=0.001344 mV, R²=1.000000):**

| coeff | refit | printed | delta |
|---|---:|---:|---:|
| a | −10.571213 | −15.403700 | +4.832487 |
| b | 0.205198 | 0.146443 | +0.058755 |
| c | 4.650142 | 6.705330 | −2.055188 |

**Denser sweep (n=12, RMSE=0.001791 mV, R²=1.000000), separate evidence set:**

| coeff | refit | printed | delta |
|---|---:|---:|---:|
| a | −10.433344 | −15.403700 | +4.970356 |
| b | 0.206938 | 0.146443 | +0.060495 |
| c | 4.593798 | 6.705330 | −2.111532 |

Both evidence sets independently recover a smooth `a + bI + c ln I` that fits their own points
essentially exactly (R²≈1), but with coefficients that differ substantially from the printed set
(Δa≈+4.8, Δb≈+0.06, Δc≈−2.1). The printed `s(I)` is one particular regression; the HH-implied
`s(I)` is a different, equally smooth curve offset by up to ~0.42 mV. This is a
**coefficient-provenance gap**, not a numerical failure. The two evidence sets agree with each
other (similar coefficients), which is a consistency check on the reconstruction, not on the
authors' provenance.

## 5. Radial boundary audit (layer 1: Eq. 19 + radial model only)

Q0 roots → currents: `s=11.21357 → I=28.451`, `s=41.84963 → I=158.895`.
Paper HH bifurcations: lower **9.780**, upper **154.527**.

| I | s | disc | stable r* | unstable r* | stability | HH rate (indep) |
|---:|---:|---:|---:|---:|:--|---:|
| 9.00 | 0.6474 | 805.73 | 53.019 | 24.634 | bistable | 0.000 |
| 9.78 | 1.3189 | 908.67 | 52.891 | 22.747 | bistable | 0.000 |
| 10.00 | 1.5003 | 936.01 | 52.844 | 22.250 | bistable | 0.000 |
| 12.00 | 3.0157 | 1156.72 | 52.279 | 18.269 | bistable | 0.000 |
| 15.00 | 4.9513 | 1418.58 | 51.202 | 13.538 | bistable | 78.902 |
| 20.00 | 7.6125 | 1741.91 | 49.247 | 7.511 | bistable | 86.544 |
| 26.28 | 10.3633 | 2031.46 | 46.788 | 1.717 | bistable | 94.553 |
| 28.45 | 11.2130 | 2111.73 | 45.955 | 0.001 | bistable | 97.037 |
| 30.00 | 11.7957 | 2164.27 | 45.365 | None | stable cycle | 98.741 |
| 35.00 | 13.5616 | 2311.04 | 43.492 | None | stable cycle | 103.893 |
| 40.00 | 15.1892 | 2429.75 | 41.660 | None | stable cycle | 108.604 |
| 46.30 | 17.0925 | 2548.41 | 39.400 | None | stable cycle | 114.049 |
| 150.00 | 40.1607 | 2258.45 | 3.318 | None | stable cycle | 0.000 |
| 154.53 | 41.0236 | 2185.65 | 1.637 | None | stable cycle | 0.000 |
| 155.00 | 41.1128 | 2177.87 | 1.462 | None | stable cycle | 0.000 |
| 158.90 | 41.8505 | 2111.69 | None | None | rest only | 0.000 |
| 160.00 | 42.0579 | 2092.51 | None | None | rest only | 0.000 |

The HH rate column is an **independent HH measurement**, not the phase-model rate.

Observations:
- **Lower boundary.** The radial model is bistable up to the Eq. (19)-implied 28.45, where the
  unstable branch collides with the rest state (`unstable → 0`). The independent HH reference is
  quiescent at 9–12 and fires by 15 — HH onset lies between ~12 and 15, near the paper's 9.780
  and well below 28.45.
- **Upper boundary.** The stable radial amplitude shrinks toward 0 as I → 158.90, where it merges
  with the unstable branch (`rest only`). The independent HH reference already stops firing
  (rate 0, depolarization block) by ~150–155, before the radial merge at 158.90.

## 6. Phase boundary audit (layer 2: gated to calibration [15, 46.3] µA/cm²)

| I | Ω_min | phase rate (Hz) |
|---:|---:|---:|
| 9.00 | not evaluated: phase calibration unavailable | — |
| 9.78 | not evaluated: phase calibration unavailable | — |
| 10.00 | not evaluated: phase calibration unavailable | — |
| 12.00 | not evaluated: phase calibration unavailable | — |
| 15.00 | 0.067394 | 78.056 |
| 20.00 | 0.078168 | 86.032 |
| 26.28 | 0.090377 | 94.251 |
| 28.45 | 0.094464 | 96.779 |
| 30.00 | 0.097370 | 98.512 |
| 35.00 | 0.106729 | 103.734 |
| 40.00 | 0.116215 | 108.503 |
| 46.30 | 0.128603 | 114.007 |
| 150.00 | not evaluated: phase calibration unavailable | — |
| 154.53 | not evaluated: phase calibration unavailable | — |
| 155.00 | not evaluated: phase calibration unavailable | — |
| 158.90 | not evaluated: phase calibration unavailable | — |
| 160.00 | not evaluated: phase calibration unavailable | — |

No phase-model quantity is extrapolated beyond the calibrated range; the desire for a complete
table does not manufacture confidence the model has not earned.

## 7. Not available / not invented

- The authors' original `(I, s)` sample points, current range, weighting, and regression routine
  are unavailable here and are not reconstructed or guessed.
- Exact reproduction of the printed coefficients from first principles is out of scope.

## 8. Reproduce

```bash
python3 eq19_fitting_audit.py
```

Frozen-file checksums are unchanged by this audit (verified before/after).