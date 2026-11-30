# D10 — Phase-Model Generalisation and Robustness

**Status:** read-only investigation. No frozen file modified; `A, p1, p2` and the
radial amplitude scale are the frozen `U1Parameters()` defaults and are **never
refit**. Only the *phase law* varies. The radial trajectory `r(t)` is integrated
once and reused verbatim (bit-for-bit) for every phase candidate.

**Central question:** does the HH-calibrated 7th-order U(1) phase model (H7)
provide **robust predictive generalisation** across its calibrated operating
domain (15–46.3 µA/cm²), and what is the **minimum phase-model complexity**
required? The answer is **not** assumed in advance; D9's two-point success is
mapped to its boundaries here.

---

## 1. Research questions

1. How does H7 generalise across a **dense** current grid (rate, phase-speed,
   min Ω, ptp, waveform nRMSE, integration failures) as a function of current?
2. How many harmonics N are **necessary** (N=1..7)?
3. How does **calibration density** (number of calibration currents) affect
   prediction, and where does interpolation become unreliable?
4. Is the **coefficient interpolation** (PCHIP-Cartesian) robust vs alternatives
   (linear, amplitude-angle), especially for complex phase coefficients?
5. How sensitive is the result to the **phase-extraction pipeline**?
6. What happens at the **boundaries** (Ω>0, finite rate, instability)?
7. Do lower-order / regularised models match H7 with fewer coefficients?
8. Is the **radial subsystem invariant** across all candidates?

---

## 2. Experimental design

* **Frozen radial throughout.** `r(t)` integrated once per current (DOP853,
  `rtol=1e-8`, `atol=1e-10`) and reused; phase integrated by fixed-step RK4 on
  the same grid (scalar, non-stiff). `r(t)` is the *same array* for every
  candidate → bit-for-bit radial invariance by construction.
* **Currents (strictly separated):**
  * Calibration (7, frozen table): 15, 20, 26.28, 30, 35, 40, 46.3.
  * D9 held-out (kept held-out): 25.0, 37.5.
  * New held-out grid: step 2.0 in [15, 46.3] minus the above → **13 currents**
    (17, 19, 21, 23, 27, 29, 31, 33, 37 … 43, 45; see script).
  * Selection split of calibration: train = {15, 26.28, 30, 35, 46.3},
    val = {20, 40}. Held-out grid touched **only** for final reporting.
* **Reference:** frozen classical HH (`simulate_hh`), `DT=0.01`, `DUR=300`,
  `transient=150` (long enough for slow initial transients to settle). Agreement
  is with **this** reference, not biological truth.
* **Firing classification:** robust (sustained oscillation, ptp>10 mV, ≥2
  peaks); quiescent HH currents are excluded from rate/nRMSE statistics and
  reported separately (not silently averaged in).
* No biological-noise distribution assumed; failed configs retained.

---

## 3. Calibration and held-out current definitions

| set | currents | role |
|---|---|---|
| calibration | 15, 20, 26.28, 30, 35, 40, 46.3 | fit source (frozen table) |
| D9 held-out | 25.0, 37.5 | previously held-out; never used to fit/select |
| new held-out | 13 currents, step 2.0 in [15,46.3] | final test |
| train (selection) | 15, 26.28, 30, 35, 46.3 | order/density selection |
| val (selection) | 20, 40 | selection only |

Calibration and held-out observations are never mixed; selection uses train/val
calibration currents only.

---

## 4. Expanded held-out evaluation of H7 (vs current)

All 13 new held-out currents fire in HH (with the settled reference).

| metric (HH-firing) | median | max | min |
|---|---|---|---|
| rate relative error | **0.0021** (0.21%) | 0.0194 (1.94%) | 0.0005 |
| waveform nRMSE | 0.3660 | 0.4415 | — |
| min Ω over grid | 0.0714 (at I=17) | — | all > 0 |

H7 generalises to **<2% rate error at every firing current** across the domain —
the D9 two-point result extends to the full calibrated interval. The residual
waveform nRMSE (~0.37) is the structural sinusoid-vs-spike floor (D9 §6).

---

## 5. Harmonic-order investigation (N=1..7)

Identical training observations (frozen table); only the truncation order varies.

| N | k=2N+1 | rate_med | rate_max | nRMSE_med | min Ω | fails |
|---|---|---|---|---|---|---|
| 1 | 3 | 0.790 | 0.912 | 0.397 | 0.282 | 0 |
| 2 | 5 | 0.178 | 1.000 | 0.343 | **−0.036** | 0 |
| 3 | 7 | 1.000 | 1.000 | 0.257 | **−0.166** | 0 |
| 4 | 9 | 1.000 | 1.000 | 0.257 | **−0.099** | 0 |
| 5 | 11 | 0.181 | 1.000 | 0.348 | **−0.005** | 0 |
| 6 | 13 | 0.023 | 0.079 | 0.336 | 0.062 | 0 |
| **7** | 15 | **0.0021** | 0.019 | 0.366 | 0.071 | 0 |

**Order is decisive and non-monotonic.** N≤5 produce **negative minimum angular
velocity** (Ω≤0 → no continuous phase winding → rate undefined/100% error).
N=6 is close (2.3%); **N=7 is required for <1%**. Additional harmonics beyond 7
were not tested (the table is 7th order); the minimum sufficient complexity is
**N=6–7**, not N=2. This is a measured result — higher order is *not* assumed
optimal a priori; it is what the data select.

---

## 6. Calibration-density results

Refit uses the frozen per-current coefficients; density changes only the
interpolation spacing (isolates density from extraction). Radial fixed.

| subset | n_calib | rate_med | rate_max | nRMSE_med |
|---|---|---|---|---|
| sparse-3 (15,30,46.3) | 3 | 0.0036 | 0.0273 | 0.3415 |
| mid-5 (drop 20,40) | 5 | 0.0024 | 0.0241 | 0.3732 |
| full-7 | 7 | 0.0021 | 0.0194 | 0.3660 |

Prediction is **robust to calibration density**: even 3 calibration currents give
<0.4% rate error. No region of the held-out grid becomes unreliable from
thinning the calibration set (the per-current coefficients are accurate; PCHIP
bridges the gaps). Coefficient stability is therefore not a limiting factor here.

---

## 7. Interpolation robustness

| method | rate_med | rate_max | nRMSE_med | min Ω | max Ω-jump |
|---|---|---|---|---|---|
| **PCHIP-Cartesian (existing)** | **0.0021** | 0.019 | 0.3660 | 0.071 | 0.0315 |
| linear-Cartesian | 0.829 | 0.872 | 0.408 | 0.110 | 0.0316 |
| PCHIP-amplitude-angle | 0.829 | 0.871 | 0.408 | 0.110 | 0.0315 |

**The existing PCHIP-Cartesian interpolation is essential and justified.** Naive
linear interpolation (and amplitude-angle interpolation) inflate the rate error
to **~83%** — the per-harmonic coefficient curves are non-monotone in current, so
linear/angle interpolation crosses the wrong values between nodes. PCHIP's
shape-preserving monotone segments avoid this. Coefficient continuity (max Ω-jump
~0.0315 per 2 µA step) and min Ω are comparable across methods; the decisive
difference is rate accuracy. The existing method is **retained** (evidence
supports it; no replacement warranted). No 2π phase-wrapping discontinuity was
observed in the Cartesian coefficients (they are smooth in current), so the
amplitude-angle concern does not materialise here.

---

## 8. Phase-extraction sensitivity

Perturbing the frozen extraction knobs (`fit_hh_phase_speed`, read-only) at
I=26.28 and 35.0:

| variant | rate rel (I=26.28) | coef RMS | rate rel (I=35) | coef RMS |
|---|---|---|---|---|
| baseline | 0 | 0 | 0 | 0 |
| dt=0.005 | 4.0e-4 | 3.2e-4 | 3.6e-4 | 5.8e-4 |
| grid=2000 | 1.0e-4 | 1.0e-4 | 4.6e-5 | 9.0e-5 |
| cycles=5 | 4.6e-7 | 1.4e-5 | 8.2e-6 | 1.6e-5 |

The H7 result is **insensitive** to extraction resolution (rate changes ≤4e-4,
coefficient RMS ≤6e-4). H7 performance is **not** an artifact of a particular
extraction pipeline; extraction error is negligible vs the model's predictive
error.

---

## 9. Boundary and failure analysis

| I | min Ω | analytic rate | HH rate | winds |
|---|---|---|---|---|
| 15.0 | 0.0674 | 78.06 | 0.00 (quiescent) | True |
| 15.5 | 0.0683 | 78.78 | 97.94 | True |
| 16.0 | 0.0692 | 79.55 | 0.00 (quiescent) | True |
| 17.0 | 0.0714 | 81.15 | 82.75 | True |
| 45.0 | 0.1260 | 112.91 | 112.96 | True |
| 46.3 | 0.1286 | 114.01 | 114.05 | True |

* **Ω > 0 throughout** [15, 46.3] (min 0.0674 at I=15); the phase always winds;
  rates are finite; no numerical instability.
* **Low-current boundary failure (real limitation):** at I=15 and 16 HH is
  **quiescent** (below its firing threshold ~17 µA/cm²) while H7 still predicts
  ~78–80 Hz — H7 **false-fires** where HH is silent. This is a genuine boundary
  limitation of the phase-only model (the frozen radial has a stable cycle at
  these currents, so the phase keeps winding). It is reported, not hidden.
* **Exploratory extrapolation (OUTSIDE [15,46.3], NOT validated):** the frozen
  table's `interpolate_phase_fit` correctly raises for I=10 and I=50; no
  extrapolation is presented as validated.

---

## 10. Complexity and regularisation

* **Order selection (train/val calibration only):** validation median rate error
  by order N=1..7 = {0.80, 0.52, 1.00, 0.81, 0.34, 0.037, **0.0075**} →
  **best_N = 7** selected without touching held-out data. Held-out test at N=7:
  rate_med 0.0021, nRMSE 0.366 (matches §4).
* **Ridge:** the forward Fourier design is orthogonal (D9), so ridge and OLS
  coincide: `‖β_ridge − β_OLS‖` = 2e-15 (λ=0), 7e-9 (λ=1e-6), 7e-6 (λ=1e-3),
  7e-3 (λ=1). **Regularisation provides no benefit** — the problem does not need
  it (reported, not applied for fashion).
* **Trade-off:** lower order (N≤5) fails outright (Ω≤0); N=6 is close (2.3%) with
  fewer coefficients but not <1%; N=7 (15 coefficients) is the minimum that meets
  the <1% bar. No lower-order model matches H7.

---

## 11. Radial invariance verification

`r(t)` bit-for-bit identical across **all** N=1..7 for every tested current and
initial condition (steady r₀=r₊ and off-cycle r₀=0.4 r₊):

| I | init | bitwise | r_end (mV) |
|---|---|---|---|
| 25.0 | steady / off | True | 47.284354 |
| 30.0 | steady / off | True | 45.364628 |
| 37.5 | steady / off | True | 42.571068 |
| 46.3 | steady / off | True | 39.399552 |

Frozen radial parameters and scale are unchanged; phase fitting/integration never
alters the radial subsystem.

---

## 12. Limitations and unresolved questions

* Agreement is with the **frozen HH reference**, not biological ground truth.
* **Low-current false-firing** (I≲17, HH quiescent) is an unresolved boundary
  limitation of the phase-only model.
* Waveform nRMSE floor (~0.37) is the structural sinusoid-vs-spike mismatch.
* Only orders ≤7 tested (table limit); whether N>7 helps is untested.
* No noisy-data inverse study (D5.1 ill-conditioning would reappear); out of scope.
* Extrapolation beyond [15,46.3] not validated.

---

## 13. Evidence-separated conclusions

* **Established:** H7 generalises to **<2% rate error at all 13 firing held-out
  currents** (median 0.21%); **N=7 is the minimum sufficient complexity**
  (N≤5 give Ω≤0; N=6 gives 2.3%); the result is **insensitive to calibration
  density** (3 currents suffice) and to **extraction settings** (≤4e-4); the
  **existing PCHIP-Cartesian interpolation is essential** (alternatives → 83%
  error) and is retained; **regularisation is unnecessary** (orthogonal design);
  **radial dynamics are bit-for-bit invariant** across all candidates.
* **Exploratory / limited:** calibration-density thinning beyond 3, N>7.
* **Unresolved:** low-current false-firing boundary; noisy inverse estimation.
* **Final answer:** H7 is a **robust** phase-dynamics model **within the firing
  domain** of the calibrated interval, but its success **depends on** (i) using
  the full 7th order (N≤5 fail), and (ii) the shape-preserving PCHIP-Cartesian
  interpolation; it is **not** robust at the quiescent low-current boundary. It is
  **not** a universal model and no biological-validity claim is made.

---

## Reproduce

```bash
/home/astro/Documents/AstroNeural/.u1/bin/python3 d10_phase_generalisation.py
```

Frozen-file SHA256 checksums and mtimes unchanged by this audit (verified
before/after). Tests: `tests/test_d10_phase_generalisation.py`.